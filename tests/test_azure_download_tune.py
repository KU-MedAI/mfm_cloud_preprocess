"""개인 원본16범위 전환의 부분파일·계산/PID 보호와 실제 중단 재개를 검증함."""
import hashlib
from contextlib import contextmanager
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

import pytest

from handoff import download_only, planner, http_download
from tools import azure_download_tune as tune
from test_azure_common_prefetch import fixture, recovery_fixture
from test_http_integrity import LocalRemote


@pytest.fixture
def prepared(fixture,monkeypatch):
    config,state,downloads=recovery_fixture(fixture[0])
    (state/'queue').mkdir()
    config['http_range_workers']=4
    stored=json.loads((state/'effective_config.json').read_text())
    stored['http_range_workers']=4
    rows=planner.read_tsv(state/'selected_samples.tsv')
    for row in rows:row['alignment_path']='wgs/'+row['sample_id']+'.cram'
    planner.write_tsv(state/'selected_samples.tsv',rows)
    (state/'effective_config.json').write_text(json.dumps(stored))
    d=download_only.configure(stored)
    (Path(d['state_root'])/'effective_config.json').write_text(json.dumps(d))
    job=state.parent.parent/'job.json';job.write_text(json.dumps(config))
    pool=Path(config['pipeline_env']['MFM_CPU_POOL_DIR']);(pool/'leases').mkdir(parents=True)
    (pool/'policy.json').write_text(json.dumps(dict(total_cpus=16,other='보존')))
    (pool/'leases/download_S.json').write_text(json.dumps(dict(manager_pid=4242,sample='failed',
        download_memory_plan=dict(range_workers=4))))
    part=Path(config['data_root'])/'wgs/failed.cram.part'
    part.parent.mkdir(parents=True);part.write_bytes(b'valid-prefix')
    Path(str(part)+'.http.json').write_text(json.dumps(dict(size=1000)))
    proc=state.parent.parent/'proc';proc.mkdir()
    argv=[sys.executable,'-B','-m','handoff.cli','download-worker','--effective-config',
          str(Path(d['state_root'])/'effective_config.json'),'--selection',str(state/'selected_samples.tsv'),
          '--executor','local','--task-index','0']
    for pid,command in [(4242,argv),(4243,[*argv[:4],'worker',*argv[5:]])]:
        path=proc/str(pid);path.mkdir()
        fields=['S']+['0']*18+['123']
        (path/'stat').write_text(str(pid)+' (python) '+' '.join(fields))
        (path/'cmdline').write_bytes(b'\0'.join(x.encode() for x in command)+b'\0')
    calls=[]
    monkeypatch.setattr(tune,'pidfd_open',lambda pid:calls.append(('open',pid)) or 77)
    monkeypatch.setattr(tune,'pidfd_send_signal',lambda fd,sig:calls.append(('signal',fd,sig)))
    monkeypatch.setattr(tune,'close',lambda fd:calls.append(('close',fd)))
    return config,state,d,job,pool,part,proc,calls


def test_dry_run_does_not_change_files_or_signal(prepared):
    config,state,d,job,pool,part,proc,calls=prepared
    before={str(p):p.read_bytes() for p in job.parent.rglob('*') if p.is_file()}
    report=tune.apply(job,proc_root=proc)
    assert report['restart_downloads']==['failed']
    assert before=={str(p):p.read_bytes() for p in job.parent.rglob('*') if p.is_file()}
    assert not calls


def test_only_download_worker_is_restarted_and_all_input_bytes_are_preserved(prepared):
    config,state,d,job,pool,part,proc,calls=prepared
    paths=[job,state/'effective_config.json',Path(d['state_root'])/'effective_config.json']
    before=[json.loads(p.read_text()) for p in paths]
    prefix=part.read_bytes();selected=(state/'selected_samples.tsv').read_bytes()
    report=tune.apply(job,mutate=True,proc_root=proc)
    assert report['restart_requested']==['failed']
    assert calls==[('open',4242),('signal',77,signal.SIGTERM),('close',77)]
    assert part.read_bytes()==prefix
    assert (state/'selected_samples.tsv').read_bytes()==selected
    for path,original in zip(paths,before):
        assert json.loads(path.read_text())==dict(original,http_range_workers=16)
    policy=json.loads((pool/'policy.json').read_text())
    assert policy==dict(total_cpus=16,other='보존',download_runtime=dict(run_id=config['run_id'],range_workers=16))
    assert download_only.memory_plan(download_only.configure(json.loads((state/'effective_config.json').read_text())))['reservation_bytes']==2576980377
    assert (Path(report['backup'])/'download.json').is_file()
    assert json.loads((state/'queue/작업재개요청.json').read_text())['samples']['failed']['retry_download'] is True


@pytest.mark.parametrize('completed',['raw','part','sixteen'])
def test_completed_or_verifying_or_already_sixteen_is_not_interrupted(prepared,completed):
    config,state,d,job,pool,part,proc,calls=prepared
    if completed=='raw':Path(str(part).removesuffix('.part')).write_bytes(b'completed')
    elif completed=='part':part.write_bytes(b'x'*1000)
    else:
        path=pool/'leases/download_S.json';v=json.loads(path.read_text())
        v['download_memory_plan']['range_workers']=16;path.write_text(json.dumps(v))
    assert tune.apply(job,mutate=True,proc_root=proc)['restart_requested']==[]
    assert not calls


def test_reused_pid_identity_is_rejected_without_signalling(prepared,monkeypatch):
    config,state,d,job,pool,part,proc,calls=prepared
    original=tune.pidfd_open
    def changed(pid):
        handle=original(pid)
        (proc/str(pid)/'cmdline').write_bytes(b'other-project\0')
        return handle
    monkeypatch.setattr(tune,'pidfd_open',changed)
    with pytest.raises(ValueError,match='PID/명령'):tune.apply(job,mutate=True,proc_root=proc)
    assert not any(call[0]=='signal' for call in calls)
    assert part.read_bytes()==b'valid-prefix'


def test_eight_nodes_supported_and_ninth_rejected(prepared,monkeypatch):
    config,state,d,job,pool,part,proc,calls=prepared
    from tools import azure_common_prefetch
    for index in range(1,9):
        c=dict(config,run_id=f'azure_short_node_{index:02d}_261207')
        monkeypatch.setattr(azure_common_prefetch.socket,'gethostname',lambda i=index:'mfm-wgsonly'+str(i))
        azure_common_prefetch.plan(c,16)
    job.write_text(json.dumps(dict(config,run_id='azure_short_node_09_261207')))
    monkeypatch.setattr(azure_common_prefetch.socket,'gethostname',lambda:'mfm-wgsonly9')
    with pytest.raises(ValueError,match='호스트'):tune.apply(job,mutate=True,proc_root=proc)
    assert not calls


def test_worker_uses_one_plan_for_real_ranges_and_ram_reservation(prepared,monkeypatch):
    config,state,d,job,pool,part,proc,calls=prepared
    captured=[]
    estimate=dict(range_workers=4,reservation_bytes=1127428915,estimated_peak_bytes=1127428915)
    def memory_plan(c):
        assert not captured,'전송 중 정책 변경으로 범위와 RAM을 다르게 재계산함'
        captured.append(estimate)
        return estimate
    @contextmanager
    def lease(c,sample,estimate=None):
        assert estimate is captured[0]
        assert os.environ['MFM_HTTP_RANGE_WORKERS']==str(estimate['range_workers'])
        yield
    from handoff import io_env
    monkeypatch.setattr(io_env,'apply',lambda c:None)
    monkeypatch.setattr(download_only,'memory_plan',memory_plan)
    monkeypatch.setattr(download_only,'download_memory_lease',lease)
    monkeypatch.setattr(download_only,'sample_resources',lambda *a:[])
    monkeypatch.setattr(download_only,'sample_downloads',lambda *a:[])
    row=planner.read_tsv(state/'selected_samples.tsv')[0]
    assert download_only.worker(d,row,tune.ROOT)==0
    assert len(captured)==1


def test_actual_terminated_http_prefix_resumes_with_sixteen_ranges(tmp_path,monkeypatch):
    data=bytes(range(256))*512
    part=tmp_path/'input.part'
    with LocalRemote(data) as remote:
        handler=remote.server.RequestHandlerClass
        original=handler.do_GET
        def slower(self):
            time.sleep(.03)
            try:original(self)
            except (BrokenPipeError,ConnectionResetError):pass
        monkeypatch.setattr(handler,'do_GET',slower)
        child=subprocess.Popen([sys.executable,'-c',
            'import sys; from pathlib import Path; from handoff.http_download import transfer; '
            'transfer(sys.argv[1],Path(sys.argv[2]),lambda _:False,chunk_bytes=1024)',remote.url,str(part)],
            env=dict(os.environ,MFM_HTTP_RANGE_WORKERS='4'),stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
        try:
            deadline=time.monotonic()+10
            while not part.exists() or part.stat().st_size<1024:
                assert child.poll() is None
                assert time.monotonic()<deadline
                time.sleep(.005)
            child.terminate();child.wait(timeout=10)
            prefix=part.read_bytes()
            assert 0<len(prefix)<len(data)
            assert prefix==data[:len(prefix)]
            monkeypatch.setenv('MFM_HTTP_RANGE_WORKERS','16')
            http_download.transfer(remote.url,part,lambda _:False,chunk_bytes=1024)
            assert hashlib.sha256(part.read_bytes()).digest()==hashlib.sha256(data).digest()
            assert any(start==len(prefix) for start,end in remote.requests)
        finally:
            if child.poll() is None:child.kill();child.wait(timeout=5)
