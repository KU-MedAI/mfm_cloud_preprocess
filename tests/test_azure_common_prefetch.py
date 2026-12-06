"""실행 중 파일 보호·부분 재개·RAM 예약을 유지한 공통 입력 선행 수신을 검증함."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import threading

import pytest

from tools import azure_common_prefetch as helper
from handoff import asset_restore, download_only, http_download
from test_http_integrity import LocalRemote


@pytest.fixture
def fixture(tmp_path, monkeypatch):
    source=tmp_path/'source.vcf.gz';source.write_bytes(b'fixture-panel-data')
    base=tmp_path/'assets';base.mkdir()
    name='common_vcf/panel.vcf.gz'
    (base/'manifest.json').write_text(json.dumps(dict(schema='mfm_bundled_assets_v1',
        files=[dict(path=name,size_bytes=source.stat().st_size,
                    sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source_url=source.as_uri())],
        source_validation={})))
    config=dict(run_id='azure_short_node_01_261207',data_root=str(tmp_path/'input'),
        bundled_assets_root=str(base),memory_limit_bytes=64*1024**3,
        pipeline_env={'MFM_CPU_POOL_DIR':str(tmp_path/'pool')})
    monkeypatch.setattr(helper.socket,'gethostname',lambda:'mfm-wgsonly1')
    monkeypatch.setenv('MFM_HTTP_RANGE_WORKERS','4')
    monkeypatch.setenv('MFM_RAM_LIMIT_BYTES',str(64*1024**3))
    # pytest 전체 주소공간 대신 실제 lease 예약/반환만 검사함.
    monkeypatch.setattr(download_only,'limit_worker_address_space',lambda limit:None)
    return config,base,source,name


def test_plan_is_read_only_and_accounts_for_sixteen_range_buffers(fixture):
    config,base,source,name=fixture
    before={str(p.relative_to(base)) for p in base.rglob('*')}
    effective,report=helper.plan(config,16)
    assert config.get('http_range_workers') is None
    assert effective['http_range_workers']==16
    assert report['remaining_bytes_estimate']==source.stat().st_size
    assert report['download_memory_plan']['reservation_bytes']==2576980377
    assert {str(p.relative_to(base)) for p in base.rglob('*')}==before


def test_same_verified_bytes_and_shared_ram_lease_are_preserved(fixture, monkeypatch):
    config,base,source,name=fixture
    effective,report=helper.plan(config,16)
    original=asset_restore.fetch
    observed=[]
    def fetch(*args,**kwargs):
        leases=list((Path(config['pipeline_env']['MFM_CPU_POOL_DIR'])/'leases').glob('*.json'))
        assert len(leases)==1
        lease=json.loads(leases[0].read_text())
        observed.append(lease)
        assert os.environ['MFM_HTTP_RANGE_WORKERS']=='16'
        return original(*args,**kwargs)
    monkeypatch.setattr(asset_restore,'fetch',fetch)
    assert helper.run(effective,report)==0
    assert (base/name).read_bytes()==source.read_bytes()
    assert observed[0]['memory_bytes']==report['download_memory_plan']['reservation_bytes']
    assert not list((Path(config['pipeline_env']['MFM_CPU_POOL_DIR'])/'leases').glob('*.json'))


def test_waits_for_current_writer_then_reuses_its_complete_file(fixture,monkeypatch):
    config,base,source,name=fixture
    effective,report=helper.plan(config,16)
    entered=threading.Event();original=asset_restore.main
    def restore(*args):
        entered.set()
        return original(*args)
    monkeypatch.setattr(asset_restore,'main',restore)
    monkeypatch.setattr(asset_restore,'fetch',lambda *args:pytest.fail('기존 writer가 받은 파일 중복 수신'))
    with (base/'.asset_download.lock').open('a+') as writer:
        fcntl.flock(writer,fcntl.LOCK_EX)
        with ThreadPoolExecutor(max_workers=1) as pool:
            future=pool.submit(helper.run,effective,report)
            try:
                assert entered.wait(5)
                assert not future.done()
                target=base/name;target.parent.mkdir();target.write_bytes(source.read_bytes())
            finally:
                fcntl.flock(writer,fcntl.LOCK_UN)
            assert future.result(timeout=10)==0
    assert (base/name).read_bytes()==source.read_bytes()


def test_second_helper_is_rejected_without_taking_ram(fixture,monkeypatch):
    config,base,source,name=fixture
    effective,report=helper.plan(config,16)
    monkeypatch.setattr(helper,'download_memory_lease',lambda *args:pytest.fail('중복 RAM 예약'))
    with (base/'.azure_common_prefetch.lock').open('a+') as owner:
        fcntl.flock(owner,fcntl.LOCK_EX|fcntl.LOCK_NB)
        with pytest.raises(ValueError,match='이미 실행'):
            helper.run(effective,report)


def test_retry_waits_for_old_helper_without_taking_a_second_ram_lease(fixture,monkeypatch):
    config,base,source,name=fixture
    effective,report=helper.plan(config,16)
    entered=threading.Event();called=threading.Event()
    from contextlib import contextmanager
    @contextmanager
    def lease(*args):
        called.set()
        yield
    monkeypatch.setattr(helper,'download_memory_lease',lease)
    original=helper.fcntl.flock
    def flock(handle,operation):
        if operation==fcntl.LOCK_EX:entered.set()
        return original(handle,operation)
    with (base/'.azure_common_prefetch.lock').open('a+') as owner:
        fcntl.flock(owner,fcntl.LOCK_EX|fcntl.LOCK_NB)
        monkeypatch.setattr(helper.fcntl,'flock',flock)
        with ThreadPoolExecutor(max_workers=1) as pool:
            future=pool.submit(helper.run,effective,report,wait=True)
            try:
                assert entered.wait(5)
                assert not called.is_set()
            finally:
                original(owner,fcntl.LOCK_UN)
            assert future.result(timeout=10)==0
    assert called.is_set()


@pytest.mark.parametrize('workers',[0,17,True])
def test_invalid_parallelism_is_rejected(fixture,workers):
    config,*_=fixture
    with pytest.raises(ValueError):helper.plan(config,workers)


def test_wrong_host_and_excluded_ninth_vm_are_rejected(fixture,monkeypatch):
    config,*_=fixture
    monkeypatch.setattr(helper.socket,'gethostname',lambda:'mfm-wgsonly9')
    for run in ['azure_short_node_01_261207','azure_short_node_09_261207']:
        with pytest.raises(ValueError):helper.plan(dict(config,run_id=run),16)


def recovery_fixture(config):
    from handoff import download_only, planner
    config.update(state_root=str(Path(config['data_root']).parent/'state'),
                  output_root=str(Path(config['data_root']).parent/'output'))
    state=Path(config['state_root'])/'cloud_azure_main_subset_test'
    state.mkdir(parents=True)
    rows=[dict(sample_id=s,data_group='wgs',project_id='P') for s in ('failed','running','done','active')]
    stored=dict(config,state_root=str(state),selection_target='azure_main',local_jobs=1,
                selection_fingerprint=hashlib.sha256('\n'.join(r['sample_id'] for r in rows).encode()).hexdigest())
    (state/'effective_config.json').write_text(json.dumps(stored))
    planner.write_tsv(state/'selected_samples.tsv',rows)
    downloads=Path(download_only.configure(stored)['state_root'])/'samples'
    downloads.mkdir(parents=True)
    (state/'samples').mkdir()
    for name in ('failed','done','active'):
        (downloads/(name+'.json')).write_text(json.dumps(dict(status='failed',error='checksum')))
    (downloads/'running.json').write_text(json.dumps(dict(status='running')))
    (state/'samples/done.json').write_text(json.dumps(dict(status='success')))
    return config,state,downloads


def test_retry_enqueues_only_failed_downloads_and_preserves_live_work(fixture):
    config,state,downloads=recovery_fixture(fixture[0])
    before=(downloads/'failed.json').read_bytes()
    (state/'queue').mkdir()
    with (state/'samples/active.lock').open('a+') as active:
        fcntl.flock(active,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert helper.retry_failed_downloads(config)==['failed']
    requests=json.loads((state/'queue/작업재개요청.json').read_text())['samples']
    assert set(requests)=={'failed'}
    assert requests['failed']['retry_download'] is True
    assert requests['failed']['stage']=='01'
    assert (downloads/'failed.json').read_bytes()==before


@pytest.mark.parametrize('mismatch',['fingerprint','output_root'])
def test_retry_rejects_changed_selection_or_paths(fixture,mismatch):
    config,state,_=recovery_fixture(fixture[0])
    path=state/'effective_config.json'
    stored=json.loads(path.read_text())
    stored['selection_fingerprint' if mismatch=='fingerprint' else 'output_root']='different'
    path.write_text(json.dumps(stored))
    with pytest.raises(ValueError):helper.retry_failed_downloads(config)
    assert not (state/'queue/작업재개요청.json').exists()


def test_sixteen_real_http_ranges_resume_the_same_verified_prefix(tmp_path,monkeypatch):
    data=bytes(range(256))*80
    part=tmp_path/'input.part';part.write_bytes(data[:4096])
    original=http_download.read_range
    gate=threading.Event();lock=threading.Lock();active=peak=0
    def read(*args):
        nonlocal active,peak
        with lock:
            active+=1;peak=max(peak,active)
            if active==16:gate.set()
        try:
            assert gate.wait(5)
            return original(*args)
        finally:
            with lock:active-=1
    monkeypatch.setenv('MFM_HTTP_RANGE_WORKERS','16')
    monkeypatch.setattr(http_download,'read_range',read)
    # 메타데이터가 없는 기존 prefix 검증은 본문 병렬 시험과 분리함.
    with LocalRemote(data) as remote:
        identity=http_download.identify(remote.url)
        from dataclasses import asdict
        Path(str(part)+'.http.json').write_text(json.dumps(asdict(identity)))
        http_download.transfer(remote.url,part,lambda _:False,chunk_bytes=1024)
    assert part.read_bytes()==data
    assert peak==16
