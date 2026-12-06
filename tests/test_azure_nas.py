"""Azure 여러 송신원의 상태 확인·잠금·재시도와 원본 보존을 검증함."""
import csv
import fcntl
import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import pytest

from tools import pull_azure_completed as azure

ROOT = Path(__file__).resolve().parents[1]


def table(tmp_path, **changes):
    with (ROOT/'examples/azure_nas/sources.tsv').open() as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    rows[0].update(changes)
    path = tmp_path/'sources.tsv'
    with path.open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=['node','host','user','port'], delimiter='\t')
        writer.writeheader(); writer.writerows(rows)
    return path


def test_sources_without_fourth_ip_keep_other_seven(tmp_path):
    rows = azure.load_sources(table(tmp_path))
    assert len(rows) == 7
    assert rows[0]['host'] == '72.155.72.111'
    assert next(row['host'] for row in rows if row['node']=='node_02') == '40.82.144.69'
    assert next(row['host'] for row in rows if row['node']=='node_03') == '40.82.144.127'
    assert not any(row['node']=='node_04' for row in rows)


@pytest.mark.parametrize('changes', [{'host':'-bad'}, {'user':'user;false'}, {'port':'0'},
                                    {'node':'node_02'}, {'host':'40.82.144.69'}])
def test_invalid_or_duplicate_source_rejected(tmp_path, changes):
    with pytest.raises(ValueError):
        azure.load_sources(table(tmp_path, **changes))


def test_source_uses_key_batch_mode_and_preserves_azure_results(tmp_path):
    row = azure.load_sources(table(tmp_path))[0]
    options = SimpleNamespace(source_code='/home/azureuser/mfm_azure',
        source_python='/mnt/mfm/conda/envs/jj_mfm/bin/python',work_root='/mnt/mfm',
        destination=tmp_path/'final_pileup',identity=tmp_path/'nas_key')
    args = azure.source_args(options, row)
    assert 'BatchMode=yes' in args.ssh and 'IdentitiesOnly=yes' in args.ssh
    assert not args.remove_source and args.batch_size == 1 and args.allow_partial


def run_probe(monkeypatch, tmp_path, capsys, *, duplicate=False, wrong_host=False, initialized=True):
    work = tmp_path/'work'
    code = tmp_path/'code'
    (code/'tools').mkdir(parents=True)
    (code/'tools/nas_transfer.py').touch()
    if initialized:
        config = dict(run_id='azure_short_node_01_261207',selection_target='azure_main',
                      output_root=str(work/'data/output'))
        for name in ['one', 'two'] if duplicate else ['one']:
            state = work/'data/state'/name
            state.mkdir(parents=True)
            (state/'effective_config.json').write_text(json.dumps(dict(config,state_root=str(state))))
    monkeypatch.setattr(azure.sys, 'argv', ['probe','node_01',str(work),str(code),sys.executable])
    monkeypatch.setattr(azure.receiver.socket, 'gethostname', lambda:'wrong' if wrong_host else 'mfm-wgsonly1')
    exec(azure.PROBE, {})
    return json.loads(capsys.readouterr().out)


def test_remote_probe_selects_effective_state_not_base_job(monkeypatch, tmp_path, capsys):
    value = run_probe(monkeypatch, tmp_path, capsys)
    assert value['status'] == 'ready'
    assert value['source_config'].endswith('/data/state/one/effective_config.json')


def test_probe_waits_before_queue_initialization(monkeypatch, tmp_path, capsys):
    assert run_probe(monkeypatch,tmp_path,capsys,initialized=False)['status'] == 'waiting'


@pytest.mark.parametrize('kwargs,reason', [({'duplicate':True},'여러 개'), ({'wrong_host':True},'호스트')])
def test_probe_rejects_conflicting_states_or_wrong_host(monkeypatch, tmp_path, capsys, kwargs, reason):
    with pytest.raises(SystemExit, match=reason):
        run_probe(monkeypatch,tmp_path,capsys,**kwargs)


def test_connection_failure_does_not_block_next_vm(monkeypatch):
    sources = [SimpleNamespace(node='node_01'),SimpleNamespace(node='node_02')]
    def probe(args):
        if args.node == 'node_01':
            raise subprocess.CalledProcessError(255,['ssh'],stderr='connection refused')
        return {'status':'ready'}
    monkeypatch.setattr(azure, 'probe', probe)
    calls=[]
    monkeypatch.setattr(azure.receiver, 'cooperative_pull_once', lambda args:calls.append(args.node) or True)
    assert azure.cycle(sources) == (True,1)
    assert calls == ['node_02']


def test_integrity_failure_stops_all_and_check_mode_never_transfers(monkeypatch):
    args = SimpleNamespace(node='node_01')
    monkeypatch.setattr(azure,'probe',lambda args:{'status':'ready'})
    def corrupt(args):
        raise ValueError('checksum mismatch')
    monkeypatch.setattr(azure.receiver,'cooperative_pull_once',corrupt)
    assert azure.cycle([args],check=True) == (False,0)
    with pytest.raises(ValueError,match='checksum'):
        azure.cycle([args])


def test_shared_nas_lock_serializes_sources_and_is_released_between_polls(monkeypatch,tmp_path):
    args = SimpleNamespace(destination=str(tmp_path))
    calls=[]
    monkeypatch.setattr(azure.receiver,'pull_once',lambda args:calls.append(True) or True)
    with (tmp_path/'.nas_pull.lock').open('a+') as owner:
        fcntl.flock(owner,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert not azure.receiver.cooperative_pull_once(args)
        assert not calls
    assert azure.receiver.cooperative_pull_once(args)
    with (tmp_path/'.nas_pull.lock').open('a+') as owner:
        fcntl.flock(owner,fcntl.LOCK_EX|fcntl.LOCK_NB)
    assert calls == [True]


def test_legacy_watch_can_opt_into_shared_lock(monkeypatch):
    args=SimpleNamespace(watch=True,cooperative_lock=True,poll_interval=60)
    calls=[]
    def pull(args):
        calls.append(True)
        if len(calls)==2:
            raise KeyboardInterrupt
        return False
    sleeps=[]
    monkeypatch.setattr(azure.receiver,'cooperative_pull_once',pull)
    monkeypatch.setattr(azure.receiver.time,'sleep',lambda interval:sleeps.append(interval))
    with pytest.raises(KeyboardInterrupt):
        azure.receiver.run(args)
    assert sleeps == [60]


def test_setup_shell_syntax_and_receiver_help():
    syntax = subprocess.run(['bash','-n',str(ROOT/'scripts/setup_azure_nas.sh')],capture_output=True,text=True)
    assert syntax.returncode == 0, syntax.stderr
    result = subprocess.run([sys.executable,str(ROOT/'tools/pull_azure_completed.py'),'--help'],
                            capture_output=True,text=True,timeout=20)
    assert result.returncode == 0, result.stderr
    assert '--check' in result.stdout and '--remove-source' not in result.stdout


@pytest.mark.parametrize('failure', ['', 'copy', 'auth', 'host', 'rsync'])
def test_registration_limits_connections_and_reports_failures(tmp_path, failure):
    calls = tmp_path/'calls.jsonl'
    # 실제 Bash 함수를 실행하고 외부 SSH만 모의하여 실패 흐름을 확인함.
    shell = r'''
set -euo pipefail
source "$1"
LOG=$2
FAILURE=$3
ssh-copy-id() {
  printf 'copy %s\n' "$*" >> "$LOG"
  [[ "$FAILURE" != copy ]]
}
ssh() {
  printf 'ssh %s\n' "$*" >> "$LOG"
  if [[ ${*: -1} == 'hostname -s' ]]; then
    [[ "$FAILURE" != auth ]] || return 255
    if [[ "$FAILURE" == host ]]; then printf 'wrong-host\n'; else printf 'mfm-wgsonly2\n'; fi
  else
    [[ "$FAILURE" != rsync ]]
  fi
}
if register_azure_nas_node node_02 192.0.2.2 azureuser 22 /unused/key; then
  printf 'TEST_SUCCESS\n'
else
  printf 'TEST_DEFERRED\n'
fi
printf 'NEXT_NODE_REACHED\n'
'''
    result = subprocess.run(['bash','-c',shell,'registration',str(ROOT/'scripts/azure_nas_ssh.sh'),
                             str(calls),failure],capture_output=True,text=True,timeout=10)
    assert result.returncode == 0, result.stderr
    assert 'NEXT_NODE_REACHED' in result.stdout
    assert ('TEST_SUCCESS' if not failure else 'TEST_DEFERRED') in result.stdout
    recorded = calls.read_text().splitlines()
    assert len(recorded) == {'':3,'copy':1,'auth':2,'host':2,'rsync':3}[failure]
    assert all('ConnectTimeout=10' in line and 'ConnectionAttempts=1' in line for line in recorded)
    assert all('ServerAliveInterval=15' in line and 'ServerAliveCountMax=2' in line for line in recorded)
