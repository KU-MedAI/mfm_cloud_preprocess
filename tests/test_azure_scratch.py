"""새 임시 디스크 선택과 기존 데이터/기본 읽기전용 보호를 검증함."""
from copy import deepcopy
import json
import os
import subprocess
from pathlib import Path

import pytest

from tools import azure_scratch as scratch


def inventory(count=4, gib=440):
    root = {'name':'/dev/nvme0n1', 'type':'disk', 'size':30 * 1024**3,
            'model':'MSFT NVMe Accelerator v1.0', 'children':[{'mountpoints':['/']} ]}
    disks = [{'name':f'/dev/nvme{i}n1', 'type':'disk', 'size':gib * 1024**3,
              'model':'Microsoft NVMe Direct Disk v2', 'fstype':None, 'mountpoints':[None]}
             for i in range(1,count+1)]
    return {'blockdevices':[root,*disks]}


def test_four_small_disks_form_plan_without_os_or_writes():
    source = inventory()
    before = deepcopy(source)
    plan = scratch.plan_disks(source)
    assert plan['devices'] == [f'/dev/nvme{i}n1' for i in range(1,5)]
    assert plan['raw_capacity_bytes'] == 4 * 440 * 1024**3
    assert plan['layout'] == 'raid0'
    assert plan['destructive_action_executed'] is False
    assert source == before


@pytest.mark.parametrize('change', [{'fstype':'ext4'}, {'children':[{'type':'part'}]},
                                    {'mountpoints':['/data']}, {'type':'part'}, {'size':0}])
def test_existing_disk_state_is_rejected(change):
    source = inventory()
    source['blockdevices'][1].update(change)
    with pytest.raises(ValueError):
        scratch.plan_disks(source)


def test_single_large_disk_and_insufficient_capacity():
    assert scratch.plan_disks(inventory(1,2200))['layout'] == 'single'
    with pytest.raises(ValueError, match='600GB'):
        scratch.plan_disks(inventory(1,440))
    with pytest.raises(ValueError, match='없습니다'):
        scratch.plan_disks(inventory(0))


def test_readonly_main_only_calls_lsblk(monkeypatch, capsys):
    calls = []
    def read(args, **kwargs):
        calls.append(args)
        return json.dumps(inventory())
    monkeypatch.setattr(scratch.subprocess, 'check_output', read)
    assert scratch.main() == 0
    assert [args[0] for args in calls] == ['lsblk']
    assert json.loads(capsys.readouterr().out)['destructive_action_executed'] is False


@pytest.mark.parametrize('mounted', [False, True])
def test_shell_no_format_without_flag_or_with_existing_mount(tmp_path, mounted):
    env_file = tmp_path / 'shell_env'
    env_file.write_text(
        f'mountpoint() {{ return {0 if mounted else 1}; }}\n'
        'findmnt() { :; }\ndf() { :; }\n'
        'mkfs.ext4() { exit 99; }\nparted() { exit 99; }\nmdadm() { exit 99; }\n'
        'apt-get() { exit 99; }\nmount() { exit 99; }\nchown() { exit 99; }\n')
    root = Path(__file__).resolve().parents[1]
    code = tmp_path / 'code'
    (code/'scripts').mkdir(parents=True)
    (code/'tools').mkdir()
    (code/'scripts/setup_azure_scratch.sh').write_bytes((root/'scripts/setup_azure_scratch.sh').read_bytes())
    (code/'tools/azure_scratch.py').write_text('print(\'{"destructive_action_executed":false}\')\n')
    args = ['bash', str(code/'scripts/setup_azure_scratch.sh')]
    if mounted:
        args.append('--initialize-empty')
    result = subprocess.run(args, env=dict(os.environ, BASH_ENV=str(env_file)),
                            text=True, capture_output=True, timeout=30)
    assert result.returncode == 0, result.stderr
    if not mounted:
        assert json.loads(result.stdout)['destructive_action_executed'] is False
