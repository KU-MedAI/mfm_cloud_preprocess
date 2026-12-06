"""VM 배정, 자원 부족 차단과 재실행 경로를 검증함."""
import json
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from tools import azure_three_nodes as azure


def test_plan_before_environment_install(tmp_path):
    result = subprocess.run([sys.executable, '-S', str(azure.ROOT / 'tools/azure_three_nodes.py'),
                             'node_01', str(tmp_path / 'data'), '--plan'],
                            env={'PATH': os.defpath}, text=True, capture_output=True, timeout=30)
    assert result.returncode == 0, result.stderr
    assert json.loads(result.stdout)['samples'] == ['NA18911', 'HG03687', 'HG02078']
    assert list(tmp_path.iterdir()) == []


def test_assignments_and_native_selection(tmp_path):
    expected = [
        ['NA18911', 'HG03687', 'HG02078'],
        ['HG01499', 'HG02054', 'HG01889'],
        ['NA19142', 'HG02776', 'HG02348'],
        ['HG01204', 'HG03296', 'NA19080'],
        ['HG01974', 'HG02019', 'HG02084'],
        ['HG01977', 'NA19649', 'HG02008'],
        ['NA07345', 'HG01051', 'HG03830'],
        ['HG01393', 'HG02789', 'HG02317'],
    ]
    from handoff.cli import selection
    all_ids = []
    for index, samples in enumerate(expected, 1):
        plan = azure.build_plan(f'node_{index:02d}', tmp_path / f'node{index}')
        assert plan['samples'] == samples
        assert not set(plan['reserve']) & set(samples)
        rows = selection(SimpleNamespace(effective_config=None, target='azure_main', lab=None,
                                        batch=None, selection=None, sample=samples, command='run'))
        assert {r['sample_id'] for r in rows} == set(samples)
        assert all(r['platform'] == 'illumina' and r['data_group'] == 'wgs' for r in rows)
        assert plan['max_queue_reservation_bytes'] < plan['config']['memory_limit_bytes'] * 0.9
        assert plan['config']['pipeline_env']['MFM_SHORT_READ_OUTPUT_MODE'] == 'pileup_feature'
        assert plan['config']['pipeline_env']['COMPACT_VALIDATION_LEVEL'] == 'full'
        assert plan['config']['pipeline_env']['STAGE12_TRACE_POLICY'] == 'required'
        all_ids += samples + plan['reserve']
    assert len(set(all_ids)) == 32
    assert list(tmp_path.iterdir()) == []


def test_unknown_node_and_code_directory_rejected(tmp_path):
    with pytest.raises(ValueError, match='노드는'):
        azure.build_plan('node_09', tmp_path)
    with pytest.raises(ValueError, match='코드 저장소 밖'):
        azure.build_plan('node_01', azure.ROOT / 'data')


def test_repeat_and_other_node_cannot_overwrite_config(tmp_path):
    plan = azure.build_plan('node_01', tmp_path)
    path = azure.write_config(plan)
    original = path.read_bytes()
    assert azure.write_config(plan) == path
    assert path.read_bytes() == original
    assert json.loads(original)['cpu_pool_limit'] == 80
    with pytest.raises(ValueError, match='기존 job.json'):
        azure.write_config(azure.build_plan('node_02', tmp_path))
    assert path.read_bytes() == original


def test_old_four_range_job_remains_compatible_until_explicit_tuning(tmp_path):
    plan=azure.build_plan('node_01',tmp_path)
    path=azure.write_config(plan)
    old=dict(plan['config'],http_range_workers=4)
    path.write_text(json.dumps(old))
    fresh=azure.build_plan('node_01',tmp_path)
    assert fresh['config']['http_range_workers']==16
    assert azure.write_config(fresh)==path
    assert fresh['config']==old
    assert json.loads(path.read_text())==old


@pytest.mark.parametrize('cpus,ram,free,pattern', [
    (16, 64 * 1024**3, 10**12, '현재 할당'),
    (80, 64 * 1024**3, 10**12, '운영 RAM'),
    (80, 304 * 1024**3, 100 * 1024**3, '500GB'),
])
def test_host_failure_before_install(monkeypatch, tmp_path, cpus, ram, free, pattern):
    monkeypatch.setattr(azure.platform, 'system', lambda: 'Linux')
    monkeypatch.setattr(azure.platform, 'machine', lambda: 'x86_64')
    monkeypatch.setattr(azure.resources, 'cpu_budget', lambda _: cpus)
    monkeypatch.setattr(azure.resources, 'memory_budget', lambda _: ram)
    monkeypatch.setattr(azure.shutil, 'disk_usage', lambda _: SimpleNamespace(free=free))
    plan = azure.build_plan('node_01', tmp_path / 'data')
    with pytest.raises(ValueError, match=pattern):
        azure.check_host(plan)
    assert list(tmp_path.iterdir()) == []


def test_f80_host_accepted(monkeypatch, tmp_path):
    monkeypatch.setattr(azure.platform, 'system', lambda: 'Linux')
    monkeypatch.setattr(azure.platform, 'machine', lambda: 'x86_64')
    monkeypatch.setattr(azure.resources, 'cpu_budget', lambda _: 80)
    monkeypatch.setattr(azure.resources, 'memory_budget', lambda _: 304 * 1024**3)
    monkeypatch.setattr(azure.shutil, 'disk_usage', lambda _: SimpleNamespace(free=10**12))
    assert azure.check_host(azure.build_plan('node_01', tmp_path))['cpu_budget'] == 80


@pytest.mark.parametrize('cpus,physical_gib,operation_gib', [(16,251,243), (80,314,306), (64,503,495)])
def test_real_resources_on_new_nodes(tmp_path, cpus, physical_gib, operation_gib):
    plan = azure.build_plan('node_04', tmp_path, cpu_count=cpus,
                            allocated_memory=physical_gib * 1024**3)
    config = plan['config']
    assert config['sample_cpus'] == config['cpu_pool_limit'] == cpus
    assert config['memory_limit_bytes'] == operation_gib * 1024**3
    assert config['slurm']['memory'] == f'{operation_gib}G'
    assert config['slurm']['cpus'] == cpus
    assert plan['max_queue_reservation_bytes'] + azure.memory_plan(config)['reservation_bytes'] < config['memory_limit_bytes'] * .9


def test_small_ram_fails_before_queue_and_old_nodes_keep_config(tmp_path):
    with pytest.raises(ValueError, match='RAM 예약'):
        azure.build_plan('node_04', tmp_path, cpu_count=16, allocated_memory=64 * 1024**3)
    for node in ('node_01', 'node_02', 'node_03'):
        plan = azure.build_plan(node, tmp_path, cpu_count=16, allocated_memory=64 * 1024**3)
        assert plan['config']['sample_cpus'] == 80
        assert plan['config']['memory_limit_bytes'] == 304 * 1024**3


@pytest.mark.parametrize('fail_prepare', [False, True])
def test_shell_runs_official_queue_and_stops_on_prepare_failure(tmp_path, fail_prepare):
    repo = tmp_path / 'code'
    work = tmp_path / 'work'
    work.mkdir()
    for directory in ('scripts', 'tools', 'handoff'):
        (repo / directory).mkdir(parents=True, exist_ok=True)
    script = repo / 'scripts/run_azure_node.sh'
    script.write_bytes((azure.ROOT / 'scripts/run_azure_node.sh').read_bytes())
    plan = {'work_root': str(work), 'samples': ['NA18911', 'HG03687', 'HG02078']}
    (repo / 'tools/azure_three_nodes.py').write_text('print(' + repr(json.dumps(plan)) + ')\n')
    (repo / 'pip.py').write_text('# 테스트에서는 패키지를 설치하지 않음.\n')
    (repo / 'handoff/environment.sh').write_text(
        'handoff_environment() { export PYTHON_BIN="$TEST_PYTHON"; }\n')
    (repo / '00_environment.sh').write_text('exit 0\n')
    (repo / 'requirements.txt').write_text('')
    (repo / 'run_pipeline.sh').write_text(
        'printf "%s\\n" "$*" >> "$TEST_COMMANDS"\n'
        'if [[ $1 == prepare && $TEST_FAIL == 1 ]]; then exit 7; fi\n')
    commands = tmp_path / 'commands.txt'
    result = subprocess.run(['bash', str(script), 'node_01', str(work)],
                            env=dict(os.environ, TEST_PYTHON=sys.executable,
                                     TEST_COMMANDS=str(commands), TEST_FAIL=str(int(fail_prepare))),
                            text=True, capture_output=True, timeout=30)
    assert result.returncode == (7 if fail_prepare else 0), result.stderr
    lines = commands.read_text().splitlines()
    assert [line.split()[0] for line in lines] == (['doctor', 'dry-run', 'prepare'] if fail_prepare
                                                  else ['doctor', 'dry-run', 'prepare', 'run'])
    for line in lines[1:]:
        assert '--target azure_main' in line
        assert '--executor local' in line
        assert line.count('--sample') == 3
        assert all(sample in line for sample in plan['samples'])
        assert 'HG03229' not in line
