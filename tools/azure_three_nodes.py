#!/usr/bin/env python3
"""Azure VM 8대의 동결 배정과 실행 경로·실제 자원을 점검함."""
from __future__ import annotations

import argparse
import csv
import json
import platform
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'src')]
from handoff import resources
from handoff.queue_resources import full_ram
from handoff.download_budget import memory_plan

ASSIGNMENTS = ROOT / 'examples/azure_three_nodes'
NODES = tuple(f'node_{i:02d}' for i in range(1, 9))


def build_plan(node: str, work_root: Path, *, cpu_count=None, allocated_memory=None) -> dict:
    with (ASSIGNMENTS / 'samples.tsv').open() as stream:
        assigned = list(csv.DictReader(stream, delimiter='\t'))
    if {r['node'] for r in assigned} != set(NODES):
        raise ValueError('VM 배정표의 노드 구성이 다릅니다.')
    ids = [r['sample_id'] for r in assigned]
    if len(ids) != len(NODES) * 4 or len(set(ids)) != len(ids):
        raise ValueError('VM 배정표는 중복 없는 32명이어야 합니다.')
    with (ROOT / 'manifests/클라우드_분담/azure_main.tsv').open() as stream:
        master = {r['sample_id']: r for r in csv.DictReader(stream, delimiter='\t')}
    for vm in NODES:
        rows = [r for r in assigned if r['node'] == vm]
        if sorted(r['role'] for r in rows) != ['primary'] * 3 + ['reserve']:
            raise ValueError('각 VM은 우선 3명·예비 1명이어야 합니다.')
    if node not in {r['node'] for r in assigned}:
        raise ValueError('노드는 node_01부터 node_08 중 하나여야 합니다.')
    for sample in ids:
        row = master.get(sample, {})
        if (row.get('platform'), row.get('data_group')) != ('illumina', 'wgs'):
            raise ValueError('Azure 본 처리의 Short WGS-only 샘플이 아닙니다: ' + sample)
    work_root = work_root.expanduser().resolve()
    if work_root == Path('/') or work_root == ROOT or ROOT in work_root.parents:
        raise ValueError('작업 루트는 코드 저장소 밖의 별도 데이터 경로여야 합니다.')
    config = json.loads((ASSIGNMENTS / 'config.json').read_text())
    if node not in NODES[:3]:
        cpus = cpu_count if cpu_count is not None else resources.cpu_budget({'cpu_pool_limit': 'auto'})
        allocated = allocated_memory if allocated_memory is not None else resources.memory_budget(
            {'memory_limit_bytes': resources.DEFAULT_MEMORY_LIMIT_BYTES})
        gib = 1024**3
        ram_gib = min(512, allocated // gib - 8)
        if cpus < 1 or ram_gib < 1:
            raise ValueError('CPU 또는 OS 여유를 제외한 RAM이 부족합니다.')
        config.update(sample_cpus=cpus, cpu_pool_limit=cpus, memory_limit_bytes=ram_gib * gib)
        config['slurm'].update(cpus=cpus, memory=f'{ram_gib}G')
    config.update(data_root=str(work_root / 'data/input'),
                  output_root=str(work_root / 'data/output'),
                  state_root=str(work_root / 'data/state'),
                  bundled_assets_root=str(work_root / 'data/assets'),
                  run_id='azure_short_' + node + '_261207')
    config['pipeline_env'].update(
        MFM_SCRATCH_ROOT=str(work_root / 'scratch'), TMPDIR=str(work_root / 'tmp'),
        MFM_NATIVE_CACHE_ROOT=str(work_root / 'cache/native'),
        MFM_CPU_POOL_DIR=str(work_root / 'data/resource_pool'),
        BLACKLIST_BED=str(ROOT / 'references/hg38_autosomes_blacklist_union.bed'))
    samples = [r['sample_id'] for r in assigned if r['node'] == node and r['role'] == 'primary']
    reserve = [r['sample_id'] for r in assigned if r['node'] == node and r['role'] == 'reserve']
    reservation = max(full_ram([master[s]], config) for s in samples)
    if reservation + memory_plan(config)['reservation_bytes'] > config['memory_limit_bytes'] * 9 // 10:
        raise ValueError('전처리와 다운로드 예상 RAM 예약이 실제 노드 예산을 넘습니다.')
    return dict(node=node, samples=samples, reserve=reserve, work_root=str(work_root),
                config=config, max_queue_reservation_bytes=reservation)


def check_host(plan: dict) -> dict:
    config = plan['config']
    if platform.system() != 'Linux' or platform.machine() != 'x86_64':
        raise ValueError('이 실행 설정은 Linux x86_64 Azure VM용입니다.')
    cpus = resources.cpu_budget(config)
    ram = resources.memory_budget(config)
    if cpus < config['sample_cpus'] or ram < config['memory_limit_bytes']:
        raise ValueError(f'실행 설정에는 {config["sample_cpus"]}CPU·'
                         f'{config["memory_limit_bytes"] / 1024**3:.0f}GiB 운영 RAM이 필요합니다. '
                         f'현재 할당: {cpus}CPU, {ram / 1024**3:.1f}GiB. '
                         '다른 노드의 설정을 재사용하지 마세요.')
    path = Path(plan['work_root'])
    while not path.exists():
        path = path.parent
    free = shutil.disk_usage(path).free
    if free < config['min_output_free_bytes']:
        raise ValueError(f'작업 디스크 여유가 500GB 미만입니다: {path}, {free}B. '
                         '마운트된 작업 디스크 경로를 지정하세요. 자동 포맷은 하지 않습니다.')
    return dict(cpu_budget=cpus, memory_limit_bytes=ram, disk_probe=str(path), disk_free_bytes=free)


def write_config(plan: dict) -> Path:
    root = Path(plan['work_root'])
    root.mkdir(parents=True, exist_ok=True)
    path = root / 'job.json'
    if path.exists():
        existing = json.loads(path.read_text())
        if existing != plan['config']:
            workers = existing.get('http_range_workers')
            if workers not in (4, 16) or existing != dict(plan['config'], http_range_workers=workers):
                raise ValueError('기존 job.json과 노드/설정이 다릅니다. 별도 작업 루트를 사용하세요.')
            # 기존 수신의 RAM 예약은 유지하고 명시적인 전환 도구에서만 변경함.
            plan['config'] = existing
    else:
        with path.open('x') as stream:
            json.dump(plan['config'], stream, ensure_ascii=False, indent=2)
            stream.write('\n')
    for name in ('data/input', 'data/output', 'data/state', 'data/assets', 'scratch', 'tmp', 'cache/native'):
        (root / name).mkdir(parents=True, exist_ok=True)
    return path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('node')
    parser.add_argument('work_root', type=Path)
    parser.add_argument('--plan', action='store_true', help='호스트 검사·설치·실행 없이 배정/설정만 출력함')
    args = parser.parse_args()
    try:
        plan = build_plan(args.node, args.work_root)
        if not args.plan:
            plan['host'] = check_host(plan)
            plan['config_path'] = str(write_config(plan))
        print(json.dumps(plan, ensure_ascii=False, indent=2))
        return 0
    except (OSError, ValueError, KeyError) as error:
        print('[오류] ' + str(error), file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
