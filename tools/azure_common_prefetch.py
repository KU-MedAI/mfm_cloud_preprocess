#!/usr/bin/env python3
"""실행 중인 Azure 큐를 유지하며 같은 잠금·검증으로 공통 VCF를 선행 수신함."""
from __future__ import annotations

import argparse
import fcntl
import json
import os
from pathlib import Path
import re
import socket
import sys

for variable in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[variable] = '1'
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/'src'), str(ROOT/'vendor/MFM-DNARNAFM')]
from handoff import asset_restore, bundled_assets
from handoff.download_budget import memory_plan
from handoff.download_only import download_memory_lease
from handoff.resources import memory_budget


def plan(config, workers, *, root=ROOT):
    if isinstance(workers, bool) or not 1 <= workers <= 16:
        raise ValueError('범위 병렬 수는1~16이어야 함')
    match = re.fullmatch(r'azure_short_node_0([1-8])_261207', config.get('run_id', ''))
    if not match or socket.gethostname().split('.')[0] != 'mfm-wgsonly'+match[1]:
        raise ValueError('실제 Azure1~8번 호스트와 job.json의 run_id가 일치해야 함')
    config = dict(config, http_range_workers=workers)
    config['memory_limit_bytes'] = memory_budget(config)
    pool = config.get('pipeline_env', {}).get('MFM_CPU_POOL_DIR', '')
    if not pool or not Path(pool).is_absolute():
        raise ValueError('기존 전처리의 절대 CPU/RAM 공유풀 경로가 필요함')
    base, records = bundled_assets.inventory(config, root)
    if not base.is_dir():
        raise ValueError('기존 공통 자산 디렉터리가 필요함. 먼저 기본 전처리 준비를 실행하세요.')
    selected = [name for name in records if name.startswith('common_vcf/')]
    if not selected:
        raise ValueError('공통 VCF 배포 목록이 없음')
    present = 0
    remaining = 0
    for name in selected:
        target = bundled_assets.safe_path(base, name)
        part = Path(str(target)+'.part')
        if target.is_symlink() or part.is_symlink():
            raise ValueError('공통 입력/부분 파일 symlink 거부')
        if target.is_file():
            present += 1
        else:
            remaining += max(0, int(records[name]['size_bytes'])-(part.stat().st_size if part.is_file() else 0))
    return config, dict(assets_root=str(base), selected_files=len(selected), present_files=present,
                        remaining_bytes_estimate=remaining, range_workers=workers,
                        download_memory_plan=memory_plan(config),
                        note='존재/크기만의 사전집계임. 실제 수신은 기존 size/SHA256 검증을 수행함.')


def run(config, report):
    base = Path(report['assets_root'])
    os.environ['MFM_HTTP_RANGE_WORKERS'] = str(report['range_workers'])
    os.environ['MFM_RAM_LIMIT_BYTES'] = str(config['memory_limit_bytes'])
    with (base/'.azure_common_prefetch.lock').open('a+') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError('이 VM에서 공통 입력 선행 수신기가 이미 실행 중임') from None
        print('[공통 선행수신] 공유 RAM 예약 후 현재 공통 파일의 잠금 반환을 기다립니다.', flush=True)
        with download_memory_lease(config, 'AZURE_COMMON_PREFETCH'):
            # 기존 명령이 전체 공통 그룹의 잠금·부분 재개·SHA256·보고서를 관리함.
            return asset_restore.main(['--assets-root', str(base), '--group', 'panel'])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=Path('/mnt/mfm/job.json'))
    parser.add_argument('--workers', type=int, default=16)
    parser.add_argument('--dry-run', action='store_true')
    args = parser.parse_args(argv)
    config, report = plan(json.loads(args.config.read_text()), args.workers)
    print(json.dumps(report, ensure_ascii=False, indent=2), flush=True)
    if args.dry_run:
        return 0
    return run(config, report)


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        print('[중지] 받은 공통 파일과 부분 파일을 보존합니다.', file=sys.stderr)
        raise SystemExit(130)
    except (OSError, ValueError) as error:
        print('[오류] '+str(error), file=sys.stderr)
        raise SystemExit(1)
