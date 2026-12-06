#!/usr/bin/env python3
"""실행 중인 Azure 큐를 유지하며 같은 잠금·검증으로 공통 VCF를 선행 수신함."""
from __future__ import annotations

import argparse
import fcntl
import hashlib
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


def run(config, report, *, wait=False):
    base = Path(report['assets_root'])
    os.environ['MFM_HTTP_RANGE_WORKERS'] = str(report['range_workers'])
    os.environ['MFM_RAM_LIMIT_BYTES'] = str(config['memory_limit_bytes'])
    with (base/'.azure_common_prefetch.lock').open('a+') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:
            if not wait:
                raise ValueError('이 VM에서 공통 입력 선행 수신기가 이미 실행 중임') from None
            print('[재개] 기존 선행 수신기의 종료 뒤 최신 검증 기준으로 이어받습니다.',flush=True)
            fcntl.flock(lock, fcntl.LOCK_EX)
        print('[공통 선행수신] 공유 RAM 예약 후 현재 공통 파일의 잠금 반환을 기다립니다.', flush=True)
        with download_memory_lease(config, 'AZURE_COMMON_PREFETCH'):
            # 기존 명령이 전체 공통 그룹의 잠금·부분 재개·SHA256·보고서를 관리함.
            return asset_restore.main(['--assets-root', str(base), '--group', 'panel'])


def existing_queue(config):
    """현재 VM과 같은 실행 장부·선택 순서만 반환함."""
    from handoff import planner
    states=[]
    for path in Path(config['state_root']).glob('cloud_azure_main*/effective_config.json'):
        stored=json.loads(path.read_text())
        if stored.get('run_id')==config['run_id']:
            states.append((path,stored))
    if not states:
        return None
    if len(states)!=1:
        raise ValueError('같은 VM의 기존 큐가 여러 개임. 재개 대상 확인 필요')
    path,stored=states[0]
    if (Path(stored['state_root']).resolve()!=path.parent.resolve()
            or stored.get('selection_target')!='azure_main'
            or any(stored.get(k)!=config[k] for k in ('data_root','output_root','bundled_assets_root'))):
        raise ValueError('기존 큐와 현재 VM 입력/출력 경로가 다름')
    rows=planner.read_tsv(path.parent/'selected_samples.tsv')
    fingerprint=hashlib.sha256('\n'.join(r['sample_id'] for r in rows).encode()).hexdigest()
    if fingerprint!=stored.get('selection_fingerprint'):
        raise ValueError('기존 큐의 샘플 목록/순서가 다름')
    return stored,rows


def retry_failed_downloads(config):
    """실패한 수신만 공식 재개 요청으로 되돌림. 현재 계산/수신은 종료하지 않음."""
    from handoff import download_only, queue_recovery
    from handoff.local_queue import locked
    selected=existing_queue(config)
    if selected is None:
        print('[재개] 기존 큐 기록이 없음. 기본 실행 명령으로 시작하세요.',flush=True)
        return []
    stored,rows=selected
    path=Path(stored['state_root'])/'effective_config.json'
    download_state=Path(download_only.configure(stored)['state_root'])
    failed=[]
    for row in rows:
        sample=row['sample_id']
        record=download_state/'samples'/(sample+'.json')
        compute=path.parent/'samples'/(sample+'.json')
        if (record.is_file() and json.loads(record.read_text()).get('status')=='failed'
                and not locked(path.parent,sample)
                and not (compute.is_file() and json.loads(compute.read_text()).get('status')=='success')):
            failed.append(sample)
    if failed:
        result=queue_recovery.enqueue(stored,rows,failed,'01',False,False,download_only.atomic_json)
        print(json.dumps(result,ensure_ascii=False),flush=True)
    else:
        print('[재개] 실패한 다운로드 없음. 현재 수신/계산을 유지합니다.',flush=True)
    return failed


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=Path('/mnt/mfm/job.json'))
    parser.add_argument('--workers', type=int, default=16)
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--retry-failed-downloads', action='store_true',
                        help='기존 큐의 실패한 다운로드만 공식 Stage01 재개 요청으로 등록함')
    args = parser.parse_args(argv)
    config, report = plan(json.loads(args.config.read_text()), args.workers)
    print(json.dumps(report, ensure_ascii=False, indent=2), flush=True)
    if args.dry_run:
        return 0
    if args.retry_failed_downloads:
        retry_failed_downloads(config)
    return run(config, report, wait=args.retry_failed_downloads)


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        print('[중지] 받은 공통 파일과 부분 파일을 보존합니다.', file=sys.stderr)
        raise SystemExit(130)
    except (OSError, ValueError) as error:
        print('[오류] '+str(error), file=sys.stderr)
        raise SystemExit(1)
