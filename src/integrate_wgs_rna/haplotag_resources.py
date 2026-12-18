"""단일 샘플 haplotag의 모든 염색체 종료 후 CPU/RAM을 단계별 재예약함."""
from pathlib import Path
import fcntl
import json
import os
import time

from .cpu_executor import WorkerBudget
from .memory_policy import GIB, memory_limit
from .pipeline.checkpoints import atomic_json


def chromosome_plan(cpus, count, alignment_counts=None):
    """인덱스 통계 또는 명시한 worker RAM으로 샘플 내부 동시 수를 계획함."""
    requested = os.environ.get('MFM_HAPLOTAG_MAX_JOBS', 'auto')
    per_worker = os.environ.get('MFM_HAPLOTAG_WORKER_MEMORY_BYTES')
    per_record = os.environ.get('MFM_HAPLOTAG_MEMORY_PER_RECORD_BYTES')
    if requested != 'auto' and (not requested.isdigit() or int(requested) < 1):
        raise ValueError('MFM_HAPLOTAG_MAX_JOBS는 auto 또는 양의 정수여야 함')
    maximum = int(requested) if requested != 'auto' else None
    report = {'worker_memory_bytes': None, 'memory_limit_bytes': None,
              'parent_memory_bytes': 4 * GIB, 'margin_percent': 10}
    if per_worker is not None and (not per_worker.isdigit() or int(per_worker) < 1):
        raise ValueError('MFM_HAPLOTAG_WORKER_MEMORY_BYTES는 양의 정수여야 함')
    if per_record is not None:
        if not per_record.isdigit() or int(per_record) < 1:
            raise ValueError('MFM_HAPLOTAG_MEMORY_PER_RECORD_BYTES는 양의 정수여야 함')
        if alignment_counts:
            limit = memory_limit()
            capacity = limit * 9 // 10 - 4 * GIB
            weights = {chrom: GIB + int(records) * int(per_record)
                       for chrom, records in alignment_counts.items()}
            if any(int(records) < 0 for records in alignment_counts.values()):
                raise ValueError('염색체 alignment 수가 음수임')
            if max(weights.values()) > capacity:
                raise MemoryError('염색체 1개의 예상 haplotag RAM이 운영 상한을 초과함')
            jobs = min(max(1, int(cpus)), max(1, count), maximum or max(1, int(cpus)))
            report.update(jobs=jobs, max_jobs=jobs, memory_model='index_records_v1',
                          memory_limit_bytes=limit, memory_capacity_bytes=capacity,
                          memory_per_record_bytes=int(per_record),
                          chromosome_alignment_records=dict(alignment_counts),
                          chromosome_memory_bytes=weights)
            return report
        if per_worker is None:
            raise ValueError('염색체별 통계가 없으면 worker RAM 대체값이 필요함')
        report['memory_fallback_reason'] = 'BAM 인덱스의 염색체별 통계 없음'
    if per_worker is not None:
        limit = memory_limit()
        worker = int(per_worker)
        capacity = (limit * 9 // 10 - 4 * GIB) // worker
        if capacity < 1:
            raise MemoryError('haplotag worker 1개의 예상 RAM이 운영 상한을 초과함')
        maximum = min(maximum, capacity) if maximum is not None else capacity
        report.update(worker_memory_bytes=worker, memory_limit_bytes=limit,
                      memory_worker_cap=capacity)
    jobs = min(max(1, int(cpus)), max(1, count))
    if maximum is not None:
        maximum = min(maximum, max(1, int(cpus)), max(1, count))
        jobs = min(jobs, maximum)
    report.update(jobs=jobs, max_jobs=maximum)
    return report


def reserve_tail(config, sample, phase, maximum=1, memory_per_cpu=0):
    value = os.environ.get('MFM_CPU_POOL_LEASE_FILE')
    if not value or config.jobs != 1:
        return None
    path = Path(value)
    root = path.parent.parent
    with (root/'pool.lock').open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        row = json.loads(path.read_text())
        if (row.get('branch'), row.get('stage'), row.get('sample')) != ('WGS', '06', sample):
            return None
        row.setdefault('haplotag_initial_memory_bytes', row['memory_bytes'])
        policy_path = root/'policy.json'
        policy = json.loads(policy_path.read_text()) if policy_path.exists() else {}
        loan = row.get('cpu_backfill')
        if (loan and policy.get('cpu_backfill', {}).get('enabled') is True
                and policy.get('cpu_backfill', {}).get('haplotag_phases') is True):
            loan['phase_reacquire_cpus'] = int(loan['cpus'])
        row['haplotag_phase'] = phase + ':waiting'
        atomic_json(path, row)
    started = time.monotonic()
    budget = WorkerBudget(maximum, maximum, True, memory_per_cpu)
    budget.base_memory = 4*GIB
    count = budget.capacity(maximum)
    while count < 1:
        time.sleep(.1)
        count = budget.capacity(maximum)
    with (root/'pool.lock').open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        row = json.loads(path.read_text())
        event = {'phase': phase, 'cpus': count, 'memory_bytes': row['memory_bytes'],
                 'memory_per_cpu': memory_per_cpu, 'queue_wait_seconds': time.monotonic()-started}
        row['haplotag_phase'] = phase
        row.setdefault('haplotag_resource_events', []).append(event)
        atomic_json(path, row)
    print('[HAPLOTAG-PHASE] '+json.dumps(event, ensure_ascii=False), flush=True)
    return count
