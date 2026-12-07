"""CPU/RAM을 예약하지 않고 설정된 도구 예산으로 실행·계측함."""
from pathlib import Path
import fcntl
import os
import resource
import signal
import subprocess
import time

from .gpu_compare_resources import cpu_limit
from .memory_policy import memory_limit, protect_pool_memory, register_memory_observer
from .stage_cpu_config import apply as apply_stage_cpus


def run(args, command, adjust, stage_cap, audit):
    total = cpu_limit(args.total_cpus)
    sample = int(os.environ.get('MFM_SAMPLE_CPU_BUDGET', total))
    if sample < 1:
        raise ValueError('MFM_SAMPLE_CPU_BUDGET는 양수여야 함')
    if os.environ.get('MFM_CPU_ALLOCATION_MODE') == 'fixed_sample':
        total = min(total, sample)
    _, cpus = stage_cap(args.branch, args.stage, total)
    effective = adjust(command, args.branch, args.stage, cpus)
    env = os.environ.copy()
    # 과거 실행의 예약 소유권이 하위 모듈의 재예약을 활성화하지 않게 함.
    for name in ('MFM_CPU_POOL_LEASE_FILE', 'MFM_FIXED_SAMPLE_TOKEN'):
        env.pop(name, None)
    limit = memory_limit()
    env.update(MFM_CPU_BUDGET=str(cpus), MFM_SAMPLE_CPU_BUDGET=str(cpus),
               MFM_RESOURCE_RESERVATIONS='0',
               MFM_CPU_POOL_GRANTED=str(cpus), MFM_CPU_POOL_STAGE=args.stage,
               MFM_DYNAMIC_CPU_POOL_ACTIVE='1', MFM_RAM_LIMIT_BYTES=str(limit),
               OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1')
    apply_stage_cpus(env, args.branch, args.stage, cpus)
    # 이전 예약 장부와 분리하여 새 실행의 실측 RSS만 합산함.
    root = Path(args.pool_dir) / 'unreserved'
    root.mkdir(parents=True, exist_ok=True)
    started = time.time()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    peak = 0
    print(f'[RESOURCES] branch={args.branch} stage={args.stage} sample={args.sample} '
          f'grant={cpus}/{total} CPU예약=0 RAM예약=0 queue_wait=0s', flush=True)
    try:
        process = subprocess.Popen(effective, env=env, start_new_session=True)
    except PermissionError:
        if not effective[0].endswith('.sh'):
            raise
        effective = ['bash', *effective]
        process = subprocess.Popen(effective, env=env, start_new_session=True)
    def forward(signum, _frame):
        try:
            os.killpg(process.pid, signum)
        except ProcessLookupError:
            pass
    handlers = {sig: signal.signal(sig, forward) for sig in (signal.SIGINT, signal.SIGTERM)}
    observation = None
    try:
        observation = register_memory_observer(root, dict(manager_pid=os.getpid(), child_pid=process.pid,
            sample=args.sample, branch=args.branch, stage=args.stage, started_at=started,
            cpus=0, memory_bytes=0, output_root=env.get('OUTPUT_ROOT'), run_id=env.get('RUN_ID')))
        while True:
            try:
                return process.wait(timeout=.5)
            except subprocess.TimeoutExpired:
                with (root / 'pool.lock').open('a+') as lock:
                    fcntl.flock(lock, fcntl.LOCK_EX)
                    guard = protect_pool_memory(root)
                peak = max(peak, int(guard.get('usage_by_lease', {}).get('memory_observers/' + observation.name, 0)))
    finally:
        if process.poll() is None:
            forward(signal.SIGTERM, None)
            process.wait()
        if observation is not None:
            observation.unlink(missing_ok=True)
        for sig, handler in handlers.items():
            signal.signal(sig, handler)
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        elapsed = time.time() - started
        cpu_seconds = max(0., after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime)
        audit(dict(schema='mfm_cpu_lease_v1', resource_mode='unreserved', sample=args.sample,
            branch=args.branch, stage=args.stage, total_cpus=total, granted_cpus=cpus, peak_granted_cpus=cpus,
            minimum_cpus=cpus, maximum_cpus=cpus,
            reserved_cpus=0, reserved_memory_bytes=0, final_reserved_memory_bytes=0,
            queue_wait_sec=0, elapsed_sec=elapsed, started_at=started, finished_at=started+elapsed,
            actual_cpu_seconds=cpu_seconds, average_used_cores=cpu_seconds/max(elapsed, .000001),
            sampled_leased_cpu_seconds=0, configured_cpu_seconds=cpus*elapsed,
            peak_tree_rss_observed_bytes=peak, peak_single_process_rss_bytes=int(after.ru_maxrss)*1024,
            memory_limit_bytes=limit, cpu_allocation_mode=env.get('MFM_CPU_ALLOCATION_MODE', 'dynamic'),
            sample_cpu_budget=sample, affinity_cpu_ids=sorted(os.sched_getaffinity(0)),
            resource_measurement_scope='CPU는 완료한 자식 누계, RSS는 약 2초 간격 관측값임. CPU 예산과 예약0을 구분함.',
            command=command, effective_command=effective, exit_code=process.returncode))
