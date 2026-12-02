"""검증된 HTSlib 입력 경로만 사용하고 특수 태그는 기존 의미로 처리함."""
import json
import subprocess
import time
from ..record_stats_parallel import NativeUnavailable, native_tool
from .input_metrics import METRIC_KEYS, MIB

ROUTE_KEYS = ('routed_primary', 'rescue_unmapped_primary', 'routed_hp1', 'routed_hp2',
              'routed_untagged', 'source_duplicate_primary', 'input_hp1', 'input_hp2',
              'input_untagged', 'input_all_primary_mapped', 'input_unmapped')


def _run(arguments, keys):
    try:
        tool = native_tool('illumina_input')
        done = subprocess.run([str(tool), *map(str, arguments)], capture_output=True, text=True)
    except (NativeUnavailable, OSError):
        return None
    if done.returncode == 75:
        return None
    if done.returncode:
        raise RuntimeError('Illumina native 입력 처리 실패: ' + done.stderr[-3000:])
    value = json.loads(done.stdout)
    counts = value['counts']
    if len(counts) != len(keys) or any(type(n) is not int or n < 0 for n in counts):
        raise RuntimeError('Illumina native 집계 계약 불일치')
    return dict(zip(keys, counts)), value['execution']


def route_region(task):
    alignment, reference, region, output, include, collect, duplicate_mode = task
    result = _run(['route', alignment, reference or '-', region, output, int(include),
                   int(collect), duplicate_mode], ROUTE_KEYS)
    if result is not None:
        print('[INPUT-ROUTE] backend=native region='+region+
              ' selected_primary='+str(result[0]['routed_primary']+result[0]['rescue_unmapped_primary']),flush=True)
    return result[0] if result is not None else None


def input_metrics(path, plan):
    cpu = int(plan['cpu_budget'])
    decode = max(0, cpu - 2)
    peak = (256 * MIB + 3 * 64 * MIB + decode * 16 * MIB) * 11 // 10
    if peak > plan['ram_budget_bytes']:
        return None
    started = time.monotonic()
    result = _run(['metrics', path, '-', decode], METRIC_KEYS)
    if result is None:
        return None
    counts, measured = result
    if measured['native_threads'] > cpu:
        raise RuntimeError('Illumina 입력 통계의 실제 thread가 grant를 초과함')
    execution = dict(plan, mode='single_pass_qname_bam', workers_requested=1,
                     workers_used=1, samtools_aux_threads=0, decode_threads=decode,
                     native_thread_limit=measured['native_threads'], max_inflight=1,
                     peak_inflight=1, batches=1, estimated_peak_rss_bytes=peak,
                     converted_sam_bytes=0, wall_seconds=round(time.monotonic()-started, 3),
                     worker_cpu_seconds=measured['cpu_seconds'],
                     worker_peak_rss_sum_bytes=measured['peak_rss_bytes'])
    return counts, execution
