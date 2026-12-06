"""명시한 저메모리 실행의 입장 예약과 검증된 인덱스 생성기를 공유한다."""
from pathlib import Path
import hashlib
import json
import os

GIB = 1024**3
HAPLOTAG_WORKER_MEMORY = 24*GIB


def enabled(environment=None):
    env = os.environ if environment is None else environment
    return env.get('MFM_MEMORY_PROFILE_RESOLVED', env.get('MFM_MEMORY_PROFILE')) == 'low'


def chromosome_jobs(cpus, memory_bytes):
    return max(1, min(int(cpus), (int(memory_bytes) - 4*GIB) // HAPLOTAG_WORKER_MEMORY))


def stage_memory(branch, stage, cpus=16, limit_bytes=64*GIB):
    """부모4GiB는 SAMPLE 예약에 별도 포함한다. 도구 실행 전 재예약은 유지한다."""
    stage = str(stage).zfill(2)
    if branch.upper() == 'WGS':
        if stage == '03':
            from .public_vcf_parallel import entry_memory
            return entry_memory(max(1, int(cpus)))
        if stage == '06':
            room = int(limit_bytes)*9//10 - 4*GIB
            jobs = chromosome_jobs(cpus, room)
            return 4*GIB + jobs*HAPLOTAG_WORKER_MEMORY
        return {'01':32, '02':32, '04':24, '08':32, '09':4, '10':4,
                '11':8, '12':4, '23':24, '24':4}.get(stage, 24)*GIB
    if branch.upper() == 'RNA':
        if stage == '17':
            from .markdup_resources import markdup_memory_bytes
            return markdup_memory_bytes(int(os.environ.get('RNA_MARKDUP_HEAP_GB', '4')))
        # STAR는 실제 FASTA/인덱스 크기로 명령 직전 자신의 임대를 다시 예약한다.
        return {'13':32, '14':8, '15':4, '16':4, '18':24, '19':16,
                '20':32, '21':24, '22':24, '23':24, '24':4, '25':24,
                '26':4}.get(stage, 24)*GIB
    return None


def row_environment(config, row):
    env = dict(config.get('pipeline_env', {}))
    env.update(config.get('sample_pipeline_env', {}).get(row.get('sample_id', ''), {}))
    return env


def starting_memory(row, config):
    env = row_environment(config, row)
    if not enabled(env):
        return None
    if not (row.get('platform') == 'illumina' and row.get('read_type') == 'short_read'
            and row.get('vcf_source') == 'illumina_panel' and row.get('phase_source') == 'provided'
            and row.get('wgs_input_format') in {'bam', 'cram'}):
        raise ValueError('low 메모리 프로파일은 제공 phased panel·정렬 BAM/CRAM Illumina만 검증함')
    cpus = config.get('sample_cpus', 16)
    cpus = 16 if cpus == 'auto' else int(cpus)
    return stage_memory('WGS', env.get('WGS_START_AT', '01'), cpus,
                        int(config.get('memory_limit_bytes', 64*GIB)))


def control_memory(config):
    return (4 if enabled(config.get('pipeline_env', {})) else 16)*GIB


def index_builder():
    """기존 BWA 형식과의 바이트 동등성을 확인한 생성기만 낮은 RAM 모델을 사용한다."""
    if not enabled():
        return None
    path = os.environ.get('MFM_BWA_INDEX_BUILD_MANIFEST')
    if not path:
        raise ValueError('low 프로파일의 BWA 인덱스 생성기 검증 원장이 없음')
    record = json.loads(Path(path).read_text())
    binary = Path(record['builder_path'])
    if (record.get('memory_model') != 'streaming_v1' or record.get('byte_equivalence') is not True
            or record.get('bwa_version') != '2.3' or not os.access(binary, os.X_OK)
            or hashlib.sha256(binary.read_bytes()).hexdigest() != record.get('builder_sha256')):
        raise ValueError('저메모리 BWA 생성기 검증/바이너리 서명이 일치하지 않음')
    return binary
