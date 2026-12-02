"""reference·HAP·스레드·sort·QC 버퍼를 합산한 정렬 RAM 예약 모델임."""
import os
from ..memory_policy import GIB


def alignment_memory(config, lengths, haps, threads, sort_threads, environment=None):
    env = os.environ if environment is None else environment
    mode = env.get('MFM_REALIGN_MEMORY_MODEL', 'reference_v2')
    if mode not in {'reference_v2', 'legacy192'}:
        raise ValueError('MFM_REALIGN_MEMORY_MODEL은 reference_v2|legacy192여야 함')
    if not lengths or haps < 1 or haps > len(lengths) or threads < 1 or sort_threads < 0:
        raise ValueError('정렬 RAM 예상의 HAP/길이/스레드 값이 올바르지 않음')
    from .align_resources import parse_memory
    longest = max(int(value) for value in lengths.values())
    if longest < 1:
        raise ValueError('reference 길이는 양수여야 함')
    sort_unit = parse_memory(config.sort_mem)
    if sort_unit < 1:
        raise ValueError('sort 버퍼는 양수여야 함')
    reference = longest * 16 * haps
    minimap=str(getattr(config,'platform','')).lower() in {'hifi','ont','pacbio_hifi','nanopore'}
    shared_buffers = (28 if minimap else 24) * GIB * haps
    verified_index = (mode == 'reference_v2' and env.get('MFM_WGS_BACKEND', 'cpu') == 'cpu'
                      and str(getattr(config, 'platform', '')).lower() == 'illumina'
                      and getattr(config, 'illumina_aligner', 'bwa-mem2') == 'bwa-mem2'
                      and getattr(config, 'output_qc_separate', False)
                      and getattr(config, 'bwa_index_file_bytes', 0) > 0)
    if verified_index:
        reference = (int(config.bwa_index_file_bytes) * 2 + 2 * GIB) * haps
        # 출력 QC는 실행 전에 자체 RAM을 다시 예약하므로 mapping과 중복하지 않음.
        shared_buffers = 0
    decoder=int(env.get('MFM_MINIMAP_DECODE_THREADS_EFFECTIVE',getattr(config,'input_decode_threads',0)))
    fastq = (int(env.get('MFM_ILLUMINA_FASTQ_THREADS_EFFECTIVE', getattr(config,'fastq_threads',0)))
             if str(getattr(config,'platform','')).lower() == 'illumina' else 0)
    if fastq < 0:raise ValueError('FASTQ 해독 스레드는 음수일 수 없음')
    fastq_extra = fastq + int(fastq > 0)
    threads_buffer = (threads+decoder+fastq_extra) * (GIB // 4) * haps
    pipeline_buffer = 4 * GIB * haps
    # samtools sort는 -@ 0/1에서 1개, 그 이상은 -@ 수만큼 버퍼를 할당함.
    sort_buffer = sort_unit * max(1, sort_threads) * haps
    raw = reference + shared_buffers + threads_buffer + pipeline_buffer + sort_buffer
    if mode == 'legacy192':
        estimated = max(192 * GIB, (reference + shared_buffers + sort_buffer) * 11 // 10)
    else:
        estimated = max(32 * GIB, (raw * 11 + 9) // 10)
    # GiB 단위로 올림하며 입력 크기·스레드가 증가할 때 단조 증가함.
    reserved = (estimated + GIB - 1) // GIB * GIB
    if env.get('MFM_WGS_BACKEND','cpu')=='parabricks':
        estimated=max(estimated,haps*(int(env.get('MFM_GPU_HOST_MEMORY_BYTES',str(128*GIB)))+8*GIB)*11//10)
        reserved=(estimated+GIB-1)//GIB*GIB
    return {'schema': 'mfm_alignment_memory_v2', 'mode': mode,
            'reference_bases_per_hap': longest, 'active_haps': haps,
            'reference_index_bytes': reference, 'hap_qc_buffers_bytes': shared_buffers,
            'thread_buffers_bytes': threads_buffer, 'input_decode_threads':decoder,
            'fastq_decode_threads':fastq, 'fastq_extra_threads':fastq_extra,
            'pipeline_buffers_bytes': pipeline_buffer,
            'sort_buffers_bytes': sort_buffer, 'margin_percent': 10,
            'raw_estimated_bytes': raw, 'model_margin_bytes': max(0, reserved-raw),
            'output_qc_reserved_separately': verified_index,
            'estimation_basis': ('검증된 index 파일2배+2GiB/HAP·mapping 버퍼; 출력QC 별도 예약' if verified_index
                                 else 'reference/thread/sort 입력 기반 보수적 모델; 실측 보정 전'),
            'reserved_memory_bytes': reserved}
