"""BWA-MEM2 SAM stream에서 운반용 OD tag를 source duplicate flag로 복원한다."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

# SAM 복원에 불필요한 package 초기화(NumPy/Zarr codec)를 실행하지 않음.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from record_stats_parallel import NativeUnavailable, native_tool


def restore_stream_pysam(mode: str) -> dict[str, int]:
    import pysam
    counts = {"records": 0, "od_records": 0, "duplicate_flags_restored": 0}
    with pysam.AlignmentFile("-", "r") as source:
        with pysam.AlignmentFile("-", "wb", header=source.header) as destination:
            for read in source.fetch(until_eof=True):
                counts["records"] += 1
                carried = read.has_tag("OD") and int(read.get_tag("OD")) == 1
                if carried:
                    counts["od_records"] += 1
                    if mode == "preserve_source":
                        read.is_duplicate = True
                        counts["duplicate_flags_restored"] += 1
                    read.set_tag("OD", None)
                destination.write(read)
    return counts


def restore_stream_sam(mode: str) -> dict[str, int]:
    """BWA의 SAM 바이트를 유지하고 OD=1 레코드만 수정한다."""
    counts = {"records": 0, "od_records": 0, "duplicate_flags_restored": 0}
    source, destination = sys.stdin.buffer, sys.stdout.buffer
    header = True
    for line in source:
        if header and line.startswith(b"@"):
            destination.write(line)
            continue
        header = False
        counts["records"] += 1
        if b"\tOD:" not in line:
            destination.write(line)
            continue
        ending = b"\r\n" if line.endswith(b"\r\n") else b"\n" if line.endswith(b"\n") else b""
        fields = line[:-len(ending)].split(b"\t") if ending else line.split(b"\t")
        if len(fields) < 11:
            raise ValueError("SAM 레코드의 필수 열이 11개보다 적습니다.")
        kept = fields[:11]
        carried = False
        for field in fields[11:]:
            if field.startswith(b"OD:") and int(field.split(b":", 2)[2]) == 1:
                carried = True
            else:
                kept.append(field)
        if carried:
            counts["od_records"] += 1
            if mode == "preserve_source":
                kept[1] = str(int(kept[1]) | 0x400).encode()
                counts["duplicate_flags_restored"] += 1
        destination.write(b"\t".join(kept) + ending)
    destination.flush()
    return counts


def restore_stream(mode: str) -> dict[str, int]:
    engine = os.environ.get("MFM_DUP_RESTORE_ENGINE", "auto")
    if engine in {"auto", "native"}:
        try:
            tool = native_tool('restore_tags')
            process = subprocess.Popen([str(tool), '--sam-stream', mode],
                                       stdin=sys.stdin.buffer, stdout=sys.stdout.buffer,
                                       stderr=subprocess.PIPE)
        except (NativeUnavailable, OSError):
            # 준비/exec 실패는 아직 stdin을 소비하지 않았으므로 기존 경로로 복귀함.
            if engine == 'native':raise
            return restore_stream_sam(mode)
        with process:
            _, stderr = process.communicate()
        if process.returncode:
            raise RuntimeError('SAM duplicate 복원 실패: '+stderr.decode(errors='replace')[-3000:])
        counts = json.loads(stderr)
        if (not isinstance(counts, dict)
                or set(counts) != {'records', 'od_records', 'duplicate_flags_restored'}
                or any(type(value) is not int or value < 0 for value in counts.values())
                or counts['od_records'] > counts['records']
                or counts['duplicate_flags_restored'] != (counts['od_records'] if mode == 'preserve_source' else 0)):
            raise ValueError('native SAM duplicate 집계 계약 불일치')
        return counts
    if engine == "sam":
        return restore_stream_sam(mode)
    if engine == "pysam":
        return restore_stream_pysam(mode)
    raise ValueError("MFM_DUP_RESTORE_ENGINE은 auto/native/sam/pysam이어야 합니다.")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=("preserve_source", "none"), required=True)
    args = parser.parse_args()
    engine = os.environ.get('MFM_DUP_RESTORE_ENGINE', 'auto')
    if engine in {'auto', 'native'}:
        try:
            tool = native_tool('restore_tags')
            # Python 대기 부모를 남기지 않고 기존 PID/pipe/affinity를 그대로 사용함.
            os.execv(str(tool), [str(tool), '--sam-stream', args.mode])
        except (NativeUnavailable, OSError):
            if engine == 'native':raise
        counts = restore_stream_sam(args.mode)
    else:
        counts = restore_stream(args.mode)
    print(json.dumps(counts, sort_keys=True), file=sys.stderr)


if __name__ == "__main__":
    main()
