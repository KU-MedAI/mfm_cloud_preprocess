#!/usr/bin/env python3
"""작은 경계·중간 입력의 모든 인덱스 바이트와 기존 BWA 정렬 결과를 대조한다."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import random
import resource
import subprocess
import tempfile
import time

SUFFIXES = ['.0123', '.amb', '.ann', '.pac', '.bwt.2bit.64']


def run(command, log, output=None):
    started = time.monotonic()
    with log.open('wb') as err, (output or log.with_suffix('.out')).open('wb') as out:
        process = subprocess.Popen(command, stdout=out, stderr=err)
        _, status, usage = os.wait4(process.pid, 0)
        process.returncode = os.waitstatus_to_exitcode(status)
    if process.returncode:
        raise RuntimeError('검증 명령 실패: ' + str(command) + '; 로그=' + str(log))
    return dict(wall_seconds=time.monotonic()-started,
                cpu_seconds=usage.ru_utime+usage.ru_stime,
                peak_rss_bytes=usage.ru_maxrss*1024)


def digest(path):
    checksum = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(4*1024**2), b''):
            checksum.update(block)
    return checksum.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--builder', required=True, type=Path)
    parser.add_argument('--baseline', required=True, type=Path)
    parser.add_argument('--work-dir', required=True, type=Path)
    parser.add_argument('--manifest', required=True, type=Path)
    args = parser.parse_args()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix='index_equivalence.', dir=args.work_dir))
    rng = random.Random(18502)
    cases = [('boundary_'+str(n), ('ACGTNacgtnRY'*20)[:n]) for n in [1, 15, 16, 31, 32, 63, 64, 65, 127]]
    cases.append(('medium', ''.join(rng.choices('ACGT', k=5_000_000))))
    records = []
    for label, sequence in cases:
        case = root / label
        case.mkdir()
        fasta = case / 'reference.fa'
        with fasta.open('w') as stream:
            stream.write('>chr1\n')
            for start in range(0, len(sequence), 80):
                stream.write(sequence[start:start+80]+'\n')
            stream.write('>chr2\n'+('ACGTN'*37)+'\n')
        metrics = {}
        for name, binary in [('baseline', args.baseline), ('streaming', args.builder)]:
            metrics[name] = run([str(binary), 'index', '-p', str(case/name), str(fasta)], case/(name+'.log'))
        files = []
        for suffix in SUFFIXES:
            before, after = Path(str(case/'baseline')+suffix), Path(str(case/'streaming')+suffix)
            original, changed = digest(before), digest(after)
            if original != changed:
                raise RuntimeError('인덱스 바이트 불일치: '+label+suffix)
            files.append(dict(suffix=suffix, sha256=changed, bytes=after.stat().st_size))
        record = dict(case=label, bases=len(sequence)+185, files=files, metrics=metrics)
        if label == 'medium':
            read1, read2 = case/'r1.fq', case/'r2.fq'
            complement = str.maketrans('ACGT', 'TGCA')
            with read1.open('w') as one, read2.open('w') as two:
                for i in range(1500):
                    start = (i*7919) % (len(sequence)-500)
                    a = sequence[start:start+150]
                    b = sequence[start+300:start+450].translate(complement)[::-1]
                    one.write(f'@R{i}/1\n{a}\n+\n'+('I'*150)+'\n')
                    two.write(f'@R{i}/2\n{b}\n+\n'+('I'*150)+'\n')
            alignments = []
            for name in ['baseline', 'streaming']:
                output = case/(name+'.sam')
                run([str(args.baseline), 'mem', '-Y', '-K', '40000000', '-t', '2',
                     str(case/name), str(read1), str(read2)], case/(name+'.map.log'), output)
                with output.open() as stream:
                    alignments.append(''.join(line for line in stream if not line.startswith('@PG\t')))
            if alignments[0] != alignments[1]:
                raise RuntimeError('기존 정렬 도구의 전체 SAM 필드 불일치')
            record['alignment_equivalence'] = True
        records.append(record)
    manifest = dict(memory_model='streaming_v1', bwa_version='2.3',
                    upstream_commit='7aa5ff6c3330490e5629ab9b7327683d2dce02d6',
                    builder_path=str(args.builder.resolve()), builder_sha256=digest(args.builder),
                    baseline_path=str(args.baseline.resolve()), byte_equivalence=True,
                    validation_scope='경계9개·5Mb 참조, 1500 paired reads의 전체 SAM 필드. 사람 전장 피크는 별도 실측 필요',
                    cases=records, work_dir=str(root))
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    args.manifest.write_text(json.dumps(manifest, ensure_ascii=False, indent=2)+'\n')
    medium = records[-1]['metrics']
    print(json.dumps({'인덱스대조':len(records), '정렬레코드동등':True,
                      '기존RSS_MB':medium['baseline']['peak_rss_bytes']/1e6,
                      '수정RSS_MB':medium['streaming']['peak_rss_bytes']/1e6,
                      '원장':str(args.manifest)},ensure_ascii=False))


if __name__ == '__main__':
    main()
