"""검증된 기존 인덱스를 재사용하거나 원본에서 인덱스를 원자적으로 생성한다."""
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time

from .downloads import safe_path, verify


def signature(path):
    stat = path.stat()
    return dict(size=stat.st_size, mtime_ns=stat.st_mtime_ns, ctime_ns=stat.st_ctime_ns)


def save_receipt(path, report):
    temporary = path.with_suffix('.json.part')
    temporary.write_text(json.dumps(report, ensure_ascii=False, indent=2) + '\n')
    os.replace(temporary, path)


def generate(resource, data_root, threads, reason):
    target = safe_path(data_root, resource['path'])
    if target.suffix not in {'.crai', '.bai', '.tbi'}:
        raise ValueError('지원하지 않는 인덱스 경로: ' + str(target))
    parent = target.with_suffix('')
    if not parent.is_file() or not parent.stat().st_size:
        raise ValueError('index 생성용 원본이 없습니다: ' + str(parent))
    state = Path(data_root) / '.download_records'
    state.mkdir(parents=True, exist_ok=True)
    key = hashlib.sha256(str(target).encode()).hexdigest()
    record = state / (key + '.json')
    with (state / (key + '.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        old = json.loads(record.read_text()) if record.exists() else {}
        before = signature(parent)
        current = signature(target) if target.is_file() else None
        if (current and old.get('status') in {'verified', 'generated_index'}
                and old.get('signature') == current
                and old.get('generated_from') == str(parent)
                and old.get('generated_from_signature') == before):
            if old.get('url') != resource['url']:
                old['url'] = resource['url']
                save_receipt(record, old)
            resource['actual_index_bytes'] = current['size']
            return target
        parent_changed = old.get('generated_from') and old.get('generated_from_signature') != before
        # 이미 받은 정상 원본 인덱스도 재사용한다. 체크섬 없는 사용자 파일은 추측하지 않는다.
        reuse = (not parent_changed and resource.get('checksum')
                 and verify(target, resource.get('size_bytes'), resource['checksum'], resource.get('checksum_type', 'md5')))
        if reuse:
            if signature(parent) != before or signature(target) != current:
                raise ValueError('검증 중 입력 파일이 변경되었습니다.')
            report = dict(old, path=str(target), url=resource['url'], owned=bool(old.get('owned', False)),
                          status='verified', size_bytes=current['size'], signature=current,
                          checksum=resource['checksum'], checksum_type=resource.get('checksum_type', 'md5'))
        else:
            if target.exists() and not old.get('owned'):
                raise ValueError('기존 사용자 index는 덮어쓰지 않습니다: ' + str(target))
            fd, temporary = tempfile.mkstemp(prefix=target.name + '.', suffix='.part', dir=target.parent)
            os.close(fd)
            try:
                if target.suffix == '.tbi':
                    command = ['bcftools', 'index', '--tbi', '--force', '--output', temporary, str(parent)]
                else:
                    command = ['samtools', 'index', '-@', str(max(0, int(threads) - 1)), '-o', temporary, str(parent)]
                subprocess.run(command, check=True)
                if not Path(temporary).stat().st_size or signature(parent) != before:
                    raise ValueError('index 생성 중 원본이 변경되었거나 출력이 없습니다.')
                os.replace(temporary, target)
            finally:
                Path(temporary).unlink(missing_ok=True)
            report = dict(path=str(target), url=resource['url'], owned=True, status='generated_index',
                          command=command, reason=reason, signature=signature(target), size_bytes=target.stat().st_size)
        report.update(generated_from=str(parent), generated_from_signature=before, time=time.time())
        save_receipt(record, report)
        resource['index_fallback'] = reason
        resource['actual_index_bytes'] = report['size_bytes']
    return target
