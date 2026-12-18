"""본문 재해시 없이 복사 확인과 소유 송신본의 변경 여부를 검사한다."""
from pathlib import Path, PurePosixPath
import hashlib
import json
import os
import stat


def verification_mode(value):
    if value not in {'sha256_all_files', 'rsync_copy_v1'}:
        raise ValueError('지원하지 않는 NAS 확인 방식입니다.')
    return value


def digest(path):
    result = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 << 20), b''):
            result.update(block)
    return result.hexdigest()


def verify_copy(directory, inventory, expected, *, source_snapshot=False, allow_missing=False):
    """소형 목록 SHA·정확한 경로/크기/개수를 확인한다. 본문 SHA 검사는 아니다."""
    directory = Path(directory)
    if directory.is_symlink() or not directory.is_dir():
        raise ValueError('복사 확인 경로가 일반 디렉터리가 아닙니다.')
    if Path(inventory).is_symlink() or digest(inventory) != expected['inventory_sha256']:
        raise ValueError('수신 파일 목록 SHA가 다릅니다.')
    names = {}
    with Path(inventory).open() as stream:
        for line in stream:
            row = json.loads(line)
            name = row['path']
            relative = PurePosixPath(name)
            if (not name or relative.is_absolute() or '..' in relative.parts or
                    str(relative) != name or name in names or '\x00' in name):
                raise ValueError('복사 파일 목록의 경로가 올바르지 않습니다.')
            if not isinstance(row['size'], int) or row['size'] < 0:
                raise ValueError('복사 파일 크기가 올바르지 않습니다.')
            names[name] = row
    if len(names) != expected['file_count'] or sum(x['size'] for x in names.values()) != expected['total_bytes']:
        raise ValueError('복사 목록의 파일 수/용량이 배치와 다릅니다.')
    observed = set()

    def walk(folder):
        with os.scandir(folder) as entries:
            for entry in entries:
                name = Path(entry.path).relative_to(directory).as_posix()
                if source_snapshot and name == 'metadata/nas_archive.json':
                    continue
                info = entry.stat(follow_symlinks=False)
                if stat.S_ISDIR(info.st_mode):
                    walk(entry.path)
                    continue
                if not stat.S_ISREG(info.st_mode):
                    raise ValueError('복사 대상 링크/특수파일 거부: ' + name)
                row = names.get(name)
                if row is None or info.st_size != row['size']:
                    raise ValueError('복사 파일 목록/크기 불일치: ' + name)
                if source_snapshot:
                    snapshot = [info.st_dev, info.st_ino, info.st_mtime_ns, info.st_ctime_ns]
                    if row.get('source_stat') != snapshot:
                        raise ValueError('목록 작성 후 송신 파일이 변경됨: ' + name)
                observed.add(name)
    walk(directory)
    missing = set(names) - observed
    if missing and (not allow_missing or any(PurePosixPath(x).parts[0] not in {'compact', 'rna_personal'} for x in missing)):
        raise ValueError('복사 파일이 누락되었습니다.')
    return observed
