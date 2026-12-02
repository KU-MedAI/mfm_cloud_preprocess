"""신규 샘플의 임시 작업만 로컬 디스크에 두며 소유권·공간·재개를 검사함."""
from contextlib import contextmanager
from pathlib import Path
import fcntl
import hashlib
import json
import os
import shutil
import socket
import tempfile
import time
import uuid


SCHEMA = 'mfm_local_scratch_v1'
GIB = 1024**3


def _write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('w', dir=path.parent, delete=False) as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2)
        handle.write('\n')
        temporary = Path(handle.name)
    os.replace(temporary, path)


def _start(pid):
    try:
        return Path(f'/proc/{pid}/stat').read_text().rsplit(')', 1)[1].split()[19]
    except (OSError, IndexError):
        return None


def _alive(owner):
    return (owner.get('host') == socket.gethostname()
            and owner.get('pid_start') is not None
            and _start(owner.get('pid')) == owner['pid_start'])


def _filesystem(path):
    matches = []
    for line in Path('/proc/self/mountinfo').read_text().splitlines():
        fields = line.split(); separator = fields.index('-')
        mount = Path(fields[4].replace('\\040', ' ').replace('\\134', '\\'))
        if path == mount or mount in path.parents:
            matches.append((len(mount.parts), fields[separator + 1]))
    return max(matches)[1] if matches else ''


def _store(path):
    path = Path(path)
    if not path.is_absolute():raise ValueError('scratch 루트는 절대 경로여야 함')
    if path == Path('/') or path.resolve() != path:
        raise ValueError('scratch 루트는 링크가 아닌 전용 절대 경로여야 함')
    path.mkdir(parents=True, exist_ok=True, mode=0o700)
    if path.stat().st_uid != os.getuid():
        raise ValueError('scratch 루트의 소유자가 현재 사용자와 다름')
    if _filesystem(path) not in {'xfs', 'ext4', 'ext3', 'ext2', 'btrfs', 'zfs', 'overlay'}:
        raise ValueError('scratch는 로컬 디스크여야 함: tmpfs/공유 스토리지는 사용할 수 없음')
    marker = path / '.mfm_scratch_store.json'
    expected = {'schema': 'mfm_scratch_store_v1', 'uid': os.getuid()}
    if marker.exists():
        if marker.is_symlink() or json.loads(marker.read_text()) != expected:
            raise ValueError('scratch 저장소 소유권 표식 불일치')
    else:
        _write(marker, expected)
    for name in ('samples', 'claims', 'locks'):
        area = path / name
        if area.is_symlink():raise ValueError('scratch 관리 경로의 링크는 허용하지 않음')
        area.mkdir(exist_ok=True)
    return path


def _used(path):
    total = 0
    for here, _, files in os.walk(path, followlinks=False):
        for name in files:
            p = Path(here) / name
            try:
                if not p.is_symlink():total += p.stat().st_blocks * 512
            except FileNotFoundError:
                pass
    return total


def estimate(row, env):
    """압축 CRAM의 팽창·준비/정렬 복사본·두 HAP index를 보수적으로 합산함."""
    wgs = int(row.get('wgs_input_bytes') or 0)
    rna = int(row.get('rna_input_bytes') or 0)
    if env.get('MFM_WGS_PAYLOAD') == 'sequence_only':wgs = 0
    if env.get('MFM_SEQUENCE_DEFER_RNA') == '1':rna = 0
    factor = 16 if row.get('wgs_input_format', '').lower() == 'cram' else 4
    return dict(wgs_input_bytes=wgs, rna_input_bytes=rna, wgs_expansion_factor=factor,
                fixed_bytes=96*GIB, estimated_peak_bytes=factor*wgs + 8*rna + 96*GIB)


def _paths(store, key, sample):
    return store/'samples'/key/sample, store/'claims'/(key+'.json'), store/'locks'/(key+'.lock')


def _verify(root, sample, work, output_root, *, allow_unlinked=False):
    receipt = json.loads((root/'metadata/local_scratch.json').read_text())
    store = _store(receipt['scratch_root'])
    key = hashlib.sha256(str(work).encode()).hexdigest()[:24]
    base, _, lock = _paths(store, key, sample)
    expected = dict(schema=SCHEMA, uid=os.getuid(), host=socket.gethostname(),
                    sample=sample, key=key, final_root=str(root), work_path=str(work),
                    output_root=str(output_root), scratch_root=str(store), base=str(base))
    if any(receipt.get(k) != v for k, v in expected.items()):
        raise ValueError('scratch 영수증의 샘플/출력/호스트/소유권이 다름')
    valid_link = work.is_symlink() and work.resolve() == base/'work'
    if (not valid_link and not (allow_unlinked and not work.exists() and not work.is_symlink())) or base.resolve() != base:
        raise ValueError('scratch 작업 링크 또는 실제 경로 불일치; 자동 이동/삭제하지 않음')
    owner_path = base/'owner.json'
    if owner_path.is_symlink() or not owner_path.is_file():
        raise ValueError('로컬 scratch가 없거나 소유권 표식이 사라짐; 준비 단계부터 복구 필요')
    owner = json.loads(owner_path.read_text())
    if any(owner.get(k) != v for k, v in expected.items()) or owner.get('token') != receipt.get('token'):
        raise ValueError('scratch 로컬 표식과 영수증 불일치')
    return receipt, base, lock


def cleanup_targets(root, sample, work, output_root):
    """기존 최종 QC를 통과한 cleanup 자식에서만 외부 작업 경로 삭제를 허용함."""
    root, work, output_root = Path(root).resolve(), Path(work).absolute(), Path(output_root).resolve()
    if output_root/'_work' not in work.parents or work.parent.resolve() != work.parent:
        raise ValueError('scratch 논리 work는 output/_work 아래여야 함')
    receipt, base, lock = _verify(root, sample, work, output_root)
    if os.environ.get('MFM_LOCAL_SCRATCH_TOKEN') != receipt['token'] or not _alive(receipt):
        raise ValueError('활성 scratch worker의 정리 권한이 없음; 공식 worker로 재개해야 함')
    with lock.open('a') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            # 삭제 도중 실패해도 owner는 남겨 다음 공식 worker가 검증·재개하게 함.
            return [work, *(p for p in base.iterdir() if p.name != 'owner.json')]
    raise ValueError('scratch 소유 잠금이 유지되지 않아 삭제를 거부함')


@contextmanager
def workspace(config, row, root, work, env, executor='local'):
    """이미 자료가 있는 작업은 유지하며 신규 worker의 자식 환경만 변경함."""
    env = dict(env); root = Path(root).resolve(); work = Path(work).absolute()
    output = Path(config['output_root']).resolve()
    sample = row['sample_id']
    if sample in {'', '.', '..'} or Path(sample).name != sample or root.name != sample or work.name != sample:
        raise ValueError('scratch 샘플명과 작업/결과 경로 불일치')
    if output not in root.parents or output/'_work' in root.parents:
        raise ValueError('scratch의 최종 샘플은 output의 결과 경로 안에 있어야 함')
    receipt_path = root/'metadata/local_scratch.json'
    old = json.loads(receipt_path.read_text()) if receipt_path.is_file() else {}
    policy = {}
    if executor == 'local' and not os.environ.get('SLURM_JOB_ID'):
        pool = config.get('pipeline_env', {}).get('MFM_CPU_POOL_DIR')
        path = Path(pool)/'policy.json' if pool else None
        if path and path.is_file():policy = json.loads(path.read_text()).get('local_scratch', {})
    requested = env.get('MFM_SCRATCH_ROOT') or policy.get('root')
    resumed = old.get('schema') == SCHEMA and (work.is_symlink() or
              (old.get('status') in {'active', 'retained'} and Path(old['base']).exists()))
    if resumed:requested = old['scratch_root']
    if not requested:
        yield env
        return
    if output/'_work' not in work.parents or work.parent.resolve() != work.parent:
        raise ValueError('scratch 연결 전 논리 work 경계를 확인할 수 없음')

    def fallback(reason, **extra):
        for name in ('MFM_SCRATCH_ROOT', 'MFM_STAGE11_SCRATCH_ROOT', 'MFM_STAGE12_SCRATCH_ROOT'):
            env.pop(name, None)
        _write(receipt_path, dict(schema=SCHEMA, status='fallback', reason=reason, time=time.time(), **extra))

    legacy = any((root/name).exists() for name in ('work', 'haplotagged', 'realigned', 'individual_fasta', 'rna_personal'))
    if not resumed and (work.exists() or work.is_symlink() or legacy):
        fallback('기존 작업/개인 결과의 경로를 유지함')
        yield env
        return
    if env.get('MFM_WGS_PAYLOAD') != 'sequence_only' and not int(row.get('wgs_input_bytes') or 0):
        fallback('WGS 입력 크기가 없어 NVMe 피크를 계산할 수 없음')
        yield env
        return
    store = _store(requested)
    key = hashlib.sha256(str(work).encode()).hexdigest()[:24]
    base, claim, lock = _paths(store, key, row['sample_id'])
    plan = estimate(row, env)
    floor = int(env.get('MFM_SCRATCH_MIN_FREE_BYTES') or policy.get('min_free_bytes', 500_000_000_000))
    if floor < 0:raise ValueError('scratch 최소 여유는 음수일 수 없음')
    with lock.open('a') as handle:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if resumed:_verify(root, row['sample_id'], work, output, allow_unlinked=True)
        elif base.exists():raise ValueError('영수증 없는 scratch를 덮어쓰지 않음: '+str(base))
        with (store/'admission.lock').open('a') as admission:
            fcntl.flock(admission, fcntl.LOCK_EX)
            remaining = 0
            for path in (store/'claims').glob('*.json'):
                if path == claim:continue
                other = json.loads(path.read_text())
                if _alive(other):
                    other_base, _, _ = _paths(store, path.stem, other['sample'])
                    remaining += max(0, int(other['estimated_peak_bytes'])-_used(other_base))
            free = shutil.disk_usage(store).free
            required = max(0, plan['estimated_peak_bytes']-_used(base))
            if free-remaining-required < floor:
                if resumed:raise ValueError('재개할 NVMe scratch 공간 부족; 자료는 보존함')
                fallback('NVMe 공간 예산 부족으로 기존 Lustre 작업 경로 사용',
                         free_bytes=free, reserved_remaining_bytes=remaining, plan=plan)
                owner = None
            else:
                base.mkdir(parents=True, exist_ok=resumed)
                if base.resolve() != base:raise ValueError('scratch 샘플 경로에 링크가 있음')
                token = uuid.uuid4().hex
                owner = dict(schema=SCHEMA, uid=os.getuid(), host=socket.gethostname(),
                         pid=os.getpid(), pid_start=_start(os.getpid()), token=token,
                         sample=row['sample_id'], key=key, output_root=str(output),
                         final_root=str(root), work_path=str(work), scratch_root=str(store),
                         base=str(base), plan=plan, estimated_peak_bytes=plan['estimated_peak_bytes'],
                         free_bytes_at_admission=free, reserved_remaining_bytes=remaining,
                         min_free_bytes=floor, status='active', time=time.time())
                _write(base/'owner.json', owner)
                if not work.is_symlink():
                    (base/'work').mkdir(exist_ok=True)
                    work.parent.mkdir(parents=True, exist_ok=True)
                    work.symlink_to(base/'work', target_is_directory=True)
                _write(receipt_path, owner); _write(claim, owner)
        if owner is None:
            yield env
            return
        (base/'work').mkdir(exist_ok=True)
        temporary = base/'tmp'; temporary.mkdir(exist_ok=True)
        env.update(MFM_SCRATCH_ROOT=str(base), MFM_STAGE11_SCRATCH_ROOT=str(base/'stage11'),
                   MFM_STAGE12_SCRATCH_ROOT=str(base/'stage12'), TMPDIR=str(temporary),
                   MFM_LOCAL_SCRATCH_TOKEN=token)
        try:
            yield env
        finally:
            with (store/'admission.lock').open('a') as admission:
                fcntl.flock(admission, fcntl.LOCK_EX)
                if not work.is_symlink() and list(base.iterdir()) == [base/'owner.json']:
                    (base/'owner.json').unlink(); base.rmdir()
                owner.update(status='retained' if base.exists() else 'cleaned', finished=time.time())
                _write(receipt_path, owner)
                claim.unlink(missing_ok=True)
