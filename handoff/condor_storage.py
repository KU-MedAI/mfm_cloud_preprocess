"""몬드리안 WGS-only의 노드 로컬 계산·공유 입력·중앙 게시 상태를 분리함."""
from __future__ import annotations
from contextlib import contextmanager
import copy
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import socket
import time

SCHEMA='mfm_mondrian_local_v1'


def enabled(c):
    return c.get('condor',{}).get('storage_mode','shared')=='mondrian'


def configured(c):
    if not enabled(c):return
    opts=c['condor']
    if opts.get('paths_configured') is not True:
        raise ValueError('몬드리안 실제 경로가 미정입니다. VM 준비 후 tools/configure_mondrian.py로 설정을 생성하세요.')
    names=[c.get(key) for key in ('data_root','output_root','state_root','bundled_assets_root')]
    names += [opts.get(key) for key in ('shared_root','scratch_root','python','admission_root')]
    if any(not isinstance(v,str) or not Path(v).is_absolute() or '${' in v for v in names):
        raise ValueError('몬드리안 공유/로컬/Python 경로는 실제 절대 경로여야 합니다.')
    shared=Path(opts['shared_root']).resolve();local=Path(opts['scratch_root']).resolve()
    if shared==Path('/') or local==Path('/') or shared==local or shared in local.parents or local in shared.parents:
        raise ValueError('공유 루트와 로컬 루트는 서로 독립된 전용 경로여야 합니다.')
    for key in ('data_root','output_root','state_root','bundled_assets_root'):
        if shared not in Path(c[key]).resolve().parents:raise ValueError(key+'가 공유 루트 밖입니다.')
    if shared not in Path(opts['admission_root']).resolve().parents:
        raise ValueError('입장 장부는 공유 루트 아래여야 합니다.')
    common=opts.get('common_prepare_reserve_bytes',100000000000)
    if type(common) is not int or common<1:raise ValueError('공통 준비 디스크 여유는 양의 정수여야 합니다.')
    high=opts.get('completed_high_bytes',1_000_000_000_000)
    low=opts.get('completed_low_bytes',500_000_000_000)
    if type(high) is not int or type(low) is not int or not 0<=low<high:
        raise ValueError('완료본 재개/보류 임계값은 0<=low<high여야 합니다.')


def validate_rows(rows):
    if any(r.get('data_group')!='wgs' or bool(r.get('rna_path')) for r in rows):
        raise ValueError('몬드리안 첫 프로파일은 Short/Long WGS-only 전용입니다. RNA pair는 기존 실행 모드를 사용하세요.')


def prepare(c,rows,api):
    """개인 원본을 받지 않고 역할별 참조와 실제 shared 입력만 한 번 준비함."""
    configured(c);validate_rows(rows)
    from .condor_runtime import free_bytes,Deferred
    shared=Path(c['condor']['shared_root'])
    if not shared.is_dir():raise ValueError('실제 공유 마운트 루트가 없습니다. 마운트 준비부터 확인하세요.')
    floor=c['condor'].get('shared_min_free_bytes',500000000000)
    common=c['condor'].get('common_prepare_reserve_bytes',100000000000)
    if free_bytes(shared)<floor+common:raise Deferred('공통 입력 준비에 필요한 공유 공간/보호 여유가 부족합니다.')
    api.prepare(c,rows)
    from . import bundled_assets
    from .downloads import fetch_or_index,safe_path
    from .resume import sample_downloads
    from .cli import atomic_json
    paths={};sources={};signatures={}
    for row in rows:
        for resource in sample_downloads(c,row,api.sample_resources(api.ROOT,row)):
            if not resource.get('shared'):continue
            relative=resource['path']
            identity=(resource['url'],str(resource.get('size_bytes','')),resource.get('checksum',''))
            if relative in sources:
                if sources[relative]!=identity:raise ValueError('공통 입력의 경로/원본 충돌: '+relative)
                continue
            value=bundled_assets.get(c,api.ROOT,relative)
            if value is None:
                value=fetch_or_index(resource,c['data_root'],c['state_root'],c['sample_cpus'])
                if value is None:value=safe_path(c['data_root'],relative)
            paths[relative]=str(value);sources[relative]=identity
            stat=Path(value).stat()
            signatures[relative]=[stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns,stat.st_ino]
    atomic_json(Path(c['state_root'])/'condor/common_resources.json',paths)
    atomic_json(Path(c['state_root'])/'condor/common_resources_meta.json',signatures)
    return paths


def local_paths(c,row):
    identity=hashlib.sha256((str(Path(c['state_root']).resolve())+'\n'+c['selection_fingerprint']).encode()).hexdigest()[:24]
    sample=row['sample_id']
    if Path(sample).name!=sample or sample in ('','.','..'):raise ValueError('잘못된 샘플명')
    return Path(c['condor']['scratch_root'])/'mondrian_jobs'/identity/sample


def _owner(c,row):
    return dict(schema=SCHEMA,uid=os.getuid(),host=socket.gethostname(),sample=row['sample_id'],
                run_id=c['run_id'],selection_fingerprint=c['selection_fingerprint'],state_root=c['state_root'])


def check_owner(c,row,base):
    base=Path(base)
    if base!=local_paths(c,row) or base.resolve()!=base or base.is_symlink():
        raise ValueError('로컬 작업 경로/링크 불일치')
    marker=base/'.mondrian_owner.json'
    if marker.is_symlink() or json.loads(marker.read_text())!=_owner(c,row):
        raise ValueError('로컬 작업 소유권 불일치')
    return base


def private_config(c,row):
    """계산용 data/output/state는 모두 노드 로컬. 중앙 success는 별도 게시 뒤 기록함."""
    from .cli import atomic_json
    base=local_paths(c,row)
    if base.resolve()!=base:raise ValueError('로컬 작업 경로에 symlink가 있습니다.')
    existed=base.exists();base.mkdir(parents=True,exist_ok=True)
    marker=base/'.mondrian_owner.json'
    if not marker.exists():
        if existed and any(base.iterdir()):raise ValueError('소유권 없는 기존 로컬 작업을 덮어쓰지 않습니다.')
        atomic_json(marker,_owner(c,row))
    check_owner(c,row,base)
    result=copy.deepcopy(c)
    for name,part in (('data_root','input'),('output_root','output'),('state_root','state')):
        result[name]=str(base/part);(base/part).mkdir(exist_ok=True)
    for part in ('tmp','tmp/stage11','tmp/stage12','state/samples'):(base/part).mkdir(parents=True,exist_ok=True)
    atomic_json(base/'input/.mfm_handoff_store.json',{'schema':'mfm_handoff_store_v1','package':str(c.get('package_root',''))})
    refs=Path(c['state_root'])/'references.json'
    if not refs.is_file():raise ValueError('공통 준비 결과가 없습니다.')
    atomic_json(base/'state/references.json',json.loads(refs.read_text()))
    shared=Path(c['state_root'])/'condor/common_resources.json'
    if not shared.is_file():raise ValueError('공통 입력 라우팅 목록이 없습니다.')
    result['_mondrian_shared_paths']=json.loads(shared.read_text())
    signatures=shared.with_name('common_resources_meta.json')
    if not signatures.is_file():raise ValueError('공통 입력의 검증 서명이 없습니다. 중앙 공통 준비를 다시 실행하세요.')
    result['_mondrian_shared_signatures']=json.loads(signatures.read_text())
    result['_mondrian_shared_data_root']=c['data_root']
    result['_mondrian_central_state']=c['state_root']
    result['_mondrian_local_base']=str(base)
    result['_mondrian_sample']=row['sample_id']
    env=result.setdefault('pipeline_env',{})
    env.update(MFM_SCRATCH_ROOT='',TMPDIR=str(base/'tmp'),TMP=str(base/'tmp'),TEMP=str(base/'tmp'),
               MFM_STAGE11_SCRATCH_ROOT=str(base/'tmp/stage11'),MFM_STAGE12_SCRATCH_ROOT=str(base/'tmp/stage12'),
               MFM_MODEL_ONLY_CLEANUP='1',CLEAN_INTERMEDIATES_ON_SUCCESS='1',CLEAN_SHARED_ASSETS_ON_SUCCESS='0')
    result.update(remove_owned_raw_inputs=True,cleanup_shared_fasta=False)
    # 큰 단계 로그는 공유의 소형 운영로그로 실시간 노출함. 모델 패키지 symlink는 만들지 않음.
    log=Path(c['state_root'])/'condor/logs'/(row['sample_id']+'.pipeline.log')
    log.parent.mkdir(parents=True,exist_ok=True);link=base/'state/samples'/(row['sample_id']+'.run.log')
    if link.is_symlink():
        if link.readlink()!=log:raise ValueError('기존 단계 로그 링크가 다른 실행을 가리킵니다.')
    elif link.exists():raise ValueError('기존 로컬 단계 로그가 있어 자동 변경하지 않습니다.')
    else:link.symlink_to(log)
    return result


def common_path(c,relative):
    """표준 manifest의 상대경로에서 검증된 공통 파일만 명시적으로 라우팅함."""
    from .downloads import safe_path
    value=c.get('_mondrian_shared_paths',{}).get(relative)
    if value is None:return safe_path(c['data_root'],relative)
    path=Path(value)
    allowed=[Path(c['_mondrian_shared_data_root']).resolve(),Path(c['bundled_assets_root']).resolve()]
    if path.is_symlink() or not path.is_file() or not any(root in path.resolve().parents for root in allowed):
        raise ValueError('공통 입력 경로/파일 불일치: '+relative)
    stat=path.stat()
    signature=[stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns,stat.st_ino]
    if c['_mondrian_shared_signatures'].get(relative)!=signature:
        raise ValueError('검증 후 공통 입력이 변경되었습니다: '+relative)
    return path


def resource_prepared(c,resource):
    if not c.get('_mondrian_local_base') or not resource.get('shared'):return False
    value=common_path(c,resource['path'])
    if resource['path'] not in c['_mondrian_shared_paths']:
        raise ValueError('준비하지 않은 공통 입력을 로컬로 우회 다운로드하지 않습니다: '+resource['path'])
    resource['bundled_path']=str(value);resource['bundled_size_bytes']=value.stat().st_size
    return True


def save_node_records(c,local,row):
    """원본/중간을 복사하지 않고 작업 상태·계측만 중앙에 보존함."""
    source=Path(local['state_root']);destination=Path(c['state_root'])/'condor/node_records'/row['sample_id']
    destination.mkdir(parents=True,exist_ok=True)
    for path in source.rglob('*'):
        if path.is_symlink() or not path.is_file():continue
        target=destination/path.relative_to(source);target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(path,target)


def cleanup_private(c,local,row,*,published=False):
    """검증한 전용 작업소의 입력/중간 또는 게시 후 로컬 payload만 정리함."""
    base=check_owner(c,row,local['_mondrian_local_base'])
    targets=[base/'input',base/'tmp',base/'output/_work']
    if published:targets.append(base/'output')
    files=set()
    for path in targets:
        if path.is_symlink() or base not in path.resolve().parents:
            raise ValueError('로컬 정리 경계/링크 불일치')
        if path.exists():
            for candidate in path.rglob('*'):
                if candidate.is_symlink():raise ValueError('로컬 삭제대상 안의 symlink를 자동 정리하지 않습니다.')
                if candidate.is_file():files.add(str(candidate.resolve()))
    from .completion_cleanup import _opened
    if _opened(files):raise ValueError('로컬 삭제 대상이 다른 프로세스에서 열려 있습니다.')
    for path in targets:
        if path.exists():shutil.rmtree(path)


def run(c,row,api):
    """중앙 샘플 잠금은 계산부터 공유 게시/로컬 회수까지 유지함."""
    from .cli import atomic_json
    from .condor_publish import publish,validate_source
    from .condor_runtime import Deferred,free_bytes
    validate_rows([row]);configured(c)
    state=Path(c['state_root']);record=state/'samples'/(row['sample_id']+'.json')
    record.parent.mkdir(parents=True,exist_ok=True)
    with record.with_suffix('.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as exc:raise Deferred('중앙 샘플 잠금 사용 중') from exc
        local=private_config(c,row);began=time.time()
        info=dict(sample=row['sample_id'],status='running',phase='local_compute',started=began,
                  host=socket.gethostname(),sample_cpus=local['sample_cpus'])
        atomic_json(record,info)
        try:
            result=api.worker(local,row,'condor')
            save_node_records(c,local,row)
            if result:
                info.update(status='failed',phase='local_compute',exit_code=result)
                atomic_json(record,info);return result
            root=api.sample_root(local,row)
            validate_source(root,row['sample_id'])
            from .sequence_mode import payload_matches
            if not payload_matches(local,row,root):raise ValueError('로컬 완료본의 출력 모드/feature set이 요청과 다릅니다.')
            cleanup_private(c,local,row)
            info.update(phase='publishing');atomic_json(record,info)
            receipt=publish(c,row,root,api.sample_root(c,row))
            info.update(status='success',phase='shared_ready',artifact_location='shared',
                        artifact_root=receipt['published_root'],model_bytes=api.model_bytes(api.sample_root(c,row)),
                        finished=time.time(),elapsed_seconds=time.time()-began)
            # 게시완료를 증명한 뒤에만 로컬 완료본을 회수함. 실패하면 다음 재개에서 게시본 확인 가능.
            cleanup_private(c,local,row,published=True)
            atomic_json(record,info)
            return 0
        except Exception as exc:
            info.update(status='failed',error=str(exc),finished=time.time())
            atomic_json(record,info)
            raise


def reconcile_local(c,row):
    """게시 성공 후 로컬 회수만 실패한 같은 VM의 전용 경로를 다시 정리함."""
    base=local_paths(c,row)
    if not base.exists():return
    from .condor_runtime import vm_slot
    from .cli import sample_root
    from .archive_receipt import matches
    from .condor_publish import validate_published
    sample_lock=Path(c['state_root'])/'samples'/(row['sample_id']+'.lock')
    sample_lock.parent.mkdir(parents=True,exist_ok=True)
    with vm_slot(c['condor']['scratch_root']),sample_lock.open('a') as lock:
        from .condor_runtime import Deferred
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as exc:raise Deferred('로컬 회수 재개 중 중앙 샘플 잠금 사용 중') from exc
        check_owner(c,row,base)
        root=sample_root(c,row)
        if matches(c,row,root) is None:validate_published(root,files=True)
        cleanup_private(c,{'_mondrian_local_base':str(base)},row,published=True)
