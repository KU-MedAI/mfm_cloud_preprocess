"""DAG 입장·실행·종료를 기존 단일샘플 파이프라인에 연결함."""
from __future__ import annotations
import argparse
from contextlib import contextmanager
import copy
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import socket
import sys
import time
from .condor import options, positive
from .host_limits import cgroup_limits


class Deferred(RuntimeError):
    """공간 또는 실행 슬롯이 일시적으로 부족함."""


def load_bundle(directory):
    directory=Path(directory).resolve();state=directory.parent
    binding=json.loads((directory/'binding.json').read_text())
    config_path=state/'effective_config.json';selection=state/'selected_samples.tsv'
    for path,key in ((config_path,'config_sha256'),(selection,'selection_sha256')):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=binding[key]:
            raise ValueError('제출 이후 설정 또는 선택목록이 바뀌었습니다: '+str(path))
    c=json.loads(config_path.read_text())
    from .planner import read_tsv
    return c,read_tsv(selection)


@contextmanager
def locked_json(path):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        value=json.loads(path.read_text()) if path.exists() else {}
        yield value
        from .cli import atomic_json
        atomic_json(path,value)


def free_bytes(path):
    path=Path(path)
    while not path.exists():path=path.parent
    return shutil.disk_usage(path).free


def projected_shared_bytes(c,row):
    """공유 원본·최종·잔존 중간자료의 입장 예산. 누적 I/O가 아님."""
    opts=options(c)
    model=int(row.get('estimated_model_bytes') or 0)
    wgs=int(row.get('wgs_input_bytes') or 0);rna=int(row.get('rna_input_bytes') or 0)
    from .sequence_mode import runtime_environment
    env=runtime_environment(c,row)
    if env.get('MFM_WGS_PAYLOAD')=='sequence_only':wgs=0
    if env.get('MFM_SEQUENCE_DEFER_RNA')=='1':rna=0
    return max(1,model + 2*wgs + 8*rna + opts['shared_work_bytes'])


def admit(c,row):
    if c.get('condor',{}).get('storage_mode')=='mondrian':
        from .condor_space import admit as mondrian_admit
        return mondrian_admit(c,row)
    opts=options(c);path=Path(opts['admission_root'])/'space_claims.json'
    sample=claim_key(c,row);need=projected_shared_bytes(c,row)
    with locked_json(path) as claims:
        others=sum(int(v['bytes']) for k,v in claims.items() if k!=sample)
        free=min(free_bytes(c['data_root']),free_bytes(c['output_root']))
        floor=max(opts['shared_min_free_bytes'],int(c.get('min_output_free_bytes',0)))
        if free < floor+others+need:
            raise Deferred(f'공유공간 대기: 여유={free}, 보호={floor}, 다른 입장={others}, 신규 예상={need}')
        claims[sample]=dict(bytes=need,admitted_at=time.time(),sample=row['sample_id'],state_root=c['state_root'])
    return 0


def claim_key(c,row):
    return hashlib.sha256(str(Path(c['state_root']).resolve()).encode()).hexdigest()[:24]+':'+row['sample_id']


def release(c,row,result):
    if c.get('condor',{}).get('storage_mode')=='mondrian':
        from .condor_space import release as mondrian_release
        return mondrian_release(c,row,result)
    with locked_json(Path(options(c)['admission_root'])/'space_claims.json') as claims:
        claims.pop(claim_key(c,row),None)
    # POST가 실패 코드를 성공으로 덮지 않도록 그대로 전달함.
    return result if 0 <= result <= 255 else 1


def read_ad(path):
    """자원 숫자만 읽음. 임의 ClassAd 표현식을 eval하지 않음."""
    result={}
    for line in Path(path).read_text().splitlines():
        if '=' not in line:continue
        key,value=line.split('=',1);value=value.strip()
        try:result[key.strip()]=int(value)
        except ValueError:continue
    return result


def allocated_config(c,job_ad,machine_ad,affinity=None,memory_bytes=None,quota=None,local_root=None,row=None):
    opts=options(c)
    cpus=min(positive(job_ad.get('RequestCpus'),'RequestCpus'),
             positive(machine_ad.get('Cpus'),'Machine.Cpus'),opts['cpus'])
    if affinity is None:affinity=len(os.sched_getaffinity(0))
    if memory_bytes is None:
        memory_bytes=os.sysconf('SC_PHYS_PAGES')*os.sysconf('SC_PAGE_SIZE')
    _,cg_memory,cg_quota=cgroup_limits()
    cpus=min(cpus,affinity,quota or cg_quota or cpus)
    memory=min(positive(job_ad.get('RequestMemory'),'RequestMemory')*1024**2,
               positive(machine_ad.get('Memory'),'Machine.Memory')*1024**2,
               opts['memory_mib']*1024**2,memory_bytes,cg_memory or memory_bytes)
    # 운영체제/프로세스 여유. HTCondor 요청량과 내부 계산 예산을 구분함.
    if opts.get('controller_host')==socket.gethostname():
        cpus=max(1,cpus-2)
        memory=max(0,memory-8*1024**3)
    slot_cpus=cpus
    if row is not None:
        cpus=min(cpus,opts.get('pipeline_cpus_by_read_type',{}).get(row.get('read_type'),cpus))
    budget=int(memory*0.9)
    # 몬드리안은 memory_policy의90%여유를 적용할 원래 할당량을 전달한다.
    memory_limit=memory if opts.get('storage_mode')=='mondrian' else budget
    if cpus < 1 or budget < 4*1024**3:
        raise ValueError('실제 Condor CPU/RAM 배정이 전처리 최소 요구량보다 작습니다.')
    updated=copy.deepcopy(c)
    updated.update(local_jobs=1,elastic_max_jobs=1,sample_cpus=cpus,cpu_pool_limit=cpus,
                   effective_cpu_budget=cpus,memory_limit_bytes=memory_limit,cpu_allocation_mode='fixed_sample')
    updated['resource_resolution']=dict(executor='condor',elastic_enabled=False,
                                         effective_total_cpu_budget=cpus)
    root=Path(local_root or opts['scratch_root'])
    # 호스트 로컬 파일풀. 공유 state/PID 장부를 여러 VM이 공유하지 않음.
    job_id=str(job_ad.get('ClusterId','job'))+'_'+str(job_ad.get('ProcId',0))
    pool=root/'condor_pools'/job_id
    env=updated.setdefault('pipeline_env',{})
    env.update(MFM_CPU_POOL_DIR=str(pool),MFM_CPU_BUDGET=str(cpus),MFM_SAMPLE_CPU_BUDGET=str(cpus),
               MFM_RAM_LIMIT_BYTES=str(memory_limit),MFM_LOCAL_JOBS='1',MFM_CPU_ALLOCATION_MODE='fixed_sample',
               MFM_RESOURCE_RESERVATIONS='0',MFM_SCRATCH_ROOT=str(root/'scratch'),
               MFM_SCRATCH_MIN_FREE_BYTES=str(opts['scratch_min_free_bytes']))
    updated['_condor_allocation']=dict(host=socket.gethostname(),cluster=job_ad.get('ClusterId'),
        process=job_ad.get('ProcId'),allocated_cpus=cpus,slot_allocated_cpus=slot_cpus,requested_memory_bytes=memory,
        memory_budget_bytes=budget,pool_dir=str(pool),pid=os.getpid())
    updated['_worker_resource_policy']=dict(executor='condor',**updated['_condor_allocation'])
    return updated


def enforce_environment(c,env):
    """사용자 설정/상속환경이 작업 배정량과 로컬풀을 덮지 않도록 함."""
    if '_condor_allocation' not in c:return env
    env=dict(env)
    for key,value in c['pipeline_env'].items():
        if key in {'MFM_CPU_POOL_DIR','MFM_CPU_BUDGET','MFM_SAMPLE_CPU_BUDGET','MFM_RAM_LIMIT_BYTES',
                   'MFM_LOCAL_JOBS','MFM_CPU_ALLOCATION_MODE','MFM_RESOURCE_RESERVATIONS','MFM_SCRATCH_ROOT','MFM_SCRATCH_MIN_FREE_BYTES'}:
            env[key]=str(value)
    if c.get('_mondrian_local_base'):
        env.update(INPUT_ROOT=c['data_root'],OUTPUT_ROOT=c['output_root'],OUTPUT_ROOT_OVERRIDE='1',RUN_ID=c['run_id'],
            PIPELINE_MANIFEST=str(Path(c['state_root'])/'sample_manifests'/c['_mondrian_sample']/'preprocess_manifest.tsv'))
        for key in ('TMPDIR','TMP','TEMP','MFM_STAGE11_SCRATCH_ROOT','MFM_STAGE12_SCRATCH_ROOT',
                    'MFM_MODEL_ONLY_CLEANUP','CLEAN_INTERMEDIATES_ON_SUCCESS','CLEAN_SHARED_ASSETS_ON_SUCCESS'):
            env[key]=str(c['pipeline_env'][key])
    env['MFM_FIXED_SAMPLE_CPUS']=str(c['sample_cpus'])
    env['MFM_CPU_POOL_AUDIT']=str(Path(c['state_root'])/'stats/cpu_pool_usage'/
        ('condor_'+str(c['_condor_allocation']['cluster'])+'_'+str(c['_condor_allocation']['process'])+'.jsonl'))
    return env


@contextmanager
def vm_slot(root):
    root=Path(root)
    if not root.is_absolute() or root.resolve()!=root:
        raise ValueError('Condor 로컬 루트는 심볼릭 링크가 아닌 절대 경로여야 합니다.')
    from .local_scratch import _store
    _store(root/'scratch')  # 로컬 파일시스템/소유권/공유FS 제외 확인
    with (root/'vm_sample.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as exc:raise Deferred('이 VM에서 다른 샘플이 실행 중입니다.') from exc
        yield


def completed(c,row,api):
    """QC/정책 또는 NAS 영수증으로 완료가 증명될 때만 건너뜀."""
    from .archive_receipt import matches
    from .sequence_mode import completion_mode,payload_matches
    root=api.sample_root(c,row)
    receipt=matches(c,row,root)
    if receipt is None and not api.processing_complete(root,row['sample_id'],completion_mode(c,row)):
        return False
    if receipt is None and c.get('condor',{}).get('storage_mode')=='mondrian':
        from .condor_publish import validate_published
        publication=validate_published(root)
        if publication['run_id']!=c['run_id'] or publication['selection_fingerprint']!=c['selection_fingerprint']:
            raise ValueError('다른 실행/선택 범위의 게시 완료본입니다. 시험과 본처리 경로를 분리하세요.')
    if not payload_matches(c,row,root):
        raise ValueError('완료본의 출력 정책이 다릅니다. 별도 output/state를 사용하세요.')
    record=Path(c['state_root'])/'samples'/(row['sample_id']+'.json')
    old=json.loads(record.read_text()) if record.exists() else {}
    if old.get('status')!='success':
        api.atomic_json(record,dict(sample=row['sample_id'],status='success',
            model_bytes=api.model_bytes(root),reused_verified_completion=True,finished=time.time()))
    return True


def sample(c,row,api=None):
    if api is None:
        from . import cli as api
    opts=options(c)
    if completed(c,row,api):
        if c.get('condor',{}).get('storage_mode')=='mondrian':
            from .condor_storage import reconcile_local
            reconcile_local(c,row)
        return 0
    job_path=os.environ.get('_CONDOR_JOB_AD');machine_path=os.environ.get('_CONDOR_MACHINE_AD')
    if not job_path or not machine_path:
        raise ValueError('Condor job/machine ad가 없습니다. sample 실행은 Condor가 시작해야 합니다.')
    c=allocated_config(c,read_ad(job_path),read_ad(machine_path),row=row)
    sample_id=row['sample_id'];directory=Path(c['state_root'])/'condor'
    if min(free_bytes(c['data_root']),free_bytes(c['output_root'])) < max(opts['shared_min_free_bytes'],int(c.get('min_output_free_bytes',0))):
        raise Deferred('실행 직전 공유공간이 보호 임계값보다 작습니다.')
    with vm_slot(opts['scratch_root']):
        from .local_scratch import estimate
        from .sequence_mode import runtime_environment
        required=estimate(row,{**c.get('pipeline_env',{}),**runtime_environment(c,row)})['estimated_peak_bytes']
        if c.get('condor',{}).get('storage_mode')=='mondrian':
            required+=int(row.get('estimated_model_bytes') or 0)
        if free_bytes(opts['scratch_root']) < required+opts['scratch_min_free_bytes']:
            raise ValueError('실제 로컬 볼륨이 중간자료 예상량과 여유공간보다 작습니다. 더 큰 볼륨 또는 입력 정책 확인이 필요합니다.')
        host_file=directory/'owners'/(sample_id+'.json')
        with locked_json(host_file) as owner:
            if owner and owner['host']!=socket.gethostname():
                raise ValueError('다른 VM의 로컬 중간자료가 남은 샘플입니다. 자료 복구/공식 재개 단계 검토 후 별도 실행하세요.')
            owner.update(host=socket.gethostname(),started=time.time(),allocation=c['_condor_allocation'])
        api.atomic_json(directory/'allocations'/(sample_id+'.json'),c['_condor_allocation'])
        allowed=sorted(os.sched_getaffinity(0))[:c['sample_cpus']]
        os.sched_setaffinity(0,allowed)
        if c.get('condor',{}).get('storage_mode')=='mondrian':
            from .condor_storage import run as mondrian_run
            return mondrian_run(c,row,api)
        # 기존 공유 샘플잠금·완료/QC·NAS 영수증 검사는 worker에서 수행함.
        try:return api.worker(c,row,'condor')
        except BlockingIOError as exc:raise Deferred('공유 샘플 잠금이 사용 중입니다.') from exc


def main(argv=None):
    parser=argparse.ArgumentParser(description='HTCondor 단일샘플 실행 어댑터')
    parser.add_argument('--bundle',required=True)
    parser.add_argument('action',choices=['prepare','admit','sample','release','finish'])
    parser.add_argument('index',nargs='?',type=int)
    parser.add_argument('result',nargs='?',type=int)
    args=parser.parse_args(argv)
    try:
        c,rows=load_bundle(args.bundle)
        from . import cli
        if args.action=='prepare':
            if c.get('condor',{}).get('storage_mode')=='mondrian':
                from .condor_storage import prepare as mondrian_prepare
                mondrian_prepare(c,rows,cli)
            else:cli.prepare(c,rows)
            return 0
        if args.action=='finish':
            result=cli.finish(c,rows)
            print(json.dumps(result,ensure_ascii=False,indent=2))
            return 0 if result['success']==len(rows) else 1
        if args.index is None or not 0<=args.index<len(rows):raise ValueError('샘플 index 범위 오류')
        row=rows[args.index]
        if args.action=='admit':
            if completed(c,row,cli):return 0
            return admit(c,row)
        if args.action=='release':
            if args.result is None:raise ValueError('POST 종료 코드가 없습니다.')
            return release(c,row,args.result)
        return sample(c,row,cli)
    except Deferred as exc:print('[공간/슬롯 대기] '+str(exc),file=sys.stderr);return 75
    except (ValueError,OSError,KeyError,TypeError) as exc:
        print('[설정/자료 확인] '+str(exc),file=sys.stderr);return 78


if __name__=='__main__':sys.exit(main())
