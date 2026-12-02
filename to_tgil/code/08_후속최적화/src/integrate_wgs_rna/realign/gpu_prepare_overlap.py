"""개인 인덱스와 paired BAM 준비를 한 예약의 고정 하위 예산으로 중첩함."""
from pathlib import Path
from dataclasses import asdict,replace
from concurrent.futures import ThreadPoolExecutor
import argparse,fcntl,json,os,resource,signal,subprocess,sys,tempfile,time,threading

from ..memory_policy import GIB,process_rss,available_memory
from ..pool_leases import read_pool_records,cgroup_cpu_limit
from ..gpu_bwa_index import cache_root,ready_hint,ensure_index,fingerprint
from ..gpu_wgs import scratch_directory
from .config import PersonalRealignConfig,PreparedPairedInput
from .phases import _atomic,index_memory,reference_bases

PATH_FIELDS=['output_root','sample_list','alignment','hap1_fasta_dir','hap2_fasta_dir','reference_fasta','bwa_mem2_index_root','summary_tsv','metadata_json']


def cpu_prepare_enabled(config,phases):
    """자동 고정16CPU 소유권과 실제 affinity를 확인한 CPU 경로에만 적용함."""
    from .align_resources import _fixed_cpu_ids
    env=os.environ
    return (phases.total==16 and env.get('MFM_WGS_BACKEND','cpu')=='cpu'
            and env.get('WGS_AUTO_THREADS','1')=='1'
            and all(env.get(name)=='auto' for name in
                    ['MFM_WGS_ALIGN_REQUESTED','MFM_WGS_SORT_REQUESTED','MFM_WGS_HAP_REQUESTED','MFM_WGS_ROUTE_REQUESTED'])
            and env.get('MFM_BWA_INDEX_HAP_JOBS','auto')=='auto'
            and config.platform.lower()=='illumina' and config.illumina_aligner=='bwa-mem2'
            and config.read_routing_policy=='all_to_both'
            and threading.current_thread() is threading.main_thread()
            and _fixed_cpu_ids(env,16) is not None)

def child_environment(cpus,memory):
    env=dict(os.environ)
    for name in ['MFM_CPU_POOL_LEASE_FILE','MFM_GPU_LOCAL_LEASE_FILE','MFM_GPU_HAP_ID','MFM_MEMORY_STAGE_BASE_BYTES']:
        env.pop(name,None)
    env.update(MFM_CPU_BUDGET=str(cpus),MFM_SAMPLE_CPU_BUDGET=str(cpus),MFM_CPU_POOL_GRANTED=str(cpus),
               MFM_RAM_LIMIT_BYTES=str(memory*10//9),MFM_GPU_COMPARE_UNRESERVED='0',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    return env

def _disk_fits(components,others,reserve):
    paths=[Path(p) for s in components.values() for p in s['write_paths']]
    if len({p.parent.stat().st_dev for p in paths})!=1:return False
    device=paths[0].parent.stat().st_dev
    claims=list(components.values())
    for row in others:
        claims.extend(row.get('hap_resources',{}).values());claims.extend(row.get('prepare_components',{}).values())
    needed=0
    for row in claims:
        files=[Path(p) for p in row.get('write_paths',[])]
        if not files or not files[0].parent.exists() or files[0].parent.stat().st_dev!=device:continue
        needed+=max(0,int(row.get('disk_peak_bytes',0))-sum(p.stat().st_size for p in files if p.is_file()))
    st=os.statvfs(paths[0].parent)
    return needed+reserve<=st.f_bavail*st.f_frsize

def commit_components(phases,components,*,admit=False,phase='gpu_bam_index_prepare'):
    """진행 중 부분은 고정 grant를 유지하고 종료된 부분의 몫만 반환함."""
    cpus=1+sum(s['cpus'] for s in components.values())
    memory=4*GIB+sum(s['memory_bytes'] for s in components.values())
    if phases.path:
        root=phases.path.parent.parent
        with (root/'pool.lock').open('a+') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX);row=json.loads(phases.path.read_text())
            if row.get('realign_phase')!=phase:raise RuntimeError('중첩 준비 lease 단계 변경')
            if cpus>row['cpus'] or memory>row['memory_bytes']:raise ValueError('고정 준비 예약의 비인가 증설')
            if admit:
                others=[r for p,r in read_pool_records(root/'leases') if p!=phases.path]
                policy=json.loads((root/'policy.json').read_text()) if (root/'policy.json').exists() else {}
                floor=int(policy.get('adaptive_prepare_storage',{}).get('reserve_bytes',150_000_000_000))
                if phase=='cpu_bam_index_prepare':floor=max(floor,500_000_000_000)
                if not _disk_fits(components,others,floor):return False
            row.update(cpus=cpus,memory_bytes=memory,prepare_components=components)
            _atomic(phases.path,row)
    elif admit and not _disk_fits(components,[],500_000_000_000 if phase=='cpu_bam_index_prepare' else 150_000_000_000):return False
    event=dict(phase='cpu_prepare_components' if phase=='cpu_bam_index_prepare' else 'gpu_prepare_components',time=time.time(),reserved_cpus=cpus,reserved_memory_bytes=memory,
               active_components=list(components),reservation_applied=not phases.unreserved)
    phases.events.append(event)
    return True

def _group_members(group):
    found=[]
    for path in Path('/proc').iterdir():
        if not path.name.isdigit():continue
        try:
            row=(path/'stat').read_text().rsplit(')',1)[1].split()
            if int(row[2])==group and row[0]!='Z':found.append(int(path.name))
        except (OSError,ValueError,IndexError):continue
    return found

def stop_group(group):
    try:os.killpg(group,signal.SIGTERM)
    except ProcessLookupError:return
    deadline=time.monotonic()+5
    while _group_members(group):
        if time.monotonic()>deadline:
            try:os.killpg(group,signal.SIGKILL)
            except ProcessLookupError:pass
        time.sleep(.05)

def overlap_seconds(primary,parts):
    intervals=sorted((max(primary['_work_started_at'],p['_work_started_at']),min(primary['_work_finished_at'],p['_work_finished_at'])) for p in parts)
    total=0.;end=float('-inf')
    for left,right in intervals:
        if right<=left:continue
        total+=max(0,right-max(left,end));end=max(end,right)
    return total


def prepare(config,sample,alignment,contigs,hap_dirs,realigned_root,work_dir,log_dir,required,phases,metrics,*,cpu_index=False):
    """지원/자원이 부족하면 None을 반환해 기존 순차 경로를 사용함."""
    total=min(phases.total,cgroup_cpu_limit() or phases.total)
    if total<7:return None
    if cpu_index and (total!=16 or not cpu_prepare_enabled(config,phases)):return None
    phase='cpu_bam_index_prepare' if cpu_index else 'gpu_bam_index_prepare'
    phases.reserve('target_fasta_early',max_units=min(2,len(required)),memory_per_unit=2*GIB,base_cpus=int(cpu_index))
    from ..personal_realign import build_target_fasta
    targets={h:realigned_root/f'HAP{h}'/'target.fa' for h in required}
    def target(h):build_target_fasta(config,hap_dirs[h],targets[h],contigs,' '.join(contigs))
    with ThreadPoolExecutor(max_workers=min(2,len(required))) as pool:list(pool.map(target,required))
    scratch=work_dir if cpu_index else scratch_directory(work_dir)
    storage=(config.bwa_mem2_index_root or work_dir/'bwa_mem2_index') if cpu_index else cache_root(scratch)
    storage.mkdir(parents=True,exist_ok=True)
    if cpu_index:
        from ..prepare_alignment import bwa_mem2_index_ready_hint
        pending=[h for h in required if not bwa_mem2_index_ready_hint(targets[h],storage)]
    else:
        pending=[h for h in required if not ready_hint(targets[h],scratch)]
    if not pending:
        metrics.update(mode='indexes_already_cached',overlap_observed=False)
        phases.reserve('prepare_cache_hit',max_units=1);phases.finish()
        return None
    if storage.stat().st_dev!=scratch.stat().st_dev:
        phases.reserve('prepare_device_fallback',max_units=1);phases.finish();metrics.update(mode='device_fallback',overlap_observed=False)
        return None
    # CPU는 warm 한쪽도 같은 잠금으로 확인하고 두 결과를 함께 전달함.
    indexing=required if cpu_index else pending
    sizes={h:targets[h].stat().st_size for h in indexing}
    if cpu_index:
        per_index,address_space=index_memory(reference_bases({h:hap_dirs[h] for h in indexing},contigs))
        index_ram={h:per_index for h in indexing}
    else:
        index_ram={h:(sizes[h]*16+4*GIB)*11//10 for h in indexing}
    base_cpus=len(indexing)+1;base_memory=4*GIB+sum(index_ram.values())
    minimum_input=total-base_cpus if cpu_index else 4
    if total<base_cpus+4 or base_memory+minimum_input*2*GIB>phases.ceiling():
        phases.reserve('prepare_budget_fallback',max_units=1);phases.finish();metrics.update(mode='budget_fallback',overlap_observed=False)
        return None
    if phases.path:
        others=[r for path,r in read_pool_records(phases.path.parent) if path!=phases.path]
        ram=(available_memory(phases.path.parent.parent,others,ceiling_bytes=phases.ceiling())
             if cpu_index else phases.ceiling()-sum(int(r.get('memory_bytes',0)) for r in others))
        if base_memory+minimum_input*2*GIB>ram:
            phases.reserve('prepare_memory_fallback',max_units=1);phases.finish();metrics.update(mode='memory_fallback',overlap_observed=False)
            return None
    grant=phases.reserve(phase,max_units=total-base_cpus,min_units=minimum_input,
        memory_per_unit=2*GIB,base_memory=base_memory,base_cpus=base_cpus)
    input_memory=grant*2*GIB
    route_limit=max(1,grant-1 if cpu_index else (grant-1)//2)
    routes=route_limit if os.environ.get('MFM_WGS_ROUTE_REQUESTED')=='auto' else min(config.route_jobs,route_limit)
    input_config=replace(config,route_jobs=routes,
        sort_threads=min(config.sort_threads,max(1,grant-3)),fastq_threads=min(config.fastq_threads,max(0,grant-3)))
    source_stamp=fingerprint(alignment)
    components={'input':dict(cpus=grant,memory_bytes=input_memory,write_paths=[str(scratch/'overlap.input.reserved')],
        disk_peak_bytes=max(350_000_000_000,Path(alignment).stat().st_size*8+32*GIB))}
    components.update({f'index_{h}':dict(cpus=1,memory_bytes=index_ram[h],write_paths=[str(storage/f'overlap.index_{h}.reserved')],disk_peak_bytes=sizes[h]*16+GIB) for h in indexing})
    if not commit_components(phases,components,admit=True,phase=phase):
        commit_components(phases,{},phase=phase);phases.finish();metrics.update(mode='disk_fallback',overlap_observed=False)
        return None
    records={};active={};started=time.time();sampled=0;peak=0
    metrics.update(mode='bam_and_bwa_indexes',input_cpus=grant,input_ram_bytes=input_memory,
        initial_reserved_cpus=base_cpus+grant,initial_reserved_memory_bytes=base_memory+input_memory,
        index_cpus=len(indexing),runs=records,started_at=started,status='running',index_backend='bwa-mem2' if cpu_index else 'bwa')
    metrics_path=log_dir/f'{sample}.{"cpu_prepare_overlap" if cpu_index else "prepare_overlap"}.json';_atomic(metrics_path,metrics)
    handlers={}
    if cpu_index:
        def interrupted(signum,frame):raise InterruptedError('CPU 준비 중첩 중지: '+str(signum))
        for signum in [signal.SIGINT,signal.SIGTERM]:
            handlers[signum]=signal.signal(signum,interrupted)
    try:
        with tempfile.TemporaryDirectory(prefix='prepare_overlap_',dir=work_dir) as raw:
            directory=Path(raw)
            jobs={'input':dict(kind='input',config=asdict(input_config),sample=sample,alignment=str(alignment),contigs=contigs,work=str(work_dir))}
            if cpu_index:
                ids=sorted(os.sched_getaffinity(0))
                jobs['input']['cpu_ids']=ids[1:1+grant]
                jobs.update({f'index_{h}':dict(kind='cpu_index',config=asdict(config),sample=sample,hap=h,
                    hap_dir=str(hap_dirs[h]),realigned=str(realigned_root),work=str(work_dir),logs=str(log_dir),
                    contigs=contigs,address_space_bytes=address_space,cpu_ids=[ids[1+grant+i]]) for i,h in enumerate(indexing)})
                metrics['cpu_affinity_ids']={name:job['cpu_ids'] for name,job in jobs.items()}
            else:
                jobs.update({f'index_{h}':dict(kind='index',target=str(targets[h]),work=str(scratch)) for h in indexing})
            for name,job in jobs.items():
                p=directory/(name+'.job.json');result=directory/(name+'.result.json')
                p.write_text(json.dumps(job,default=str)+'\n')
                log=(log_dir/f'{sample}.prepare_overlap.{name}.log').open('w')
                spec=components[name]
                cmd=[sys.executable,'-B','-m','integrate_wgs_rna.realign.gpu_prepare_overlap','--job',str(p),'--result',str(result),'--memory',str(spec['memory_bytes'])]
                blocked=signal.pthread_sigmask(signal.SIG_BLOCK,{signal.SIGINT,signal.SIGTERM}) if cpu_index else None
                try:
                    child=subprocess.Popen(cmd,env=child_environment(spec['cpus'],spec['memory_bytes']),stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
                    active[child.pid]=(name,child,result,log,time.time())
                finally:
                    if blocked is not None:signal.pthread_sigmask(signal.SIG_SETMASK,blocked)
            failure=None;values={}
            while active:
                now=time.time()
                if now-sampled>=1:
                    peak=max(peak,sum(process_rss({name:pid for pid,(name,*_) in active.items()}).values()));sampled=now
                for pid,(name,child,result,log,began) in list(active.items()):
                    done,status,usage=os.wait4(pid,os.WNOHANG)
                    if not done:continue
                    child.returncode=os.waitstatus_to_exitcode(status);log.close()
                    stop_group(pid)
                    del active[pid];components.pop(name)
                    records[name]=dict(pid=pid,started_at=began,finished_at=time.time(),exit_code=child.returncode,
                        cpu_seconds=usage.ru_utime+usage.ru_stime,max_single_process_rss_bytes=usage.ru_maxrss*1024)
                    if child.returncode or not result.exists():
                        with Path(log.name).open('rb') as detail:
                            detail.seek(max(0,Path(log.name).stat().st_size-4096));tail=detail.read().decode(errors='replace')
                        if failure is None:failure=RuntimeError('동시 준비 worker 실패: '+name+'; 로그 '+str(log.name)+'; '+tail)
                    else:values[name]=json.loads(result.read_text())
                    if failure is not None and cpu_index:raise failure
                    commit_components(phases,components,phase=phase);_atomic(metrics_path,metrics)
                if active:time.sleep(.1)
            if failure is not None:raise failure
            if fingerprint(alignment)!=source_stamp:raise ValueError('중첩 준비 중 원본 변경')
            item=values['input'];from .prepared_cache import complete_metrics
            if not item['name_collated'] or not complete_metrics(item['input_counts'],item['stats']):raise ValueError('준비 BAM 성공 계약 불일치')
            overlap=overlap_seconds(values['input'],[r for n,r in values.items() if n!='input'])
            metrics.update(status='pass',finished_at=time.time(),elapsed_seconds=time.time()-started,
                overlap_seconds=overlap,overlap_observed=overlap>0,peak_children_tree_rss_sampled_bytes=peak,index_results={n:v for n,v in values.items() if n!='input'})
            return PreparedPairedInput(Path(item['path']),item['route_label'],item['stats'],item['input_counts'],item['name_collated'])
    except BaseException as error:
        metrics.update(status='failed',error=repr(error));raise
    finally:
        # 이 호출이 만든 그룹만 종료/회수하며 다른 샘플이나 기존 비교 계산은 유지함.
        for pid,(name,child,result,log,began) in active.items():
            stop_group(pid);child.wait();log.close()
        try:
            commit_components(phases,{},phase=phase)
            phases.finish();_atomic(metrics_path,metrics)
        finally:
            for signum,previous in handlers.items():signal.signal(signum,previous)

def worker(job_path,result_path,memory):
    if memory<1:raise ValueError('준비 worker의 RAM 상한은 양수여야 함')
    def interrupted(signum,frame):raise KeyboardInterrupt('준비 worker 중지')
    for signum in [signal.SIGTERM,signal.SIGINT]:signal.signal(signum,interrupted)
    job=json.loads(Path(job_path).read_text())
    if 'cpu_ids' in job:
        ids=set(job['cpu_ids'])
        if not ids or not ids<=os.sched_getaffinity(0):raise ValueError('준비 자식 CPU가 부모 허용 집합을 벗어남')
        os.sched_setaffinity(0,ids)
        signal.pthread_sigmask(signal.SIG_UNBLOCK,{signal.SIGINT,signal.SIGTERM})
    address_space=int(job['address_space_bytes']) if job['kind']=='cpu_index' else memory
    if address_space<1:raise ValueError('준비 worker 주소공간 한도는 양수여야 함')
    _,hard=resource.getrlimit(resource.RLIMIT_AS)
    resource.setrlimit(resource.RLIMIT_AS,(min(address_space,hard) if hard!=resource.RLIM_INFINITY else address_space,hard))
    if job['kind'] in {'input','cpu_index'}:
        fields=job['config']
        for field in PATH_FIELDS:
            if fields.get(field) is not None:fields[field]=Path(fields[field])
        config=PersonalRealignConfig(**fields)
    if job['kind']=='input':
        from ..personal_realign import prepare_illumina_paired_input
        began=time.time()
        prepared=prepare_illumina_paired_input(config,job['sample'],1,Path(job['alignment']),job['contigs'],Path(job['work']),None,'all_to_both')
        result=asdict(prepared)
    elif job['kind']=='cpu_index':
        from ..personal_realign import build_personal_bwa_index
        began=time.time()
        _,index,execution=build_personal_bwa_index(config,job['sample'],job['hap'],Path(job['hap_dir']),
            Path(job['realigned']),Path(job['work']),Path(job['logs']),job['contigs'],address_space)
        result=dict(index=index,execution=execution)
    elif job['kind']=='index':
        began=time.time();result={};reference=ensure_index(Path(job['target']),Path(job['work']),metrics=result);result['reference']=str(reference)
    else:raise ValueError('지원하지 않는 준비 worker 종류')
    result['_work_started_at']=began;result['_work_finished_at']=time.time()
    Path(result_path).write_text(json.dumps(result,default=str)+'\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--job',type=Path,required=True);parser.add_argument('--result',type=Path,required=True);parser.add_argument('--memory',type=int,required=True)
    args=parser.parse_args();worker(args.job,args.result,args.memory)
