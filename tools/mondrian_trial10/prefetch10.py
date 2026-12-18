#!/usr/bin/env python3
"""기존 trial10의 VM을 고정하고 개인 입력만 같은 로컬 작업소에 먼저 수신한다."""
from pathlib import Path
import argparse
import copy
import fcntl
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import time

CODE = Path('/data/mfm/code/mfm_cloud_preprocess')
OPS = Path('/data/mfm/control/trial10_261218/prefetch10')
SCRATCH = Path('/home/ubuntu/mfm_local')
BUNDLES = {
 'workers': Path('/data/mfm/runs/trial10_workers/state/cloud_azure_main_subset_03f51118199a/condor'),
 'control': Path('/data/mfm/runs/trial10_control/state/cloud_azure_main_NA12336/condor')}
HOSTS = dict(NA12336='instance-207', HG01150='instance-214', HG03452='instance-223',
 HG03007='instance-224', NA10865='instance-225', NA20908='instance-226', NA19068='instance-227',
 HG02380='instance-228', NA18606='instance-229', NA19729='instance-230')
TAG = 'trial10_261219'


def atomic(path, value, mode=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.is_symlink():raise ValueError('링크 대상에 기록하지 않습니다: '+str(path))
    with tempfile.NamedTemporaryFile('w', dir=path.parent, delete=False) as f:
        f.write(value)
        f.flush();os.fsync(f.fileno())
        name=f.name
    if mode is not None:os.chmod(name, mode)
    os.replace(name,path)


def save(path, value):
    atomic(path,json.dumps(value,ensure_ascii=False,indent=2)+'\n')


def command(args):
    return subprocess.run(args,check=True,text=True,capture_output=True).stdout


def queue():
    return json.loads(command(['condor_q','-json']))


def idle_pipeline(jobs):
    for job in jobs:
        node=str(job.get('DAGNodeName',''))
        if job.get('DAGManJobId') in {11,12} and re.fullmatch(r'S\d{5}',node):
            raise ValueError('개인 샘플 작업이 이미 제출됐습니다. 현재 배정을 먼저 확인하세요.')
    for parent in (11,12):
        matches=[j for j in jobs if j.get('ClusterId')==parent and j.get('ProcId')==0]
        if len(matches)!=1 or matches[0].get('JobStatus')!=2:
            raise ValueError(f'기존 DAG {parent}의 실행 상태를 먼저 확인하세요.')
        prep=[j for j in jobs if j.get('DAGManJobId')==parent and j.get('DAGNodeName')=='PREPARE']
        if len(prep)!=1 or prep[0].get('JobStatus')!=2:
            raise ValueError(f'DAG {parent}의 공통 준비가 실행 중인 조건에서만 적용합니다.')
    if any(j.get('MFMPrefetchTrial')==TAG for j in jobs):
        raise ValueError('이미 선행수신 작업이 있습니다. 재제출하지 않습니다.')


def tasks():
    from handoff.condor_runtime import load_bundle
    result=[]
    for role,directory in BUNDLES.items():
        c,rows=load_bundle(directory)
        if c['condor'].get('storage_mode')!='mondrian' or Path(c['condor']['scratch_root'])!=SCRATCH:
            raise ValueError('예상한 몬드리안 로컬 저장소 설정이 아닙니다.')
        for index,row in enumerate(rows):
            sample=row['sample_id']
            if sample not in HOSTS or row.get('data_group')!='wgs' or row.get('rna_path'):
                raise ValueError('이번 시험의 WGS-only 10명만 지원합니다.')
            if (role=='control') != (sample=='NA12336'):
                raise ValueError('207 고정 샘플의 원래 배치가 다릅니다.')
            cpus=28 if role=='control' else 32
            if c['condor']['cpus']!=cpus:raise ValueError('기존 노드 전체 CPU 요청량이 다릅니다.')
            result.append(dict(sample=sample,host=HOSTS[sample],role=role,index=index,
                               slot_cpus=cpus,bundle=str(directory)))
    if len(result)!=10 or {t['sample'] for t in result}!=set(HOSTS):
        raise ValueError('기존 bundle의 10명 목록이 예상 명단과 다릅니다.')
    return result


def pinned(text, task):
    if not re.search(r'^arguments\s*=.*\bsample '+str(task['index'])+r'\s*$', text,re.M):
        raise ValueError('기존 submit과 샘플 index가 다릅니다.')
    old=f'requirements = (TARGET.TotalSlotCpus == {task["slot_cpus"]})'
    new=old+f' && (TARGET.Machine == "{task["host"]}")'
    lines=text.splitlines()
    req=[line for line in lines if line.startswith('requirements')]
    if req==[new]:return text
    if req!=[old]:raise ValueError('기존 requirements가 예상과 달라 자동 수정하지 않습니다.')
    return '\n'.join(new if line==old else line for line in lines)+'\n'


def prepare():
    if socket.gethostname()!='instance-207':raise ValueError('207번에서 실행하세요.')
    OPS.mkdir(parents=True,exist_ok=True)
    with (OPS/'deploy.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        receipt=OPS/'submission.json'
        if receipt.exists():
            old=json.loads(receipt.read_text())
            print(json.dumps(old,ensure_ascii=False,indent=2))
            if old.get('status')=='submitted':
                print('기존 선행수신 제출을 유지합니다. 새로 제출하지 않았습니다.')
                return
            raise ValueError('이전 제출 결과가 불명확합니다. submission.json과 실제 큐를 먼저 확인하세요.')
        planned=tasks()
        for task in planned:print(task['sample'],'->',task['host'],flush=True)
        idle_pipeline(queue())
        ads=json.loads(command(['condor_status','-json']))
        for task in planned:
            available=[a for a in ads if a.get('Machine')==task['host'] and
                       a.get('TotalSlotCpus',a.get('Cpus'))==task['slot_cpus']]
            if not available:raise ValueError('예상 VM/전체 CPU 슬롯 없음: '+task['host'])
        backup=Path(tempfile.mkdtemp(prefix='pin_'+time.strftime('%Y%m%d_%H%M%S')+'_',dir=OPS))
        changes=[]
        for task in planned:
            path=Path(task['bundle'])/('S%05d.sub'%task['index'])
            if path.is_symlink():raise ValueError('submit 링크를 수정하지 않습니다.')
            text=path.read_text();updated=pinned(text,task)
            target=backup/(task['sample']+'.sub')
            shutil.copy2(path,target)
            changes.append((path,updated,path.stat().st_mode & 0o777))
        save(backup/'배정.json',planned)
        idle_pipeline(queue())
        for path,text,mode in changes:atomic(path,text,mode)
        idle_pipeline(queue())
        # 원래 bundle SHA 바인딩도 변경되지 않았는지 다시 확인한다.
        if tasks()!=planned:raise ValueError('고정 배정 중 선택 목록이 바뀌었습니다.')
        save(OPS/'assignment.json',planned)
        (OPS/'logs').mkdir(exist_ok=True)
        table=''.join(f'{t["sample"]} {t["host"]}\n' for t in planned)
        atomic(OPS/'tasks.tsv',table)
        lines=['universe = vanilla','executable = /bin/bash',
          f'arguments = {OPS}/tools/worker.sh $(sample)',
          'getenv = false','should_transfer_files = NO',
          'request_cpus = 2','request_memory = 4096MB','request_disk = 819200MB',
          'requirements = (TARGET.Machine == "$(host)")',
          'keep_claim_idle = 0',
          '+MFMPrefetchTrial = "'+TAG+'"','+MFMPrefetchSample = "$(sample)"',
          'on_exit_hold = (ExitBySignal == True) || (ExitCode != 0)',
          f'output = {OPS}/logs/$(sample).$(Cluster).$(Process).out',
          f'error = {OPS}/logs/$(sample).$(Cluster).$(Process).err',
          f'log = {OPS}/logs/events.log','notification = Never',
          f'queue sample,host from {OPS}/tasks.tsv','']
        submit=OPS/'prefetch.sub';atomic(submit,'\n'.join(lines))
        command(['condor_submit','-dry-run',str(OPS/'prefetch.classads'),str(submit)])
        idle_pipeline(queue())
        save(receipt,dict(status='submitting',started=time.time(),backup=str(backup),tasks=planned))
        try:
            output=command(['condor_submit',str(submit)])
        except Exception as error:
            save(receipt,dict(status='submission_unknown',error=str(error),
                details=getattr(error,'stderr',None),backup=str(backup)))
            raise
        match=re.search(r'(\d+) job\(s\) submitted to cluster (\d+)',output)
        status='submitted' if match and int(match[1])==10 else 'submission_unknown'
        save(receipt,dict(status=status,output=output,cluster=int(match[2]) if match else None,
                         backup=str(backup),tasks=planned,finished=time.time()))
        print(output)
        if status!='submitted':raise ValueError('제출 결과를 확인해야 합니다. 자동 재제출하지 않습니다.')
        print('10명 고정 배정 및 선행수신 제출 완료. 기존 본처리 DAG는 유지합니다.')
        print('백업:',backup)


def download(c,row,task,api):
    from handoff.condor_storage import local_paths,_owner,check_owner
    from handoff.resume import sample_downloads
    from handoff.sequence_mode import runtime_environment
    from handoff.local_scratch import _filesystem,estimate
    from handoff.download_budget import memory_plan
    sample=row['sample_id']
    if task['sample']!=sample or socket.gethostname()!=task['host'] or HOSTS.get(sample)!=task['host']:
        raise ValueError('실제 VM과 고정 샘플 배정이 다릅니다.')
    scratch=Path(c['condor']['scratch_root'])
    if scratch!=SCRATCH or scratch.resolve()!=scratch:
        raise ValueError('정식 worker의 로컬 경로가 다릅니다.')
    scratch.mkdir(parents=True,exist_ok=True)
    if _filesystem(scratch) not in {'ext4','xfs'}:raise ValueError('로컬 ext4/xfs 디스크가 필요합니다.')
    control=Path(c['state_root'])/'condor/prefetch'
    control.mkdir(parents=True,exist_ok=True)
    with (control/(sample+'.lock')).open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        stats=Path(c['state_root'])/'samples';stats.mkdir(parents=True,exist_ok=True)
        with (stats/(sample+'.lock')).open('a+') as initial:
            fcntl.flock(initial,fcntl.LOCK_EX|fcntl.LOCK_NB)
            record=stats/(sample+'.json')
            if record.exists() and json.loads(record.read_text()).get('status') in {'running','success'}:
                print(sample,'본처리가 시작됐으므로 선행수신은 건너뜁니다.',flush=True)
                return dict(status='skipped_pipeline_started',sample=sample)
            env={**c.get('pipeline_env',{}),**runtime_environment(c,row)}
            need=estimate(row,env)['estimated_peak_bytes']+int(row.get('estimated_model_bytes') or 0)
            if shutil.disk_usage(scratch).free < need+c['condor']['scratch_min_free_bytes']:
                raise ValueError('전체 전처리 예상량과 보호 여유를 위한 로컬 공간이 부족합니다.')
            base=local_paths(c,row)
            if base.resolve()!=base:raise ValueError('로컬 작업 경로에 링크가 있습니다.')
            base.mkdir(parents=True,exist_ok=True)
            marker=base/'.mondrian_owner.json'
            if not marker.exists():
                if any(base.iterdir()):raise ValueError('소유권 없는 로컬 자료를 변경하지 않습니다.')
                api.atomic_json(marker,_owner(c,row))
            check_owner(c,row,base)
            data=base/'input'
            if data.is_symlink():raise ValueError('로컬 입력 경로가 링크입니다.')
            data.mkdir(exist_ok=True)
        resources=[r for r in sample_downloads(c,row,api.sample_resources(api.ROOT,row)) if not r.get('shared')]
        if not resources:raise ValueError('개인 입력 목록이 비었습니다.')
        if any(r['kind'] not in {'wgs_alignment','wgs_read','wgs_index','sample_vcf','sample_tbi'} for r in resources):
            raise ValueError('WGS-only 개인 입력 외 파일이 포함됐습니다.')
        os.environ.update(MFM_RESOURCE_RESERVATIONS='0',MFM_HTTP_RANGE_WORKERS='4',MFM_IO_BACKEND='cpu')
        cpus=sorted(os.sched_getaffinity(0));os.sched_setaffinity(0,cpus[:2])
        budget=memory_plan(dict(c,http_range_workers=4))
        began=time.time()
        info=dict(status='running',sample=sample,host=task['host'],input=str(data),started=began,
                  memory_plan=budget,resource_reservations=False,files=[])
        report=control/(sample+'.json');api.atomic_json(report,info)
        print(json.dumps(info,ensure_ascii=False,indent=2),flush=True)
        try:
            for r in sorted(resources,key=lambda r:r['kind'] in {'wgs_index','sample_tbi'}):
                if r.get('action')=='generate_index':
                    info['files'].append(dict(path=r['path'],status='generate_on_preprocess'))
                else:
                    try:
                        path=api.fetch(r,data,control)
                    except subprocess.CalledProcessError as error:
                        if r['kind'] not in {'wgs_index','sample_tbi'} or error.returncode!=22:raise
                        info['files'].append(dict(path=r['path'],status='index_unavailable',error=str(error)))
                    else:
                        info['files'].append(dict(path=str(path),status='verified',size_bytes=path.stat().st_size))
                api.atomic_json(report,info)
            info.update(status='success',finished=time.time(),elapsed_seconds=time.time()-began)
            api.atomic_json(report,info)
            print(sample,'개인 입력 수신 완료. 본처리가 같은 파일을 재사용합니다.',flush=True)
            return info
        except Exception as error:
            info.update(status='failed',error=str(error),finished=time.time())
            api.atomic_json(report,info)
            raise


def worker(sample):
    from handoff.condor_runtime import load_bundle,read_ad
    from handoff import cli
    planned=json.loads((OPS/'assignment.json').read_text())
    matches=[t for t in planned if t['sample']==sample]
    if len(matches)!=1:raise ValueError('고정 배정 명단에서 샘플을 확인하세요.')
    task=matches[0]
    job_path=os.environ.get('_CONDOR_JOB_AD');machine_path=os.environ.get('_CONDOR_MACHINE_AD')
    if not job_path or not machine_path:raise ValueError('선행수신 worker는 Condor가 시작해야 합니다.')
    job=read_ad(job_path);machine=read_ad(machine_path)
    if job.get('RequestCpus')!=2 or job.get('RequestMemory',0)<4096 or machine.get('Cpus',0)<2:
        raise ValueError('선행수신 CPU2/메모리4GiB 배정을 확인하세요.')
    c,rows=load_bundle(task['bundle'])
    if rows[task['index']]['sample_id']!=sample:raise ValueError('샘플 index가 바뀌었습니다.')
    source=Path(task['bundle'])/('S%05d.sub'%task['index'])
    if source.read_text()!=pinned(source.read_text(),task):raise ValueError('본처리 VM 고정이 적용되지 않았습니다.')
    return download(c,rows[task['index']],task,cli)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['prepare','worker'])
    parser.add_argument('sample',nargs='?')
    args=parser.parse_args();sys.path.insert(0,str(CODE))
    if args.action=='prepare':prepare()
    else:
        if args.sample not in HOSTS:raise ValueError('허용한 10명 중 샘플을 지정하세요.')
        worker(args.sample)


if __name__=='__main__':
    try:main()
    except (OSError,ValueError,KeyError,subprocess.CalledProcessError) as error:
        print('[선행수신 보류]',str(error),file=sys.stderr)
        if isinstance(error,subprocess.CalledProcessError):
            print((error.stderr or error.stdout or '')[-4000:],file=sys.stderr)
        sys.exit(1)
