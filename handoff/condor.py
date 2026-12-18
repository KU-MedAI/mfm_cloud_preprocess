"""공유 파일시스템에서 준비→샘플별 1작업→집계 DAG를 제출함."""
from __future__ import annotations
import copy
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time

GIB = 1024**3


def positive(value, name):
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ValueError(name + '은 양의 정수여야 합니다.')
    return value


def options(config):
    from .condor_storage import configured
    configured(config)
    opts = dict(config.get('condor', {}))
    if opts.get('storage_mode','shared') not in {'shared','mondrian'}:raise ValueError('condor.storage_mode은 shared|mondrian이어야 합니다.')
    defaults = dict(cpus=32, memory_mib=229376, disk_mib=819200, max_jobs=9,
                    retries=0, shared_min_free_bytes=500_000_000_000,
                    shared_work_bytes=64*GIB, scratch_min_free_bytes=64*GIB)
    for key, value in defaults.items():
        opts.setdefault(key, value)
        if key != 'retries':positive(opts[key], 'condor.' + key)
    if isinstance(opts['retries'], bool) or not isinstance(opts['retries'], int) or not 0 <= opts['retries'] <= 5:
        raise ValueError('condor.retries는 0~5여야 합니다.')
    if opts['max_jobs'] > 10:
        raise ValueError('이 구성은 실행VM9대와 선택적 제어VM1대, 최대10작업을 지원합니다.')
    if opts.get('shared_filesystem_confirmed') is not True:
        raise ValueError('모든 VM의 동일 공유 마운트/권한/잠금을 확인한 뒤 condor.shared_filesystem_confirmed=true를 설정하세요.')
    opts.setdefault('admission_root', str(Path(config['data_root'])/'.mfm_condor_admission'))
    for name in ('python', 'scratch_root', 'admission_root'):
        if not isinstance(opts.get(name), str) or not Path(opts[name]).is_absolute():
            raise ValueError('condor.' + name + '에 각 실행 VM의 절대 경로를 지정하세요.')
    if opts.get('one_slot_per_vm_confirmed') is not True:
        raise ValueError('실행 VM의 단일 전체 CPU 슬롯을 구성한 뒤 condor.one_slot_per_vm_confirmed=true를 설정하세요.')
    if opts.get('controller_host') is not None and not isinstance(opts['controller_host'],str):
        raise ValueError('condor.controller_host는 hostname 문자열이어야 합니다.')
    for key,value in opts.get('pipeline_cpus_by_read_type',{}).items():
        if key not in {'short_read','long_read'} or positive(value,'계산 CPU')>opts['cpus']:
            raise ValueError('계산 CPU는 노드 할당 이내의 short_read/long_read 값이어야 합니다.')
    return opts


def submission_config(config, overrides=None):
    """제어VM의 CPU/RAM으로 실행VM 자원을 축소하지 않음."""
    c = copy.deepcopy(config); opts = options(c)
    if any(v is not None for v in (overrides or {}).values()):
        raise ValueError('HTCondor 자원은 CLI local/Slurm override 대신 config의 condor 항목에서 지정하세요.')
    c.update(resources_resolved=True, cpu_allocation_mode='fixed_sample',
             cpu_utilization='maximum', local_jobs=1, download_jobs=1,
             elastic_max_jobs=1, sample_cpus=opts['cpus'], cpu_pool_limit=opts['cpus'],
             effective_cpu_budget=opts['cpus'], memory_limit_bytes=opts['memory_mib']*1024**2,
             resource_profile='balanced')
    c['resource_resolution'] = dict(executor='condor', elastic_enabled=False,
                                   effective_total_cpu_budget=opts['cpus'])
    return c


def _path(path):
    value = str(Path(path).absolute())
    if any(ch.isspace() or ch in '\"\'\\$;#' for ch in value):
        raise ValueError('Condor 코드/설정/환경 경로에는 공백·따옴표·제어문자·$·;·#를 사용할 수 없습니다: ' + value)
    return value


def _submit_text(launch, action, opts, logs, name, index=None):
    sample = action == 'sample'
    lines = ['universe = vanilla' if sample else 'universe = local',
             'executable = /bin/bash',
             f'arguments = {launch} {action}' + (f' {index}' if index is not None else ''),
             'getenv = false', 'should_transfer_files = NO',
             f'output = {logs}/{name}.$(Cluster).$(Process).out',
             f'error = {logs}/{name}.$(Cluster).$(Process).err',
             f'log = {logs}/events.log', 'notification = Never']
    if sample:
        lines += [f'request_cpus = {opts["cpus"]}', f'request_memory = {opts["memory_mib"]}MB',
                  f'request_disk = {opts["disk_mib"]}MB',
                  # 노드 전체를 요구함. 관리자도 VM당 슬롯1개를 구성해야 함.
                  f'requirements = (TARGET.TotalSlotCpus == {opts["cpus"]})',
                  '+MFMOneSamplePerVM = True', '+MFMExecutor = "condor"']
    lines += ['queue 1', '']
    return '\n'.join(lines)


def plan(config, rows, root):
    opts = options(config); root = _path(root)
    for key in ('data_root', 'state_root', 'output_root'):_path(config[key])
    _path(opts['python']); _path(opts['scratch_root']); _path(opts['admission_root'])
    if opts.get('storage_mode')=='mondrian':
        from .condor_storage import validate_rows
        validate_rows(rows)
    ids = [r['sample_id'] for r in rows]
    if not ids or len(ids) != len(set(ids)) or any(not re.fullmatch(r'[A-Za-z0-9_.-]+', x) for x in ids):
        raise ValueError('샘플 ID가 비었거나 중복/허용하지 않는 문자가 있습니다.')
    if config.get('acceleration', {}).get('mode', 'cpu') != 'cpu':
        raise ValueError('첫 HTCondor 모드는 CPU 파이프라인만 지원합니다.')
    if any(config.get('pipeline_env',{}).get(key,'cpu')!='cpu' for key in
           ('MFM_WGS_BACKEND','MFM_RNA_BACKEND','MFM_BAM_BACKEND','MFM_COVERAGE_BACKEND','MFM_QC_BACKEND','MFM_ZARR_BACKEND')):
        raise ValueError('HTCondor CPU 모드에 GPU backend 설정이 포함되었습니다.')
    storage_plan={}
    if opts.get('storage_mode')=='mondrian':
        from .condor_storage import local_paths
        from .local_scratch import estimate
        from .sequence_mode import runtime_environment
        from .cli import sample_root
        storage_plan=dict(mode='mondrian',shared_common_root=config['data_root'],
                         shared_publish_root=config['output_root'],
                         note='개인입력과 계산중간은각VM로컬. 중앙data_root는공통준비전용.',samples=[])
        for row in rows:
            base=local_paths(config,row)
            required=estimate(row,{**config.get('pipeline_env',{}),**runtime_environment(config,row)})['estimated_peak_bytes']+int(row.get('estimated_model_bytes') or 0)+opts['scratch_min_free_bytes']
            storage_plan['samples'].append(dict(sample=row['sample_id'],local_input=str(base/'input'),
                local_output=str(base/'output'),published=str(sample_root(config,row)),
                required_local_bytes_estimate=required,fits_nominal_1TB_estimate=required<=1000000000000))
    directory = Path(config['state_root'])/'condor'
    return dict(executor='condor',storage=storage_plan, submitted=False, sample_count=len(rows), max_jobs=opts['max_jobs'],
                jobs_per_sample=1, samples_per_vm=1, options=opts,
                dag=str(directory/'pipeline.dag'),
                command=['condor_submit_dag', '-maxpre', '1', str(directory/'pipeline.dag')],
                shared_filesystem_required=True, code_root=root,
                retry_note='기본 자동 재시도0. 명시 재시도는 같은 호스트의 검증 가능한 중간자료만 재사용함.')


def submit(config, rows, root):
    result = plan(config, rows, root); opts = result['options']; root=Path(result['code_root'])
    if shutil.which('condor_submit_dag') is None:
        raise ValueError('condor_submit_dag가 없습니다. 제어VM의 HTCondor/DAGMan 설치를 확인하세요.')
    state = Path(config['state_root']); state.mkdir(parents=True, exist_ok=True)
    directory = state/'condor'; directory.mkdir(exist_ok=True)
    with (directory/'submit.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        receipt = directory/'submission.json'
        if receipt.exists() or (directory/'pipeline.dag').exists():
            raise ValueError('기존 Condor 제출/계획이 있습니다. 상태 확인 후 rescue DAG를 사용하거나 별도 state_root를 사용하세요.')
        # 기존 local/Slurm 실행 상태를 덮어쓰지 않음.
        if (state/'effective_config.json').exists() or (state/'selected_samples.tsv').exists():
            raise ValueError('새 HTCondor 실행에는 전용 state_root가 필요합니다.')
        (directory/'logs').mkdir(exist_ok=True)
        from . import planner
        from .cli import atomic_json
        config_path=state/'effective_config.json'; selection=state/'selected_samples.tsv'
        atomic_json(config_path,config);planner.write_tsv(selection,rows)
        binding=dict(schema='mfm_condor_v1', config_sha256=hashlib.sha256(config_path.read_bytes()).hexdigest(),
                     selection_sha256=hashlib.sha256(selection.read_bytes()).hexdigest(), code_root=str(root))
        atomic_json(directory/'binding.json', binding)
        launch = directory/'launch.sh'
        launch.write_text('#!/usr/bin/env bash\nset -euo pipefail\n'
            + 'cd '+shlex.quote(str(root))+'\n'
            + 'export PATH='+shlex.quote(str(Path(opts['python']).parent))+':/usr/bin:/bin\n'
            + 'export PYTHONPATH='+shlex.quote(str(root)+':'+str(root)+'/src:'+str(root)+'/vendor/MFM-DNARNAFM')+'\n'
            + 'export PYTHON_BIN='+shlex.quote(opts['python'])+'\n'
            + 'export MFM_CORE_ENV='+shlex.quote(str(Path(opts['python']).parent.parent))+'\n'
            + 'if [[ "$1" == prepare || "$1" == sample ]]; then\n'
            + '  source '+shlex.quote(str(root)+'/handoff/environment.sh')+'\n  handoff_environment\nfi\n'
            + 'exec '+shlex.quote(opts['python'])+' -m handoff.condor_runtime --bundle '+shlex.quote(str(directory))+' "$@"\n')
        launch.chmod(0o750)
        logs=directory/'logs'
        (directory/'prepare.sub').write_text(_submit_text(launch,'prepare',opts,logs,'prepare'))
        (directory/'summary.sub').write_text(_submit_text(launch,'finish',opts,logs,'summary'))
        dag=['JOB PREPARE prepare.sub', 'FINAL SUMMARY summary.sub']
        for index,row in enumerate(rows):
            node=f'S{index:05d}'
            (directory/(node+'.sub')).write_text(_submit_text(launch,'sample',opts,logs,node,index))
            dag += [f'JOB {node} {node}.sub', f'PARENT PREPARE CHILD {node}',
                    f'CATEGORY {node} SAMPLES',
                    f'SCRIPT DEFER 75 60 PRE {node} {launch} admit {index}',
                    f'SCRIPT POST {node} {launch} release {index} $RETURN',
                    f'RETRY {node} {opts["retries"]} UNLESS-EXIT 78']
        dag += [f'MAXJOBS SAMPLES {opts["max_jobs"]}', '']
        (directory/'pipeline.dag').write_text('\n'.join(dag))
        # 제출 결과를 잃은 경우에도 중복 제출보다 수동 조회를 우선함.
        atomic_json(receipt,dict(status='submitting', recorded_at=time.time(), **binding))
        completed=subprocess.run(result['command'],cwd=directory,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        match=re.search(r'submitted to cluster\s+(\d+)',completed.stdout,re.I)
        record=dict(status='submitted' if completed.returncode==0 and match else 'submission_unknown',
                    cluster_id=int(match[1]) if match else None, returncode=completed.returncode,
                    output=completed.stdout, recorded_at=time.time(), **binding)
        atomic_json(receipt,record)
        if record['status']!='submitted':
            raise ValueError('제출 결과를 확인해야 합니다. submission.json 및 condor_q 확인 후 재개하세요.')
        return {**result, **record, 'submitted':True}
