#!/usr/bin/env python3
"""Azure1~8번의 개인 수신만16범위로 전환하고 기존 큐에서 부분 재개함."""
from __future__ import annotations

import argparse
from contextlib import ExitStack
import fcntl
import json
import os
from os import close
from pathlib import Path
import signal
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/'src'), str(ROOT/'vendor/MFM-DNARNAFM')]
from tools.azure_common_prefetch import plan as common_plan, existing_queue, retry_failed_downloads
from handoff import download_only, queue_recovery
from handoff.downloads import safe_path
from handoff.resume import alignment_relative


def pidfd_open(pid):
    if not hasattr(os,'pidfd_open'):
        raise ValueError('pidfd 지원 시스템 Python 필요. /usr/bin/python3로 실행하세요.')
    return os.pidfd_open(pid)


def pidfd_send_signal(fd, sig):
    if not hasattr(signal,'pidfd_send_signal'):
        raise ValueError('pidfd 지원 시스템 Python 필요. /usr/bin/python3로 실행하세요.')
    return signal.pidfd_send_signal(fd,sig)


def process_identity(pid, proc_root=Path('/proc')):
    path=proc_root/str(pid)
    if path.stat().st_uid != os.getuid():
        raise ValueError('다른 사용자의 프로세스임')
    stat=(path/'stat').read_text()
    started=int(stat[stat.rfind(')')+2:].split()[19])
    argv=[part.decode() for part in (path/'cmdline').read_bytes().split(b'\0') if part]
    return started,argv


def download_workers(config, rows, proc_root=Path('/proc')):
    expected=Path(config['state_root'])/'effective_config.json'
    selected=expected.parent.parent.parent/'selected_samples.tsv'
    result=[]
    for path in proc_root.iterdir():
        if not path.name.isdigit():continue
        try:
            started,argv=process_identity(int(path.name),proc_root)
            module=argv.index('-m')
            if argv[module+1:module+3] != ['handoff.cli','download-worker']:continue
            if (Path(argv[argv.index('--effective-config')+1]).resolve()!=expected.resolve()
                    or Path(argv[argv.index('--selection')+1]).resolve()!=selected.resolve()):continue
            index=int(argv[argv.index('--task-index')+1])
            if not 0<=index<len(rows):raise ValueError('수신 task-index 범위 오류')
            result.append(dict(pid=int(path.name),started=started,argv=argv,sample=rows[index]['sample_id']))
        except (FileNotFoundError,ProcessLookupError,PermissionError,IndexError,UnicodeError):continue
        except ValueError:
            # 다른 명령의 옵션 누락은 이 실행의 수신 프로세스가 아님.
            continue
    return result


def still_transferring(config, row):
    target=safe_path(config['data_root'],alignment_relative(config,row))
    part=Path(str(target)+'.part')
    metadata=Path(str(part)+'.http.json')
    if target.is_file():return False
    if part.is_file() and metadata.is_file():
        size=int(json.loads(metadata.read_text())['size'])
        if size>0 and part.stat().st_size>=size:return False
    return True


def restart_candidates(base, stored, rows, download, proc_root):
    pool=Path(base['pipeline_env']['MFM_CPU_POOL_DIR'])
    leases=[]
    for path in (pool/'leases').glob('download_*.json'):
        try:leases.append(json.loads(path.read_text()))
        except FileNotFoundError:continue
    row_map={r['sample_id']:r for r in rows}
    result=[]
    for worker in download_workers(download,rows,proc_root):
        active=next((v for v in leases if v.get('manager_pid')==worker['pid']
                     and v.get('sample')==worker['sample']),{})
        old=active.get('download_memory_plan',{}).get('range_workers')
        if old!=16 and still_transferring(stored,row_map[worker['sample']]):result.append(worker)
    return result


def apply(config_path, *, mutate=False, proc_root=Path('/proc')):
    config_path=Path(config_path)
    if config_path.is_symlink():raise ValueError('job.json symlink 거부')
    config_path=config_path.resolve()
    base=json.loads(config_path.read_text())
    _,common_report=common_plan(base,16)
    report=dict(range_workers=16,download_memory_plan=common_report['download_memory_plan'])
    selected=existing_queue(base)
    files=[(config_path,base,'job.json')]
    workers=[];stored=None
    if selected:
        stored,rows=selected
        queue_path=Path(stored['state_root'])/'effective_config.json'
        files.append((queue_path,stored,'queue.json'))
        download=download_only.configure(stored)
        download_path=Path(download['state_root'])/'effective_config.json'
        if download_path.is_file():
            current=json.loads(download_path.read_text())
            for key in ('run_id','selection_fingerprint','state_root','data_root','output_root'):
                if current.get(key)!=download.get(key):raise ValueError('수신 장부 불일치: '+key)
            files.append((download_path,current,'download.json'))
            workers=restart_candidates(base,stored,rows,download,proc_root)
    report.update(node=base['run_id'].removeprefix('azure_short_').removesuffix('_261207'),
                  action='apply' if mutate else 'dry-run',restart_downloads=[w['sample'] for w in workers],
                  note='원본·부분파일·계산을 보존함. 새 수신worker가16범위/약2.4GiB를 함께 예약함.')
    if selected:
        report['observed_partial_bytes']={}
        for row in rows:
            part=Path(str(safe_path(stored['data_root'],alignment_relative(stored,row)))+'.part')
            if part.is_file():report['observed_partial_bytes'][row['sample_id']]=part.stat().st_size
    if not mutate:return report
    work=config_path.parent
    with (work/'.azure_download_tune.lock').open('a+') as tuning, ExitStack() as stack:
        fcntl.flock(tuning,fcntl.LOCK_EX|fcntl.LOCK_NB)
        backup=work/'download16_backup'/str(time.time_ns())
        backup.mkdir(parents=True,mode=0o700)
        for path,value,name in files:
            if path.is_symlink() or json.loads(path.read_text())!=value:raise ValueError('설정 변경/링크 감지: '+str(path))
            (backup/name).write_bytes(path.read_bytes())
            download_only.atomic_json(path,dict(value,http_range_workers=16))
        pool=Path(base['pipeline_env']['MFM_CPU_POOL_DIR']);pool.mkdir(parents=True,exist_ok=True)
        with (pool/'pool.lock').open('a+') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            policy=pool/'policy.json'
            if policy.is_symlink():raise ValueError('pool 정책 symlink 거부')
            settings=json.loads(policy.read_text()) if policy.exists() else {}
            if policy.exists():(backup/'policy.json').write_bytes(policy.read_bytes())
            settings['download_runtime']=dict(run_id=base['run_id'],range_workers=16)
            download_only.atomic_json(policy,settings)
        # 정책 전환 직전에 구형 설정으로 태어난 수신도 다시 확인함.
        if selected and download_path.is_file():
            workers=restart_candidates(base,stored,rows,download,proc_root)
        handles=[]
        for worker in workers:
            try:fd=pidfd_open(worker['pid'])
            except ProcessLookupError:continue
            stack.callback(close,fd)
            try:identity=process_identity(worker['pid'],proc_root)
            except (FileNotFoundError,ProcessLookupError):continue
            if identity!=(worker['started'],worker['argv']):raise ValueError('수신 PID/명령이 변경됨')
            handles.append((worker,fd))
        if handles:
            samples=[w['sample'] for w,_ in handles]
            queue_recovery.enqueue(stored,rows,samples,'01',False,False,download_only.atomic_json)
        restarted=[]
        for worker,fd in handles:
            try:
                pidfd_send_signal(fd,signal.SIGTERM)
                restarted.append(worker['sample'])
            except ProcessLookupError:pass
        retry_failed_downloads(base)
        report.update(backup=str(backup),restart_requested=restarted)
    return report


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,default=Path('/mnt/mfm/job.json'))
    parser.add_argument('--apply',action='store_true',help='설정 백업 후 개인 원본 수신만 부분 재개함')
    args=parser.parse_args(argv)
    if args.apply:
        fd=pidfd_open(os.getpid())
        try:pidfd_send_signal(fd,0)
        finally:close(fd)
    print(json.dumps(apply(args.config,mutate=args.apply),ensure_ascii=False,indent=2),flush=True)
    return 0


if __name__=='__main__':
    try:raise SystemExit(main())
    except (OSError,ValueError,KeyError) as error:
        print('[오류] '+str(error),file=sys.stderr)
        raise SystemExit(1)
