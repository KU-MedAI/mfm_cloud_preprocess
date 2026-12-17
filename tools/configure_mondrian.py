#!/usr/bin/env python3
"""VM 준비 후 실제 경로로 몬드리안 HTCondor 설정을 생성함. 작업은 제출하지 않음."""
from pathlib import Path
import argparse
import json
import re
import sys

ROOT=Path(__file__).resolve().parents[1]


def build(shared,local,python,*,confirm_shared=False,confirm_slot=False,controller_host=None,run_name=None):
    paths=[Path(p) for p in (shared,local,python)]
    if any(not p.is_absolute() for p in paths):raise ValueError('공유/로컬/Python은 절대 경로로 지정하세요.')
    shared,local,python=(str(p) for p in paths)
    if Path(shared)==Path('/') or Path(local)==Path('/') or Path(shared)==Path(local) or Path(shared) in Path(local).parents or Path(local) in Path(shared).parents:
        raise ValueError('공유/로컬은 서로 독립된 전용 경로여야 합니다.')
    if any(any(ch.isspace() or ch in '\"\'\\$;#' for ch in p) for p in (shared,local,python)):
        raise ValueError('Condor 경로에 공백·따옴표·$ 등의 문자를 사용할 수 없습니다.')
    c=json.loads((ROOT/'condor/mondrian.example.json').read_text())
    c.update(data_root=str(Path(shared)/'common/cache'),bundled_assets_root=str(Path(shared)/'common/assets'),
             output_root=str(Path(shared)/'final_pileup'),state_root=str(Path(shared)/'state'))
    if run_name:
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,29}',run_name):raise ValueError('run-name은 영문/숫자/-/_ 30자 이내여야 합니다.')
        area=Path(shared)/'runs'/run_name
        c.update(output_root=str(area/'final_pileup'),state_root=str(area/'state'),run_id='mondrian_'+run_name)
    c['condor'].update(paths_configured=True,shared_root=shared,scratch_root=local,python=python,
        admission_root=str(Path(shared)/'control'),shared_filesystem_confirmed=confirm_shared,
        one_slot_per_vm_confirmed=confirm_slot)
    if controller_host:c['condor'].update(controller_host=controller_host,max_jobs=10)
    return c


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--shared-root',required=True,help='모든 VM에서 동일하게 보이는 공유 스토리지 경로')
    p.add_argument('--local-root',required=True,help='VM별 독립 로컬 볼륨의 사용자 소유 전용 경로')
    p.add_argument('--python',required=True,help='모든 VM에서 동일 경로의 jj_mfm Python')
    p.add_argument('--output',required=True,type=Path)
    p.add_argument('--confirm-shared',action='store_true',help='공유 마운트/UID/잠금을 실제 확인한 경우에만 지정')
    p.add_argument('--confirm-single-slot',action='store_true',help='VM당 전체 CPU 슬롯1개를 구성한 경우에만 지정')
    p.add_argument('--controller-host',help='제어VM도 계산할 경우 실제 hostname')
    p.add_argument('--run-name',help='pilot 등 별도 시험 이름. 공통입력은 재사용하고 결과/상태는 분리함')
    args=p.parse_args(argv)
    c=build(args.shared_root,args.local_root,args.python,confirm_shared=args.confirm_shared,
            confirm_slot=args.confirm_single_slot,controller_host=args.controller_host,run_name=args.run_name)
    # 기존 경로·설정을 자동 덮어쓰거나 마운트/포맷하지 않음.
    with args.output.open('x') as stream:json.dump(c,stream,ensure_ascii=False,indent=2);stream.write('\n')
    print(json.dumps(dict(config=str(args.output.absolute()),submitted=False,
        next='관리자 확인 후 doctor → 단일샘플 dry-run → 단일샘플 run 순서로 진행하세요.'),ensure_ascii=False))
    return 0


if __name__=='__main__':
    try:sys.exit(main())
    except (ValueError,OSError) as exc:print('[설정 생성 오류] '+str(exc),file=sys.stderr);sys.exit(1)
