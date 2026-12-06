#!/usr/bin/env python3
"""NAS3에서 Azure VM들의 새 완료본을 조회하고 기존 검증 수신기로 한 명씩 받음."""
from __future__ import annotations

import argparse
import csv
import fcntl
import ipaddress
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pull_completed as receiver

# 시스템 Python으로 상태만 조회함. 전처리·서버 파일 변경·전체 패키지 import는 하지 않음.
PROBE = r'''
import json, os, shutil, socket, sys
from pathlib import Path
node, work, code, python = sys.argv[1:]
expected = 'mfm-wgsonly' + str(int(node.rsplit('_', 1)[1]))
if socket.gethostname().split('.')[0] != expected:
    raise SystemExit('노드와 실제 호스트가 다름: ' + expected)
if not shutil.which('rsync'):
    raise SystemExit('Azure VM에 rsync 필요: sudo apt-get update && sudo apt-get install -y rsync')
if not (Path(code)/'tools/nas_transfer.py').is_file():
    raise SystemExit('Azure 전처리 코드 경로가 다름: ' + code)
if not os.access(python, os.X_OK):
    print(json.dumps({'status':'waiting', 'reason':'jj_mfm Python 설치/경로 확인 대기'}))
    raise SystemExit(0)
run_id = 'azure_short_' + node + '_261207'
matches = []
for path in (Path(work)/'data/state').glob('*/effective_config.json'):
    config = json.loads(path.read_text())
    if config.get('run_id') != run_id or config.get('operation') == 'download_only':
        continue
    if (Path(config['state_root']).resolve() != path.parent.resolve()
            or Path(config['output_root']).resolve() != (Path(work)/'data/output').resolve()
            or config.get('selection_target') != 'azure_main'):
        raise SystemExit('실행 상태의 경로/대상이 예상과 다름: ' + str(path))
    matches.append(str(path))
if len(matches) > 1:
    raise SystemExit('같은 노드의 실행 상태가 여러 개임. 자동 선택하지 않음.')
print(json.dumps({'status':'ready', 'source_config':matches[0]} if matches else
                 {'status':'waiting', 'reason':'전처리 상태 생성 대기'}))
'''


def load_sources(path):
    with Path(path).open() as stream:
        table = csv.DictReader(stream, delimiter='\t')
        if table.fieldnames != ['node', 'host', 'user', 'port']:
            raise ValueError('서버 목록 열은 node, host, user, port 순서여야 함')
        rows = list(table)
    nodes = [row['node'] for row in rows]
    if len(nodes) != len(set(nodes)) or set(nodes) != {f'node_{i:02d}' for i in range(1, 9)}:
        raise ValueError('중복 없는 node_01~node_08 목록이 필요함')
    enabled = []
    for row in rows:
        if not row['host']:
            receiver.log(row['node'] + ': IP 미등록으로 조회 보류함. sources.tsv에 IP를 입력한 뒤 재시작함.')
            continue
        ipaddress.IPv4Address(row['host'])
        if not re.fullmatch(r'[a-z_][a-z0-9_-]*', row['user']):
            raise ValueError('허용되지 않은 SSH 사용자명')
        if not 1 <= int(row['port']) <= 65535:
            raise ValueError('SSH 포트 범위 오류')
        enabled.append(row)
    if not enabled or len({(r['host'], r['port']) for r in enabled}) != len(enabled):
        raise ValueError('접속할 서버가 없거나 같은 호스트/포트를 중복 등록함')
    return enabled


def source_args(options, row):
    return SimpleNamespace(
        node=row['node'], source=row['user']+'@'+row['host'],
        source_code=options.source_code, source_python=options.source_python,
        work_root=options.work_root, destination=str(options.destination),
        ssh=['ssh', '-p', row['port'], '-i', str(options.identity),
             '-o', 'IdentitiesOnly=yes', '-o', 'BatchMode=yes', '-o', 'Compression=no',
             '-o', 'ConnectTimeout=15', '-o', 'ServerAliveInterval=30', '-o', 'ServerAliveCountMax=3'],
        batch_size=1, batch=None, allow_partial=True, watch=True, remove_source=False)


def probe(args):
    command = shlex.join(['python3', '-c', PROBE, args.node, args.work_root,
                          args.source_code, args.source_python])
    result = subprocess.run([*args.ssh, args.source, command], text=True,
                            capture_output=True, check=True, timeout=60)
    value = json.loads(result.stdout)
    if value.get('status') not in {'ready', 'waiting'}:
        raise ValueError('알 수 없는 Azure 상태 응답')
    if value['status'] == 'ready':
        path = Path(value['source_config'])
        if not path.is_absolute() or '..' in path.parts:
            raise ValueError('잘못된 원격 상태 경로')
        args.source_config = str(path)
    return value


def cycle(sources, *, check=False):
    received = False
    errors = 0
    for args in sources:
        try:
            state = probe(args)
            if state['status'] == 'waiting':
                receiver.log(args.node+': '+state['reason'])
            elif check:
                receiver.log(args.node+': SSH·rsync·Python·실행 상태 확인됨')
            else:
                receiver.log(args.node+': 새 완료본 조회')
                received = receiver.cooperative_pull_once(args) or received
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
            errors += 1
            receiver.log(args.node+': 접속/명령/전송 실패. 다른 VM 조회를 계속하며 다음 주기에 재시도함.')
            detail = getattr(error, 'stderr', None)
            if detail:
                print(str(detail).strip(), file=sys.stderr, flush=True)
        # checksum·내용 충돌은 연결 오류로 취급하지 않음. source를 보존하고 전체 수신을 멈춤.
    return received, errors


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sources', type=Path, required=True)
    parser.add_argument('--identity', type=Path, required=True)
    parser.add_argument('--destination', type=Path,
                        default=Path('/NFS_DATA3/mfm_data/preprocessed_data/final_pileup'))
    parser.add_argument('--source-code', default='/home/azureuser/mfm_azure')
    parser.add_argument('--source-python', default='/mnt/mfm/conda/envs/jj_mfm/bin/python')
    parser.add_argument('--work-root', default='/mnt/mfm')
    parser.add_argument('--poll-interval', type=int, default=60)
    parser.add_argument('--once', action='store_true', help='서버별 최대 한 명씩 한 차례만 수신함')
    parser.add_argument('--check', action='store_true', help='접속·실행 상태만 조회하며 수신/영수증을 실행하지 않음')
    options = parser.parse_args(argv)
    if options.poll_interval < 1:
        parser.error('조회 간격은 양수여야 함')
    options.identity = options.identity.expanduser().resolve()
    if not options.identity.is_file() or options.identity.stat().st_mode & 0o077:
        parser.error('NAS3 개인키 파일이 없거나 권한이 넓음. chmod 600 개인키경로 필요')
    if not shutil.which('ssh') or not shutil.which('rsync'):
        parser.error('NAS3에 ssh와 rsync가 필요함')
    root = options.destination
    if not root.is_absolute() or root.name != 'final_pileup' or not root.parent.is_dir():
        parser.error('기존 NAS3 상위 경로 아래의 절대 final_pileup 경로가 필요함')
    for path in (options.source_code, options.source_python, options.work_root):
        if not Path(path).is_absolute() or '..' in Path(path).parts:
            parser.error('원격 경로는 절대경로여야 함')
    rows = load_sources(options.sources)
    sources = [source_args(options, row) for row in rows]
    if options.check:
        return int(cycle(sources, check=True)[1] != 0)
    root.mkdir(exist_ok=True)
    with (root/'.azure_nas_pull.lock').open('a+') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError('같은 NAS에서 Azure 자동 수신기가 이미 실행 중임') from None
        receiver.log(f'Azure {len(sources)}대 자동 수신 시작. 완료 한 명부터 수신하며 서버 데이터는 보존함.')
        while True:
            received, errors = cycle(sources)
            if options.once:
                return int(errors != 0)
            if not received:
                receiver.log(f'{options.poll_interval}초 후 전체 서버를 다시 조회함.')
                time.sleep(options.poll_interval)


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        receiver.log('수신 중지. 부분 파일과 이관 기록을 보존하며 같은 명령으로 재개 가능함.')
        raise SystemExit(130)
    except (OSError, ValueError) as error:
        receiver.log('[오류] '+str(error))
        raise SystemExit(1)
