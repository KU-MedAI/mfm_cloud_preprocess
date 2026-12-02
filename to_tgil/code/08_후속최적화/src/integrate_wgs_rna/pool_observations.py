"""느린 공유 저장소의 관측 JSON과 실제 CPU/RAM 예약 원장을 분리함."""
from pathlib import Path
from functools import lru_cache
import hashlib
import json
import os
import re
import socket

NETWORK = {'lustre','nfs','nfs4','cifs','ceph','glusterfs','fuse.glusterfs','fuse.sshfs'}
NAMES = {'memory_guard.json','watchdog.json','resource_metrics.jsonl','status.json'}


@lru_cache(maxsize=128)
def filesystem_type(path):
    path = os.path.abspath(path)
    selected = ('', '')
    for line in Path('/proc/self/mountinfo').read_text().splitlines():
        fields, detail = line.split(' - ',1)
        mount = re.sub(r'\\([0-7]{3})',lambda m:chr(int(m[1],8)),fields.split()[4])
        if (path == mount or path.startswith(mount.rstrip('/')+'/')) and len(mount)>=len(selected[0]):
            selected = mount, detail.split()[0]
    return selected[1]


def observation_path(root, name):
    if name not in NAMES:raise ValueError('관측 파일 이름 오류')
    root = Path(root)
    if filesystem_type(str(root)) not in NETWORK:return root/name
    base = Path(os.environ.get('MFM_POOL_LOCAL_STATE_ROOT','/tmp'))
    if filesystem_type(str(base)) in NETWORK:
        raise ValueError('관측 임시 저장소는 노드 로컬 파일시스템이어야 함')
    key = hashlib.sha256((socket.gethostname()+'\0'+os.path.abspath(root)).encode()).hexdigest()[:24]
    return base/f'mfm_pool_state_{os.getuid()}'/key/name


def prepare_observation(path):
    """공유 /tmp의 기존 symlink나 다른 사용자의 디렉터리를 사용하지 않음."""
    path = Path(path)
    if path.parent.parent.name != f'mfm_pool_state_{os.getuid()}':
        path.parent.mkdir(parents=True,exist_ok=True)
        return path
    for directory in (path.parent.parent,path.parent):
        directory.mkdir(mode=0o700,parents=True,exist_ok=True)
        if directory.is_symlink() or directory.stat().st_uid != os.getuid():
            raise ValueError('관측 디렉터리의 소유권/링크 오류')
    return path


def read_observation(root, name):
    path = observation_path(root,name)
    try:return json.loads(path.read_text())
    except FileNotFoundError:
        # 전환 전 소유권과 마지막 RAM 보호 시각을 초기화하지 않음.
        if path != Path(root)/name:
            try:return json.loads((Path(root)/name).read_text())
            except FileNotFoundError:pass
    return {}
