#!/usr/bin/env python3
"""새 Azure 임시 NVMe만 골라 초기화 계획을 출력함. 디스크는 변경하지 않음."""
import json
import re
import subprocess
import sys


def plan_disks(inventory):
    disks = []
    for row in inventory['blockdevices']:
        if 'Microsoft NVMe Direct Disk' not in (row.get('model') or ''):
            continue
        name = row.get('name', '')
        if row.get('type') != 'disk' or not re.fullmatch(r'/dev/nvme[0-9]+n[0-9]+', name):
            raise ValueError('지원하지 않는 임시 디스크 장치: ' + name)
        if row.get('children') or row.get('fstype') or any(row.get('mountpoints') or []):
            raise ValueError('기존 데이터/파티션/사용 흔적이 있어 자동 초기화하지 않음: ' + name)
        size = int(row['size'])
        if size <= 0:
            raise ValueError('디스크 용량을 확인하지 못함: ' + name)
        disks.append((name, size))
    if not disks:
        raise ValueError('새 빈 Azure 임시 NVMe가 없습니다.')
    if len({name for name, _ in disks}) != len(disks):
        raise ValueError('임시 디스크 목록이 중복됩니다.')
    capacity = sum(size for _, size in disks)
    if capacity < 600_000_000_000:
        raise ValueError('합계 용량이 600GB 미만입니다. 기존 500GB 여유 정책을 충족할 작업 디스크가 필요합니다.')
    return {'devices': sorted(name for name, _ in disks), 'raw_capacity_bytes': capacity,
            'layout': 'raid0' if len(disks) > 1 else 'single',
            'mountpoint': '/mnt/mfm', 'destructive_action_executed': False}


def main():
    try:
        raw = subprocess.check_output(['lsblk', '--json', '--bytes', '--paths',
                                       '--output', 'NAME,TYPE,SIZE,MODEL,FSTYPE,MOUNTPOINTS'], text=True)
        print(json.dumps(plan_disks(json.loads(raw)), ensure_ascii=False, indent=2))
        return 0
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        print('[중단] ' + str(error), file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
