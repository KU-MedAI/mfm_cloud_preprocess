"""허용된 가용 CPU 안에서 한 NUMA 노드에 들어가는 고정 배정을 우선함."""
from pathlib import Path


def select_cpu_ids(available, count, node_root=Path('/sys/devices/system/node')):
    ordered = sorted(set(available))
    if count < 1 or len(ordered) < count:
        raise ValueError('요청한 고정 CPU 수를 가용 집합에서 배정할 수 없음')
    try:
        for path in sorted(Path(node_root).glob('node[0-9]*/cpulist')):
            members = set()
            for part in path.read_text().strip().split(','):
                first, separator, last = part.partition('-')
                low = int(first)
                high = int(last) if separator else low
                if low < 0 or high < low:
                    raise ValueError('NUMA CPU 목록의 범위가 잘못됨')
                members.update(range(low, high + 1))
            local = [cpu for cpu in ordered if cpu in members]
            if len(local) >= count:
                return local[:count]
    except (OSError, ValueError):
        pass
    return ordered[:count]
