"""사전 CPU/RAM 예약은 기본 해제하며 과거 실행만 명시적으로 선택함."""
import os


def reservations_enabled(environment=None):
    env = os.environ if environment is None else environment
    value = env.get('MFM_RESOURCE_RESERVATIONS', os.environ.get('MFM_RESOURCE_RESERVATIONS', '0'))
    if value not in {'0', '1'}:
        raise ValueError('MFM_RESOURCE_RESERVATIONS는 0 또는 1이어야 함')
    return value == '1'
