"""AWS 원본 명단을 사용자 분담 CSV에 따라 AWS와 B200으로 나눈다."""
from __future__ import annotations

import csv
import hashlib
import io
from pathlib import Path

from . import planner

MANIFEST = 'manifests/클라우드_분담/aws_b200_allocation.csv'
TARGETS = {'aws_main': 'AWS', 'b200': '현재서버'}
IDENTITY_FIELDS = {
    'source_sample_id': 'source_sample_id',
    '기관': 'assigned_lab',
    'read_type': 'read_type',
    'project_id': 'project_id',
    'wgs_input_format': 'wgs_input_format',
    '원본_batch_id': 'batch_id',
}


def select(root: Path, target: str) -> tuple[list[dict], dict]:
    """선택은 기존 TSV 행으로 반환하며 CSV의 주소/용량을 입력 계약으로 쓰지 않는다."""
    root = Path(root)
    cohort = planner.read_tsv(root/'manifests/클라우드_분담/aws_main.tsv')
    source = {row['sample_id']: row for row in cohort}
    if not cohort or len(source) != len(cohort):
        raise ValueError('AWS 원본 명단이 비었거나 샘플이 중복됩니다.')
    path = root/MANIFEST
    data = path.read_bytes()
    reader = csv.DictReader(io.StringIO(data.decode('utf-8-sig')))
    required = {'처리환경', 'sample_id', *IDENTITY_FIELDS}
    if not required <= set(reader.fieldnames or []):
        raise ValueError('AWS·B200 분담표의 필수 열이 없습니다.')
    assignment = {}
    for row in reader:
        sample = row['sample_id']
        if not sample or sample in assignment:
            raise ValueError('AWS·B200 분담표의 빈 ID/중복 샘플: ' + str(sample))
        if row['처리환경'] not in TARGETS.values():
            raise ValueError('AWS·B200 분담표의 알 수 없는 처리환경: ' + str(row['처리환경']))
        if sample not in source:
            raise ValueError('AWS 원본 명단에 없는 분담 샘플: ' + sample)
        if any(row[field] != source[sample].get(column) for field, column in IDENTITY_FIELDS.items()):
            raise ValueError('분담표와 원본 명단의 식별정보가 다릅니다: ' + sample)
        assignment[sample] = row['처리환경']
    if set(assignment) != set(source):
        raise ValueError('AWS·B200 분담표에 원본 샘플이 누락되었습니다.')
    counts = {name: sum(owner == label for owner in assignment.values()) for name, label in TARGETS.items()}
    if not all(counts.values()):
        raise ValueError('AWS·B200 분담 대상은 각각 비어 있지 않아야 합니다.')
    snapshot = {'schema': 'mfm_execution_allocation_v1', 'relative_path': MANIFEST,
                'sha256': hashlib.sha256(data).hexdigest(), 'counts': counts}
    return [row for row in cohort if assignment[row['sample_id']] == TARGETS[target]], snapshot


def validate_saved(effective: dict, current: dict) -> None:
    """이전 전량 실행 또는 변경된 분담표로 다른 환경의 샘플을 재개하지 않는다."""
    if effective.get('execution_allocation') != current:
        raise ValueError('저장된 AWS·B200 분담표 버전이 다릅니다. '
                         '이전 전량 실행은 새 분담 실행으로 재개할 수 없습니다. '
                         '새 state_root로 선택을 확인하세요.')
