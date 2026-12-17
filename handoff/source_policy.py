"""동결 입력 계약을 보존하면서 검증된 다운로드 주소와 인덱스 정책을 적용한다."""
import re
from pathlib import Path
from urllib.parse import urlparse

from .planner import read_tsv


def apply(root, records):
    path = Path(root) / 'manifests/download_sources.tsv'
    if not path.is_file():
        return records
    seen = set()
    for row in read_tsv(path):
        key = row['resource_id']
        if key in seen or key not in records:
            raise ValueError('다운로드 주소표의 중복/알 수 없는 resource_id: ' + key)
        seen.add(key)
        original = records[key]
        if original['source_url'] != row['original_url']:
            raise ValueError('동결 원본과 다운로드 주소표가 다릅니다: ' + key)
        action = row['action']
        if action not in {'download', 'generate_index'}:
            raise ValueError('지원하지 않는 입력 동작: ' + action)
        if original['resource_kind'] not in {'wgs_alignment', 'wgs_read', 'wgs_index'}:
            raise ValueError('WGS 입력 외 주소 변경은 지원하지 않습니다: ' + key)
        if action == 'generate_index' and original['resource_kind'] != 'wgs_index':
            raise ValueError('원본 데이터를 인덱스로 생성할 수 없습니다: ' + key)
        if urlparse(row['source_url']).scheme not in {'https', 'http', 'ftp'}:
            raise ValueError('잘못된 다운로드 주소: ' + key)
        if not row['size_bytes'].isdigit() or int(row['size_bytes']) <= 0:
            raise ValueError('입력의 검증 크기가 없습니다: ' + key)
        read_format = row.get('input_format', '')
        read_path = row.get('relative_path', '')
        accuracy = row.get('min_read_accuracy', '')
        if read_format:
            relative = Path(read_path)
            if (read_format != 'ubam' or original['resource_kind'] != 'wgs_read'
                    or action != 'download' or relative.is_absolute() or '..' in relative.parts
                    or not read_path.endswith('.bam')
                    or relative.name != Path(urlparse(row['source_url']).path).name):
                raise ValueError('잘못된 BAM 대체 입력 경로/형식: ' + key)
            if accuracy not in {'', '0.99'}:
                raise ValueError('지원하지 않는 BAM read 품질 기준: ' + key)
            if accuracy != ('0.99' if '.Q20.' in original['source_url'] else ''):
                raise ValueError('기존 Q20 입력과 BAM 품질 기준이 다릅니다: ' + key)
        elif read_path or accuracy:
            raise ValueError('입력 형식 없는 경로/품질 변경: ' + key)
        algorithm = row['checksum_type']
        length = {'md5': 32, 'sha256': 64}.get(algorithm)
        # 공개 MD5가 없는 대체 BAM은 크기 확인 뒤 수신 시 전체 BAM CRC 검사를 거친다.
        checksum_unpublished = read_format == 'ubam' and not algorithm and not row['checksum_value']
        if not checksum_unpublished and (length is None or not re.fullmatch(r'[0-9a-fA-F]{%d}' % length, row['checksum_value'])):
            raise ValueError('입력의 검증 체크섬이 없습니다: ' + key)
        if row.get('validated_scope', '') not in {'', 'chr1-chr22'}:
            raise ValueError('알 수 없는 인덱스 검증 범위: ' + key)
        records[key] = dict(original, **{field: row[field] for field in
            ('source_url', 'size_bytes', 'checksum_type', 'checksum_value', 'action', 'validated_scope')})
        if read_format:
            records[key].update(original_relative_path=original['relative_path'], original_source_url=original['source_url'],
                                relative_path=read_path, input_format=read_format, min_read_accuracy=accuracy)
    return records


def read_files(root, rows):
    """다운로드 정책과 실제 정렬 입력의 경로·형식을 같은 원본 행으로 연결한다."""
    from .downloads import resource_tables
    records, _ = resource_tables(str(Path(root).resolve()))
    policies = {r['original_relative_path']: r for r in records.values() if r.get('input_format')}
    needs_accuracy = any(policies.get(row['path'], {}).get('min_read_accuracy') for row in rows)
    result = []
    for row in rows:
        item = dict(row)
        policy = policies.get(row['path'])
        if policy:
            if row['source_url'] != policy['original_source_url'] or row['alignment_state'] != 'unaligned':
                raise ValueError('BAM 대체와 동결 read 입력이 다릅니다: ' + row['path'])
            item.update(path=policy['relative_path'], format='ubam', file_role='alignment',
                        source_url=policy['source_url'], size_bytes=policy['size_bytes'], md5=policy['checksum_value'])
        # Q20 샘플에서만 선택 열을 추가하여 다른 샘플의 기존 실행 계약은 유지한다.
        if needs_accuracy:
            item['min_read_accuracy'] = policy.get('min_read_accuracy', '') if policy else ''
        result.append(item)
    return result


def check_scope(resources, chroms):
    if not any(r.get('validated_scope') == 'chr1-chr22' for r in resources):
        return
    for token in (chroms or 'chr1-chr22').replace(',', ' ').split():
        match = re.fullmatch(r'(?:chr)?(\d+)(?:-(?:chr)?(\d+))?', token)
        if not match or not 1 <= int(match[1]) <= int(match[2] or match[1]) <= 22:
            raise ValueError('이 S3 CRAI의 동등성 검증 범위는 chr1–chr22입니다: ' + token)
