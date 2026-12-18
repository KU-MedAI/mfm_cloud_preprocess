"""게시된 패키지의 계산 출처 경로를 현재 위치에서 메모리 안에서만 해석함."""
from pathlib import Path
import hashlib
import json

NAME='metadata/mondrian_publication.json'
SCHEMA='mfm_mondrian_publication_v1'


def digest(path):
    value=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8<<20),b''):value.update(block)
    return value.hexdigest()


def nas_location_verified(root,publication_path):
    """기존 NAS 수신기의 완료 영수증과 파일목록으로 두 번째 이동을 증명함."""
    root=Path(root).absolute()
    area=next((p for p in root.parents if p.name=='final_pileup'),None)
    if area is None:return False
    records=area/'_transfer_records'
    if not records.is_dir():return False
    publication_sha=digest(publication_path)
    for path in [*records.glob('*/'+root.name+'.verified.json'),*records.glob('*/'+root.name+'.copied.json')]:
        if path.is_symlink():continue
        proof=json.loads(path.read_text())
        if (proof.get('sample')!=root.name or proof.get('destination')!=str(root)
                or proof.get('batch_id')!=path.parent.name
                or proof.get('verification') not in {'sha256_all_files','rsync_copy_v1'}
                or (proof.get('verification')=='rsync_copy_v1' and
                    (proof.get('copy_confirmed') is not True or type(proof.get('rsync_exit_code')) is not int or proof.get('rsync_exit_code')!=0))):
            continue
        inventory=path.parent/(root.name+'.files.jsonl')
        if inventory.is_symlink() or not inventory.is_file() or digest(inventory)!=proof.get('inventory_sha256'):
            raise ValueError('NAS 수신 파일목록이 성공 영수증과 다릅니다.')
        with inventory.open() as stream:
            count=total=0;found=False
            for line in stream:
                item=json.loads(line);count+=1;total+=item['size']
                if item['path']==NAME:found=item['sha256']==publication_sha
        if found and count==proof.get('file_count') and total==proof.get('total_bytes'):return True
    return False


def receipt(root):
    root=Path(root).absolute();path=root/NAME
    if not path.exists():return None
    if path.is_symlink():raise ValueError('게시 영수증 링크 거부')
    value=json.loads(path.read_text())
    source=Path(value.get('source_root',''))
    if (value.get('schema')!=SCHEMA or value.get('status')!='ready' or value.get('sample')!=root.name
            or not Path(value.get('published_root','')).is_absolute() or not source.is_absolute() or source==Path('/')
            or source.name!=root.name or not isinstance(value.get('evidence_hashes'),dict)):
        raise ValueError('게시 영수증의 경로/샘플/상태 불일치')
    if value['published_root']!=str(root) and not nas_location_verified(root,path):
        raise ValueError('공유 게시 경로와 다르며 검증된 NAS 수신 위치도 아닙니다.')
    for relative,expected in value['evidence_hashes'].items():
        p=Path(relative)
        if p.is_absolute() or '..' in p.parts or p.parts[0] not in {'qc','metadata','compact'}:
            raise ValueError('게시 검증 근거 경로 오류')
        target=root/p
        if target.is_symlink() or root not in target.resolve().parents or digest(target)!=expected:raise ValueError('게시 후 검증 근거 변경: '+relative)
    manifest=root/'metadata/mondrian_payload.files.jsonl'
    if manifest.is_symlink() or digest(manifest)!=value.get('inventory_sha256'):
        raise ValueError('게시 파일목록 변경')
    return value


def remap(value,source,root):
    """정확한 출처 접두사만 변환하며 원본 JSON/해시를 수정하지 않음."""
    prefix=str(source).rstrip('/')+'/'
    if isinstance(value,str):
        if value==str(source):return str(root)
        if value.startswith(prefix):return str(Path(root)/value[len(prefix):])
        return value
    if isinstance(value,list):return [remap(v,source,root) for v in value]
    if isinstance(value,dict):return {k:remap(v,source,root) for k,v in value.items()}
    return value


def json_at(path,default=None):
    """카탈로그에서만 사용. 이동한 패키지는 영수증을 확인하고 경로를 연결함."""
    path=Path(path)
    if not path.is_file():return {} if default is None else default
    value=json.loads(path.read_text())
    for parent in path.parents:
        if (parent/'metadata').is_dir() and (parent/NAME).exists():
            binding=receipt(parent)
            return remap(value,binding['source_root'],parent)
    return value
