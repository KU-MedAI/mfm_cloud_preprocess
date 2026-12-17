"""로컬 QC 완료본만 공유에 게시하고 확인 후 로컬 payload 회수를 허용함."""
from pathlib import Path
import hashlib
import json
import os
import shutil
import tempfile
import time
from . import condor_space
from tools.package_paths import SCHEMA,NAME,digest,remap,receipt


def _files(root):
    pending=[Path(root)]
    while pending:
        directory=pending.pop()
        with os.scandir(directory) as stream:
            entries=sorted(stream,key=lambda entry:entry.name)
        for entry in entries:
            if entry.is_symlink():raise ValueError('최종 패키지에 symlink가 있습니다: '+entry.path)
            if entry.is_dir(follow_symlinks=False):pending.append(Path(entry.path))
            elif entry.is_file(follow_symlinks=False):
                path=Path(entry.path);yield path,path.relative_to(root).as_posix()
            else:raise ValueError('일반 파일이 아닌 패키지 항목')


def validate_source(root,sample,source_root=None):
    """기존 정리후/QC/compact/trace 계약을 유지하며 게시 때 경로만 해석함."""
    from .cleanup import cleanup_complete
    from tools.compact_manifest import completed_contigs
    root=Path(root)
    if root.name!=sample or root.is_symlink() or not cleanup_complete(root,sample,'wgs'):
        raise ValueError('정리 후 PASS WGS 완료본만 게시할 수 있습니다.')
    report=json.loads((root/'qc/final_package_validation.json').read_text())
    delivery=json.loads((root/'qc/delivery_final_validation.json').read_text())
    if report.get('sample')!=sample or report.get('mode')!='wgs' or report.get('status')!='pass' or report.get('failed_checks')!=[]:
        raise ValueError('게시 전 최종 QC 불일치')
    if delivery.get('status')!='pass' or delivery.get('errors'):
        raise ValueError('게시 전 정리 후 검증 불일치')
    layouts=list((root/'compact').glob('*/manifest.json'))
    traces=list((root/'qc/stage12_trace').glob('*/trace_manifest.json'))
    if len(layouts)!=1 or len(traces)!=1:raise ValueError('compact/trace 개수 불일치')
    manifest=json.loads(layouts[0].read_text());trace=json.loads(traces[0].read_text())
    if source_root:
        manifest=remap(manifest,source_root,root);trace=remap(trace,source_root,root)
    if manifest.get('status')!='complete' or manifest.get('validation_level')!='full':
        raise ValueError('full compact 검증이 필요합니다.')
    contigs=completed_contigs(manifest,layouts[0].parent,sample)
    if not contigs or trace.get('status')!='pass' or {k for k,v in trace.get('contigs',{}).items() if v=='pass'}!=contigs:
        raise ValueError('독립 trace와 compact의 염색체 불일치')
    if Path(trace.get('compact_root','')).resolve()!=layouts[0].parent.resolve():raise ValueError('trace의 실제 게시 경로 불일치')
    payload=manifest.get('wgs_payload','full')
    if report.get('wgs_payload','full')!=payload:raise ValueError('QC의 출력 종류 불일치')
    required={'pileup_feature':['hap_sequence.zarr','pileup.zarr','windows.tsv'],
              'sequence_only':['hap_sequence.zarr','windows.tsv'],
              'full':['hap_sequence.zarr','readset.HAP1.zarr','readset.HAP2.zarr','depth.zarr','windows.tsv']}[payload]
    for contig in contigs:
        if any(not (layouts[0].parent/contig/name).exists() for name in required):
            raise ValueError('게시할 모델 입력 누락: '+contig)
    evidence=[root/'qc/final_package_validation.json',root/'qc/delivery_final_validation.json',
              root/'metadata/cleanup_completed.json',layouts[0],traces[0]]
    return {p.relative_to(root).as_posix():digest(p) for p in evidence}


def validate_published(root,*,files=False):
    root=Path(root);value=receipt(root)
    if value is None:raise ValueError('공유 게시 영수증이 없습니다.')
    validate_source(root,value['sample'],value['source_root'])
    if files:
        seen=set();total=0
        with (root/'metadata/mondrian_payload.files.jsonl').open() as stream:
            for line in stream:
                row=json.loads(line);relative=Path(row['path'])
                if relative.is_absolute() or '..' in relative.parts or row['path'] in seen:raise ValueError('게시 목록 경로/중복 오류')
                path=root/relative
                if path.is_symlink() or not path.is_file() or path.stat().st_size!=row['size'] or digest(path)!=row['sha256']:
                    raise ValueError('공유 게시 내용 불일치: '+row['path'])
                seen.add(row['path']);total+=row['size']
        observed={r for _,r in _files(root)}-{NAME,'metadata/mondrian_payload.files.jsonl'}
        if observed!=seen or len(seen)!=value['file_count'] or total!=value['total_bytes']:
            raise ValueError('공유 게시 파일 수/용량 불일치')
    return value


def publish(c,row,source,destination):
    from .cli import atomic_json
    from .condor_runtime import locked_json,Deferred,free_bytes,claim_key
    source=Path(source).absolute();destination=Path(destination).absolute()
    output=Path(c['output_root']).resolve();sample=row['sample_id']
    if source.name!=sample or destination.name!=sample or output not in destination.parents:
        raise ValueError('게시 샘플/출력 경로 불일치')
    if destination.resolve()!=destination or source.is_symlink():raise ValueError('게시 경로 링크 거부')
    identity=dict(run_id=c['run_id'],selection_fingerprint=c['selection_fingerprint'],sample=sample)
    key=hashlib.sha256(claim_key(c,row).encode()).hexdigest()[:24]
    directory=Path(c['state_root'])/'condor/publications';directory.mkdir(parents=True,exist_ok=True)
    with (directory/(sample+'.lock')).open('a') as lock:
        import fcntl
        fcntl.flock(lock,fcntl.LOCK_EX)
        if destination.exists():
            prior=validate_published(destination,files=True)
            if any(prior.get(k)!=v for k,v in identity.items()):raise ValueError('다른 실행의 공유 완료본을 덮어쓰지 않습니다.')
            condor_space.update(c,row,phase='ready',written_bytes=prior['total_bytes']+(destination/'metadata/mondrian_payload.files.jsonl').stat().st_size+(destination/NAME).stat().st_size,root=destination)
            return prior
        evidence=validate_source(source,sample)
        if (source/NAME).exists() or (source/'metadata/mondrian_payload.files.jsonl').exists():
            raise ValueError('계산 원본에 기존 게시 영수증이 섞여 있습니다.')
        allowed={'compact','qc','metadata','logs','rna_personal'}
        if any(p.name not in allowed for p in source.iterdir()):raise ValueError('중간자료가 남은 결과를 공유에 복사하지 않습니다.')
        stage=output/'.incoming'/key/sample
        owner=directory/(sample+'.incoming.json')
        if stage.resolve()!=stage:raise ValueError('게시 임시 경로 링크 거부')
        if owner.exists():
            previous=json.loads(owner.read_text())
            if previous!={**identity,'source_root':str(source),'staging_root':str(stage)}:
                raise ValueError('다른 게시 시도의 임시 경로입니다.')
        elif stage.exists():raise ValueError('소유권 없는 기존 공유 임시 경로입니다.')
        else:atomic_json(owner,{**identity,'source_root':str(source),'staging_root':str(stage)})
        stage.mkdir(parents=True,exist_ok=True)
        inventory=directory/(sample+'.files.jsonl');tmp=inventory.with_suffix('.tmp')
        written=0;count=0;updated=0;space_checked_at=0;space_checked_bytes=0
        condor_space.update(c,row,phase='publishing',written_bytes=0,root=stage)
        with tmp.open('w') as entries:
            for path,relative in _files(source):
                before=path.stat();target=stage/relative
                if target.resolve()!=target:raise ValueError('공유 복사 대상에 symlink가 있습니다.')
                target.parent.mkdir(parents=True,exist_ok=True)
                # Zarr 파일마다 원격 statvfs RPC를 반복하지 않고 바이트/시간 경계에서 확인함.
                if time.monotonic()-space_checked_at>=5 or written+before.st_size-space_checked_bytes>=32*(1<<20):
                    if free_bytes(output)<c['condor'].get('shared_min_free_bytes',500_000_000_000)+max(before.st_size,32*(1<<20)):
                        raise Deferred('공유 게시 중 보호 여유 부족: 로컬 완료본을 보존합니다.')
                    space_checked_at=time.monotonic();space_checked_bytes=written
                checksum=hashlib.sha256();partial=target.with_name(target.name+'.mondrian-copying')
                if partial.is_symlink():raise ValueError('게시 부분파일 symlink 거부')
                with path.open('rb') as src,partial.open('wb') as dst:
                    for block in iter(lambda:src.read(8<<20),b''):
                        dst.write(block);checksum.update(block)
                after=path.stat()
                if (before.st_dev,before.st_ino,before.st_size,before.st_mtime_ns)!=(after.st_dev,after.st_ino,after.st_size,after.st_mtime_ns):
                    raise ValueError('게시 중 로컬 완료본이 변경되었습니다.')
                shutil.copystat(path,partial);os.replace(partial,target)
                entries.write(json.dumps(dict(path=relative,size=after.st_size,sha256=checksum.hexdigest()))+'\n')
                written+=after.st_size;count+=1
                if time.monotonic()-updated>=5:
                    condor_space.update(c,row,phase='publishing',written_bytes=written,root=stage)
                    print(f'[mondrian-publish] sample={sample} files={count} bytes={written}',flush=True)
                    updated=time.monotonic()
        os.replace(tmp,inventory)
        expected={json.loads(line)['path'] for line in inventory.read_text().splitlines()}
        actual={r for _,r in _files(stage)}
        if actual-{NAME,'metadata/mondrian_payload.files.jsonl'}!=expected:raise ValueError('공유 임시 폴더에 목록 밖 파일이 있습니다. 로컬 완료본을 보존합니다.')
        # 본문 전체를 공유 위치에서 확인한 뒤에만 로컬 완료본 삭제를 허용함.
        for line in inventory.read_text().splitlines():
            item=json.loads(line);path=stage/item['path']
            if path.stat().st_size!=item['size'] or digest(path)!=item['sha256']:
                raise ValueError('공유 복사 본문 검증 실패: '+item['path'])
        if validate_source(stage,sample,source)!=evidence:raise ValueError('게시 후 QC 근거가 달라졌습니다.')
        shutil.copy2(inventory,stage/'metadata/mondrian_payload.files.jsonl')
        value=dict(schema=SCHEMA,status='ready',source_root=str(source),published_root=str(destination),
            inventory_sha256=digest(inventory),file_count=count,total_bytes=written,
            verification='sha256_all_source_files',evidence_hashes=evidence,created=time.time(),**identity)
        atomic_json(stage/NAME,value)
        destination.parent.mkdir(parents=True,exist_ok=True)
        if destination.exists():raise ValueError('게시 직전 다른 완료본이 나타났습니다.')
        os.rename(stage,destination)
        validate_published(destination)
        condor_space.update(c,row,phase='ready',written_bytes=written+(destination/'metadata/mondrian_payload.files.jsonl').stat().st_size+(destination/NAME).stat().st_size,root=destination)
        atomic_json(directory/(sample+'.json'),value)
        return value
