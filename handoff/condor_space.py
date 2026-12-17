"""몬드리안 공유 저장소의 실제 완료본과 앞으로 게시할 양을 구분함."""
from pathlib import Path
import time


def _path(c):
    return Path(c['condor']['admission_root'])/'mondrian_ledger.json'


def _entry(c,row):
    from .condor_runtime import claim_key
    return claim_key(c,row)


def expected(c,row):
    value=int(row.get('estimated_model_bytes') or 0)
    if value<=0:raise ValueError('최종 출력 예상량이 없어 공유 게시 공간을 계획할 수 없습니다.')
    return value+int(c['condor'].get('shared_work_bytes',4*1024**3))


def admit(c,row):
    from .condor_runtime import locked_json,Deferred,free_bytes
    opts=c['condor'];key=_entry(c,row);need=expected(c,row)
    with locked_json(_path(c)) as ledger:
        entries=ledger.setdefault('entries',{})
        completed=sum(int(e.get('written_bytes',0)) for e in entries.values()
                      if e.get('phase') in {'ready','failed_publication'})
        high=opts.get('completed_high_bytes',1_000_000_000_000)
        low=opts.get('completed_low_bytes',500_000_000_000)
        paused=ledger.get('paused',False)
        if completed>=high:paused=True
        elif paused and completed<=low:paused=False
        ledger['paused']=paused
        # Deferred에서도 보류 상태를 영속화해야 하므로 잠금을 벗어난 뒤 반환함.
        future=sum(max(0,int(e.get('expected_bytes',0))-int(e.get('written_bytes',0)))
                   for k,e in entries.items() if k!=key and e.get('phase') in {'computing','publishing'})
        free=free_bytes(opts['shared_root']);floor=opts.get('shared_min_free_bytes',500_000_000_000)
        error=(f'완료본 {completed}B: {high}B 보류/{low}B 재개') if paused else None
        if not error and free<floor+future+need:
            error=f'공유 게시공간 대기: 여유={free}, 보호={floor}, 다른 미게시예상={future}, 신규={need}'
        if not error:
            old=entries.get(key,{})
            if old.get('phase')=='ready':return 0
            entries[key]=dict(sample=row['sample_id'],state_root=c['state_root'],phase='computing',
                expected_bytes=need,written_bytes=int(old.get('written_bytes',0)),updated=time.time())
    if error:raise Deferred(error)
    return 0


def update(c,row,*,phase,written_bytes=0,root=None):
    from .condor_runtime import locked_json
    with locked_json(_path(c)) as ledger:
        entry=ledger.setdefault('entries',{}).setdefault(_entry(c,row),{})
        entry.update(sample=row['sample_id'],state_root=c['state_root'],phase=phase,
                     written_bytes=int(written_bytes),updated=time.time())
        entry.setdefault('expected_bytes',expected(c,row))
        if phase=='ready':entry['expected_bytes']=int(written_bytes)
        if root is not None:entry['root']=str(root)


def release(c,row,result):
    from .condor_runtime import locked_json
    with locked_json(_path(c)) as ledger:
        entries=ledger.setdefault('entries',{});key=_entry(c,row);entry=entries.get(key)
        if entry and entry.get('phase')!='ready':
            if entry.get('written_bytes',0):
                entry.update(phase='failed_publication',expected_bytes=entry['written_bytes'])
            else:entries.pop(key,None)
    return result if 0<=result<=255 else 1


def archived(c,row):
    """NAS 수신 확인과 공유 payload 삭제가 모두 끝난 뒤에만 호출함."""
    from .condor_runtime import locked_json
    with locked_json(_path(c)) as ledger:
        entry=ledger.setdefault('entries',{}).get(_entry(c,row))
        if entry:entry.update(phase='archived',written_bytes=0,expected_bytes=0,updated=time.time())
