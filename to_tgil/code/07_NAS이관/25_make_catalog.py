# 검토용 발췌임. 전체 전달본에서 호출하며 단독 실행하지 않음.

# 원본: 25_make_catalog.py:88-95
def scan_sample(sample_root: Path, cohort: str, pop_meta: dict, split_of: dict) -> dict:
    archived = archived_catalog(sample_root)
    if archived is not None:
        if sample_root.name in split_of:archived['split']=split_of[sample_root.name]
        for key,value in pop_meta.get(sample_root.name,{}).items():
            if key in {'sex','pop','superpop','family_id','father','mother','related'}:archived[key]=value
        return archived
    s = sample_root.name
