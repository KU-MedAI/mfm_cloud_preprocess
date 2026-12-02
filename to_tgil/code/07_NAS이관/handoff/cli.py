# 검토용 발췌임. 전체 전달본에서 호출하며 단독 실행하지 않음.

# 원본: handoff/cli.py:19-31
def processing_complete(root,sample,mode,require_cleanup=False):
    from .archive_receipt import read as read_archive
    archived=read_archive(root)
    if archived is not None:return archived['sample']==sample and archived['mode']==mode
    if require_cleanup or not ORIGINAL_LAYOUT:return cleanup_complete(root,sample,mode)
    try:
        report=json.loads((Path(root)/"qc/final_package_validation.json").read_text())
        return (report.get("schema")=="mfm_final_package_validation_v1"
                and report.get("sample")==sample and report.get("mode")==mode
                and report.get("status")=="pass" and report.get("failed_checks")==[]
                and (Path(root)/"individual_fasta/permanent_assets.json").is_file()
                and (Path(root)/"realigned").is_dir())
    except (OSError,ValueError,TypeError):return False

# 원본: handoff/cli.py:190-196
fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
record=stats/(sample+'.json');root=sample_root(c,row)
mode=completion_mode(c,row)
from .archive_receipt import matches as archived_match
if archived_match(c,row,root) is not None:return 0
from .sequence_mode import payload_matches
if processing_complete(root,sample,mode) and not payload_matches(c,row,root):
