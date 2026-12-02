"""모델 값과 입력 지문을 유지하며 private Stage12 배열의 저장만 바꿈."""
from pathlib import Path
import hashlib
import json
import os
import shutil
import time
import uuid

import numpy as np
import zarr
from numcodecs import Blosc
from ..pileup_codec import FloatDictionary,CorrelatedFloatDictionary


def feature_compressor(channels):
    name = os.environ.get('MFM_PILEUP_STORAGE', 'float_dictionary_v1')
    if name == 'float_dictionary_v1':
        return FloatDictionary(channels=channels, level=5)
    if name == 'float_dictionary_v2':
        return CorrelatedFloatDictionary(channels=channels, level=5, blocksize=4194304)
    if name == 'blosc':
        return Blosc(cname='zstd', clevel=5, shuffle=Blosc.BITSHUFFLE)
    raise ValueError('지원하지 않는 MFM_PILEUP_STORAGE: '+name)


def _sha(array):
    state = hashlib.sha256()
    for start in range(0, array.shape[0], array.chunks[0]):
        state.update(np.ascontiguousarray(array[start:start+array.chunks[0]]))
    return state.hexdigest()


def repack_features(directory, hashes, channels):
    """샘플 잠금을 가진 Stage12에서만 호출함. 완료/이관 패키지에는 호출하지 않음."""
    directory = Path(directory)
    codec = feature_compressor(channels)
    started = time.monotonic()
    changed = []
    for hap in ('HAP1', 'HAP2'):
        parent = directory/'pileup.zarr'/hap
        path, previous = parent/'features', parent/'features.storage_previous'
        if path.is_symlink() or previous.is_symlink():
            raise ValueError('feature 저장 교체 경로가 symlink임')
        expected = hashes[hap]['features']
        if previous.exists():
            if not path.exists():
                previous.rename(path)
            else:
                current = zarr.open_array(str(path), mode='r')
                if _sha(current) != expected:
                    raise ValueError('교체 중단 배열 SHA 불일치: 이전 배열을 보존함')
                shutil.rmtree(previous)
        for stale in parent.glob('features.storage_partial.*'):
            if stale.is_symlink() or not stale.is_dir():
                raise ValueError('feature 임시 배열 경로 오류')
            shutil.rmtree(stale)
        source = zarr.open_array(str(path), mode='r')
        if source.compressor.get_config() == codec.get_config():
            continue
        if source.dtype != np.dtype('<f4') or len(source.shape) != 2 or source.shape[1] != channels:
            raise ValueError('저장 변환 대상 dtype/shape 오류')
        temporary = parent/('features.storage_partial.'+uuid.uuid4().hex)
        target = zarr.open_array(str(temporary), mode='w', shape=source.shape,
                                 chunks=(min(source.chunks[0], 1 << 20), channels),
                                 dtype=source.dtype, order='F', compressor=codec,
                                 fill_value=source.fill_value, write_empty_chunks=False)
        target.attrs.update(dict(source.attrs))
        state = hashlib.sha256()
        fast=(isinstance(codec,CorrelatedFloatDictionary)
              and source.compressor.codec_id=='mfm_float_dictionary_v1'
              and source.order=='F' and not source.filters and source.chunks==target.chunks)
        try:
            for start in range(0, source.shape[0], target.chunks[0]):
                if fast:
                    coord=(start//source.chunks[0],0)
                    payload=source.store.get(source._chunk_key(coord))
                    n=min(target.chunks[0],source.shape[0]-start)
                    if payload is None:
                        value=np.full((n,channels),source.fill_value,dtype=source.dtype)
                    else:
                        value=np.ascontiguousarray(source.compressor.decode(payload))[:n]
                        target.store[target._chunk_key(coord)]=codec.transcode_v1(payload)
                else:
                    value = np.ascontiguousarray(source[start:start+target.chunks[0]])
                    target[start:start+value.shape[0]] = value
                observed = np.ascontiguousarray(target[start:start+value.shape[0]])
                if not np.array_equal(value.view(np.uint32), observed.view(np.uint32)):
                    raise ValueError('feature 저장 변환 비트 불일치')
                state.update(value)
            if state.hexdigest() != expected:
                raise ValueError('feature 저장 변환 source SHA 불일치')
            path.rename(previous)
            temporary.rename(path)
            shutil.rmtree(previous)
            changed.append(hap)
        finally:
            if temporary.exists():
                shutil.rmtree(temporary)
    return dict(codec=codec.get_config(), repacked_haplotypes=changed,
                seconds=time.monotonic()-started)


def stamp_storage(root, channels):
    from .. import pileup_codec
    from ..pipeline.checkpoints import atomic_json
    root = Path(root)
    source = Path(pileup_codec.__file__)
    shutil.copyfile(source, root/'metadata/pileup_codec.py')
    atomic_json(root/'metadata/pileup_storage.json', dict(
        feature_compressor=feature_compressor(channels).get_config(),
        codec_source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        value_policy='float32_bitwise_lossless',
        standalone_reader='import runpy; runpy.run_path(str(sample_root / "metadata/pileup_codec.py"))'))


def _repack_contig(directory, channels):
    from numcodecs import blosc
    from ..pipeline.checkpoints import atomic_json
    blosc.set_nthreads(1)
    directory = Path(directory)
    metadata = json.loads((directory/'contig_metadata.json').read_text())
    result = repack_features(directory, metadata['pileup']['content_sha256'], channels)
    metadata['pileup']['storage'] = result
    atomic_json(directory/'contig_metadata.json', metadata)
    return result



def _trace_contig(directory):
    from numcodecs import blosc
    from .complete_export import validate_contig
    blosc.set_nthreads(1)
    metrics = {}
    validate_contig(Path(directory), source=True, metrics=metrics)
    return metrics


def _refresh_trace(root, layout, manifest):
    """실제 source를 다시 대조한 뒤에만 저장 변환으로 오래된 trace를 갱신함."""
    from tools.file_inventory import file_stats
    from ..cpu_executor import cpu_results
    from ..validation_parallel import cpu_budget
    from ..pipeline.checkpoints import atomic_json
    trace = root/'qc/stage12_trace/pileup_feature/trace_manifest.json'
    if not trace.is_file():
        return
    stamp = trace.stat().st_mtime_ns
    if not any(info.st_mtime_ns > stamp for _,info in file_stats(layout)):
        return
    previous = json.loads(trace.read_text())
    contigs = list(manifest['records'])
    workers = min(len(contigs), max(1,cpu_budget()-1))
    print(f'[PILEUP-STORAGE-TRACE] contigs={len(contigs)} workers={workers} worker_ram_bytes={4<<30}',flush=True)
    observed = {}
    for index,result,error in cpu_results(_trace_contig,[(str(layout/c),) for c in contigs],workers,
            max_workers=workers,parent_cpus=int(cpu_budget()>1),memory_per_worker_bytes=4<<30,
            address_space_per_worker_bytes=8<<30,base_memory_bytes=4<<30):
        if error is not None:raise error
        observed[contigs[index]] = result
    atomic_json(trace,dict(previous,status='pass',sample=root.name,compact_root=str(layout.resolve()),
                          contigs={c:'pass' for c in contigs},source_validation=observed,
                          storage_revalidated=True,completed_at=time.time()))


def finalize_storage(root):
    """진행 중인 패키지를 최종 QC 전에 동일 값의 새 저장 방식으로 맞춤."""
    from .schema import SCHEMA
    from ..cpu_executor import cpu_results
    from ..validation_parallel import cpu_budget
    from ..pipeline.checkpoints import atomic_json
    root = Path(root)
    manifests = list((root/'compact').glob('*/manifest.json'))
    if len(manifests) != 1:raise ValueError('pileup 저장 layout 개수 오류')
    path = manifests[0]
    manifest = json.loads(path.read_text())
    if manifest.get('schema') != SCHEMA:return
    channels = len(manifest['channels'])
    expected = feature_compressor(channels).get_config()
    pending = []
    for contig in manifest['records']:
        d = path.parent/contig
        if any(not (d/'pileup.zarr'/h/'features').exists() or
               zarr.open_array(str(d/'pileup.zarr'/h/'features'),mode='r').compressor.get_config() != expected
               for h in ('HAP1','HAP2')):
            pending.append(d)
    qc = root/'qc/final_package_validation.json'
    if qc.exists() and json.loads(qc.read_text()).get('status') == 'pass':
        if pending:raise ValueError('완료 패키지의 저장 교체는 별도 출력에서 실행해야 함')
        return
    workers = min(len(pending), max(1,cpu_budget()-1))
    if pending:
        print(f'[PILEUP-STORAGE] pending_contigs={len(pending)} workers={workers}',flush=True)
        for index,result,error in cpu_results(_repack_contig,[(str(p),channels) for p in pending],workers,
                max_workers=workers,memory_per_worker_bytes=2<<30,parent_cpus=int(cpu_budget()>1),
                address_space_per_worker_bytes=4<<30):
            if error is not None:raise error
            manifest['records'][pending[index].name]['storage'] = result
        atomic_json(path,manifest)
    stamp_storage(root,channels)
    meta = root/'metadata/preprocess.json'
    data = json.loads(meta.read_text())
    data['pileup_feature_compressor'] = expected
    atomic_json(meta,data)
    _refresh_trace(root,path.parent,manifest)
    print(f'[PILEUP-STORAGE] complete codec={expected["id"]} repacked_contigs={len(pending)}',flush=True)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    finalize_storage(parser.parse_args().root)
