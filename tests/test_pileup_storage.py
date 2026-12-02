"""무손실 코덱과 저장 재개 시 원본 보존을 검증함."""
from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
import zarr
from numcodecs import Blosc

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/'src'), str(ROOT/'vendor/MFM-DNARNAFM')]
from integrate_wgs_rna.pileup_codec import FloatDictionary
from integrate_wgs_rna.pileup_features.storage import repack_features, feature_compressor, finalize_storage


class StorageTest(unittest.TestCase):
    def test_bits_and_damage(self):
        codec = FloatDictionary(channels=36)
        rng = np.random.default_rng(42)
        cases = [np.zeros((2048,36), dtype='<f4'),
                 rng.integers(0, 2**32, size=(2048,36), dtype=np.uint32).view('<f4')]
        for array in cases:
            encoded = codec.encode(array)
            restored = np.asarray(codec.decode(encoded)).reshape(array.shape, order='F')
            self.assertTrue(np.array_equal(array.view('u4'), restored.view('u4')))
            with self.assertRaises(ValueError):codec.decode(encoded[:-1])
            with self.assertRaises(ValueError):codec.decode(encoded[:3])

    def package(self, root):
        values = np.arange(4096*36, dtype='<f4').reshape(4096,36) % 7
        hashes = {}
        for hap in ('HAP1','HAP2'):
            a = zarr.open_array(str(root/'pileup.zarr'/hap/'features'), mode='w', shape=values.shape,
                                chunks=(2048,36), dtype='<f4', order='F',
                                compressor=Blosc(cname='zstd',clevel=5,shuffle=2))
            a[:] = values
            hashes[hap] = {'features':hashlib.sha256(values).hexdigest()}
        return values, hashes

    def test_repack_resume_and_fresh_process(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp);values, hashes = self.package(root)
            with patch.dict(os.environ, {'MFM_PILEUP_STORAGE':'float_dictionary_v1'}):
                result = repack_features(root, hashes, 36)
                self.assertEqual(result['repacked_haplotypes'], ['HAP1','HAP2'])
                self.assertEqual(repack_features(root, hashes, 36)['repacked_haplotypes'], [])
            for hap in hashes:
                a = zarr.open_array(str(root/'pileup.zarr'/hap/'features'),mode='r')
                self.assertEqual(a.compressor.codec_id,'mfm_float_dictionary_v1')
                self.assertTrue(np.array_equal(a[:],values))
            env = dict(os.environ, PYTHONPATH=str(ROOT/'src'))
            subprocess.run([sys.executable,'-c',
                'import integrate_wgs_rna,zarr,sys; a=zarr.open_array(sys.argv[1]); assert a[:].shape==(4096,36)',
                str(root/'pileup.zarr/HAP1/features')],env=env,check=True)

    def test_interrupted_swap_restores_original(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp);values, hashes = self.package(root)
            path = root/'pileup.zarr/HAP1/features'
            path.rename(path.with_name('features.storage_previous'))
            repack_features(root,hashes,36)
            self.assertTrue(np.array_equal(zarr.open_array(str(path))[:], values))

    def test_v1_to_v2_fast_repack_preserves_values(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);values,hashes=self.package(root)
            with patch.dict(os.environ,{'MFM_PILEUP_STORAGE':'float_dictionary_v1'}):
                repack_features(root,hashes,36)
            with patch.dict(os.environ,{'MFM_PILEUP_STORAGE':'float_dictionary_v2'}):
                result=repack_features(root,hashes,36)
            self.assertEqual(result['repacked_haplotypes'],['HAP1','HAP2'])
            for hap in hashes:
                a=zarr.open_array(str(root/'pileup.zarr'/hap/'features'),mode='r')
                self.assertEqual(a.compressor.codec_id,'mfm_float_dictionary_v2')
                self.assertTrue(np.array_equal(a[:],values))

    def test_bad_manifest_keeps_original(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp);values, hashes = self.package(root)
            hashes['HAP1']['features'] = '0'*64
            with self.assertRaisesRegex(ValueError,'SHA'):
                repack_features(root,hashes,36)
            a = zarr.open_array(str(root/'pileup.zarr/HAP1/features'),mode='r')
            self.assertEqual(a.compressor.codec_id,'blosc')
            self.assertTrue(np.array_equal(a[:],values))

    def test_legacy_storage_and_invalid_setting(self):
        with patch.dict(os.environ, {'MFM_PILEUP_STORAGE':'blosc'}):
            self.assertEqual(feature_compressor(36).codec_id,'blosc')
        with patch.dict(os.environ, {'MFM_PILEUP_STORAGE':'wrong'}):
            with self.assertRaises(ValueError):feature_compressor(36)

    def test_final_storage_hook_and_published_protection(self):
        from integrate_wgs_rna.pileup_features.schema import SCHEMA, CHANNELS
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)/'S';d=root/'compact/layout/chr1'
            values, hashes = self.package(d)
            (root/'metadata').mkdir()
            (root/'metadata/preprocess.json').write_text('{"rna_payload":"full"}')
            (d/'contig_metadata.json').write_text(json.dumps({'pileup':{'content_sha256':hashes}}))
            (d.parent/'manifest.json').write_text(json.dumps({'schema':SCHEMA,'channels':CHANNELS,'records':{'chr1':{}}}))
            (root/'qc').mkdir()
            qc=root/'qc/final_package_validation.json';qc.write_text('{"status":"pass"}')
            with self.assertRaisesRegex(ValueError,'완료 패키지'):finalize_storage(root)
            qc.unlink()
            finalize_storage(root)
            data=json.loads((root/'metadata/preprocess.json').read_text())
            self.assertEqual(data['rna_payload'],'full')
            self.assertTrue((root/'metadata/pileup_codec.py').is_file())
            before=(root/'metadata/pileup_storage.json').read_bytes()
            qc.write_text('{"status":"pass"}')
            finalize_storage(root)
            self.assertEqual(before,(root/'metadata/pileup_storage.json').read_bytes())


if __name__ == '__main__':unittest.main()
