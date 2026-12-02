"""채널 간 lookup 압축의 정확한 bit 복원·범위·기존 형식 읽기를 검사함."""
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import unittest
import zlib

import numpy as np
import zarr
from numcodecs import blosc
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'src')]
from integrate_wgs_rna.pileup_codec import FloatDictionary,CorrelatedFloatDictionary,HEADER


class CorrelatedCodecTests(unittest.TestCase):
    def test_fast_transcode_preserves_both_v1_modes_and_orders(self):
        rng=np.random.default_rng(4)
        for values in [self.fixture(),rng.integers(0,2**32,size=(1024,36),dtype='<u4').view('<f4')]:
            for order in ['C','F']:
                array=np.array(values,order=order)
                old=FloatDictionary().encode(array)
                codec=CorrelatedFloatDictionary()
                converted=codec.transcode_v1(old)
                decoded=codec.decode(converted)
                self.assertTrue(np.array_equal(array.view('u4'),decoded.view('u4')))
                self.assertLessEqual(len(converted),len(old)+36*2)
                with self.assertRaises(ValueError):codec.transcode_v1(old[:-1])
    def fixture(self):
        rng=np.random.default_rng(42)
        values=rng.integers(0,50,size=(8192,36)).astype('<f4')
        values[:,4]=50-values[:,3]
        values[:,32]=50-values[:,31]
        values[:,33]=np.minimum(values[:,31],values[:,32])
        values[:,34]=values[:,32]
        values[11,4]=-0.;values[17,32]=np.inf;values[21,33]=np.nan
        return values

    def test_related_and_arbitrary_bits_both_orders(self):
        codec=CorrelatedFloatDictionary()
        cases=[self.fixture(),np.zeros((4096,36),dtype='<f4'),
               np.random.default_rng(1).integers(0,2**32,size=(4096,36),dtype='<u4').view('<f4')]
        modes=set()
        for values in cases:
            for order in ['C','F']:
                array=np.array(values,order=order)
                encoded=codec.encode(array);modes.add(HEADER.unpack_from(encoded)[1]&1)
                decoded=codec.decode(encoded)
                self.assertTrue(np.array_equal(array.view('u4'),decoded.view('u4')))
                out=np.empty_like(array,order=order)
                codec.decode(encoded,out=out)
                self.assertTrue(np.array_equal(array.view('u4'),out.view('u4')))
        self.assertEqual(modes,{0,1})

    def test_dependency_validation_even_with_valid_crc(self):
        codec=CorrelatedFloatDictionary();encoded=codec.encode(self.fixture())
        magic,mode,channels,rows,crc=HEADER.unpack_from(encoded)
        self.assertEqual(mode&1,1)
        payload=bytearray(encoded[HEADER.size:])
        codec.entry.pack_into(payload,0,35,1,1,1,1)
        damaged=HEADER.pack(magic,mode,channels,rows,zlib.crc32(payload))+payload
        with self.assertRaises(ValueError):codec.decode(damaged)
        with self.assertRaises(ValueError):codec.decode(encoded[:-1])
        with self.assertRaises(ValueError):codec.decode(encoded[:5])

    def test_real_zarr_reopen_and_old_format(self):
        values=self.fixture()
        with tempfile.TemporaryDirectory() as raw:
            base=Path(raw)
            for codec,tag in [(FloatDictionary(),'old'),(CorrelatedFloatDictionary(),'new')]:
                for order in ['C','F']:
                    path=base/(tag+order)
                    a=zarr.open_array(str(path),mode='w',shape=values.shape,chunks=(2048,36),
                                      dtype='<f4',order=order,compressor=codec)
                    a[:]=values
                    reopened=zarr.open_array(str(path),mode='r')
                    self.assertTrue(np.array_equal(values.view('u4'),reopened[:].view('u4')))
            source=zarr.open_array(str(base/'oldF'),mode='r')
            target=zarr.open_array(str(base/'fast'),mode='w',shape=source.shape,chunks=source.chunks,
                                   dtype=source.dtype,order='F',compressor=CorrelatedFloatDictionary())
            for i in range(4):
                key=f'{i}.0'
                target.store[key]=CorrelatedFloatDictionary().transcode_v1(source.store[key])
            self.assertTrue(np.array_equal(values.view('u4'),target[:].view('u4')))
            code='import integrate_wgs_rna,zarr,sys; a=zarr.open_array(sys.argv[1]); assert a[:].shape==(8192,36)'
            import os
            subprocess.run([sys.executable,'-c',code,str(base/'newF')],check=True,
                           env=dict(os.environ,PYTHONPATH=str(ROOT/'src')))


if __name__=='__main__':unittest.main()
