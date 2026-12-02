"""block 배치와 무관하게 임의 HAP 대응 위치의 모든 값을 그대로 가져오는지 검사함."""
import unittest
import numpy as np
from integrate_wgs_rna.pileup_features.complete_compute import ReferenceCache
from integrate_wgs_rna.pileup_features.schema import ARRAYS,CHANNELS


class GatherTests(unittest.TestCase):
    def test_all_arrays_preserve_bits_for_shuffled_duplicate_missing_and_boundary_positions(self):
        rng=np.random.default_rng(42)
        cache=object.__new__(ReferenceCache)
        cache.length,cache.block=1003,127
        values={}
        for name,dtype in ARRAYS.items():
            shape=(cache.length,len(CHANNELS)) if name=='features' else cache.length
            values[name]=rng.integers(0,100,size=shape).astype(dtype)
            if name=='features':values[name]/=np.float32(7)
        cache._block=lambda key:{name:array[key*cache.block:(key+1)*cache.block] for name,array in values.items()}
        for positions in [np.array([],dtype=np.int64),np.full(20,-1),np.arange(-2,1006),
                          rng.integers(-10,1010,size=5000),np.array([0,0,126,127,128,1002,1003,-1])]:
            for names in [None,('features',),('depth','reference_base_code')]:
                with self.subTest(n=len(positions),names=names):
                    actual=cache.gather(positions,names)
                    valid=(positions>=0)&(positions<cache.length)
                    for name,value in actual.items():
                        expected=np.full(value.shape,255 if name=='reference_base_code' else 0,dtype=ARRAYS[name])
                        expected[valid]=values[name][positions[valid]]
                        self.assertEqual(value.tobytes(),expected.tobytes())


if __name__=='__main__':unittest.main()
