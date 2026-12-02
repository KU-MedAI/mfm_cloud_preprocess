"""검증된 실제 index/분리 QC의 RAM과128GiB 단계 계획을 검사함."""
from pathlib import Path
from types import SimpleNamespace
import os,sys,unittest
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'src')]
from integrate_wgs_rna.memory_policy import GIB
from integrate_wgs_rna.realign.align_memory import alignment_memory
from integrate_wgs_rna.realign.phases import RealignPhases

class VerifiedIndexMemoryTests(unittest.TestCase):
    def config(self):
        return SimpleNamespace(platform='illumina',illumina_aligner='bwa-mem2',sort_mem='8G',
            bwa_index_file_bytes=15_812_000_000,output_qc_separate=True,input_decode_threads=0)

    def test_verified_mapping_has_room_for_two_haps_in_128GiB_budget(self):
        config=self.config()
        model=alignment_memory(config,{1:2_875_000_000,2:2_875_000_000},2,8,1,{})
        self.assertTrue(model['output_qc_reserved_separately'])
        self.assertEqual(model['hap_qc_buffers_bytes'],0)
        self.assertGreater(model['reference_index_bytes'],config.bwa_index_file_bytes*2)
        self.assertLessEqual(model['reserved_memory_bytes'],128*GIB*9//10)
        more=alignment_memory(config,{1:2_875_000_000,2:2_875_000_000},2,12,2,{})
        self.assertGreater(more['reserved_memory_bytes'],model['reserved_memory_bytes'])

    def test_unknown_index_and_gpu_keep_the_conservative_model(self):
        config=self.config();config.bwa_index_file_bytes=0
        model=alignment_memory(config,{1:3_000_000_000,2:3_000_000_000},2,8,1,{})
        self.assertFalse(model['output_qc_reserved_separately'])
        self.assertEqual(model['hap_qc_buffers_bytes'],48*GIB)
        config=self.config()
        for environment in [{'MFM_WGS_BACKEND':'parabricks'},{'MFM_REALIGN_MEMORY_MODEL':'legacy192'}]:
            model=alignment_memory(config,{1:3_000_000_000,2:3_000_000_000},2,8,1,environment)
            self.assertFalse(model['output_qc_reserved_separately'])
            self.assertGreaterEqual(model['reserved_memory_bytes'],192*GIB)

    def test_128GiB_indexes_run_one_at_a_time_without_lowering_virtual_address_limit(self):
        with patch.dict(os.environ,{'MFM_CPU_BUDGET':'16','MFM_RAM_LIMIT_BYTES':str(128*GIB)},clear=True):
            phase=RealignPhases()
            self.assertEqual(phase.index_jobs({1:3_000_000_000,2:3_000_000_000},'auto'),1)
            self.assertLessEqual(phase.events[-1]['reserved_memory_bytes'],128*GIB*9//10)
            old_address=(3_000_000_000*40+2*GIB)*11//10
            self.assertGreaterEqual(phase.index_address_space,old_address)

if __name__=='__main__':unittest.main()
