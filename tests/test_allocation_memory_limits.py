"""Slurm의0/양수/음수와 실제 물리·cgroup 보호의 관계를 확인함."""
import os
import unittest
from unittest.mock import patch
from integrate_wgs_rna.memory_policy import allocation_memory_limit


class AllocationMemoryTests(unittest.TestCase):
    def test_zero_does_not_replace_physical_or_cgroup_with_zero(self):
        with patch.dict(os.environ,{},clear=True):
            expected=allocation_memory_limit()
        with patch.dict(os.environ,{'SLURM_MEM_PER_NODE':'0','SLURM_MEM_PER_CPU':'0'},clear=True):
            self.assertEqual(allocation_memory_limit(),expected)
        self.assertGreater(expected,0)

    def test_positive_node_and_per_cpu_limits_remain_limits(self):
        for env,maximum in [({'SLURM_MEM_PER_NODE':'512'},512<<20),
                            ({'SLURM_MEM_PER_NODE':'0','SLURM_MEM_PER_CPU':'128',
                              'SLURM_CPUS_PER_TASK':'3'},384<<20)]:
            with self.subTest(env=env),patch.dict(os.environ,env,clear=True):
                self.assertLessEqual(allocation_memory_limit(),maximum)

    def test_negative_limits_are_errors(self):
        for name in ['SLURM_MEM_PER_NODE','SLURM_MEM_PER_CPU']:
            with self.subTest(name=name),patch.dict(os.environ,{name:'-1'},clear=True):
                with self.assertRaises(ValueError):allocation_memory_limit()


if __name__=='__main__':unittest.main()
