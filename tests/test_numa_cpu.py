"""NUMA 개선이 허용 affinity·소유권·가용 CPU 수를 벗어나지 않는지 검사함."""
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'src')]
from integrate_wgs_rna.numa_cpu import select_cpu_ids


class NumaCpuTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        for node, value in [(0, '0-35'), (1, '36-71')]:
            folder = self.root / f'node{node}'
            folder.mkdir()
            (folder / 'cpulist').write_text(value + '\n')

    def test_third_sample_stays_on_one_node(self):
        self.assertEqual(select_cpu_ids(range(32, 68), 16, self.root), list(range(36, 52)))

    def test_existing_owners_are_never_used(self):
        used = set(range(32)) | set(range(48, 64))
        free = set(range(68)) - used
        selected = select_cpu_ids(free, 16, self.root)
        self.assertEqual(selected, list(range(36, 48)) + list(range(64, 68)))
        self.assertTrue(set(selected).isdisjoint(used))

    def test_restricted_affinity_and_fragmentation(self):
        available = [2, 5, 9, 15, 36, 40, 41, 45]
        self.assertEqual(select_cpu_ids(available, 4, self.root), [2, 5, 9, 15])
        self.assertEqual(select_cpu_ids(available, 6, self.root), sorted(available)[:6])

    def test_missing_or_invalid_topology_falls_back(self):
        available = list(range(32, 48))
        self.assertEqual(select_cpu_ids(available, 16, self.root / 'absent'), available)
        (self.root / 'node0/cpulist').write_text('not-a-cpu')
        self.assertEqual(select_cpu_ids(available, 16, self.root), available)

    def test_single_and_comma_ranges_and_invalid_request(self):
        (self.root / 'node0/cpulist').write_text('1,4-6,10')
        self.assertEqual(select_cpu_ids([0, 1, 4, 5, 6, 10], 5, self.root), [1, 4, 5, 6, 10])
        for count in [0, 7]:
            with self.assertRaises(ValueError):
                select_cpu_ids([1, 2], count, self.root)


if __name__ == '__main__':
    unittest.main()
