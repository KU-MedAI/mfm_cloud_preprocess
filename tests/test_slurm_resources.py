"""Slurm 보조 작업의 1CPU 할당과 고정16CPU 샘플 설정의 호환을 검사함."""
from contextlib import redirect_stdout
import io
import json
import os
from pathlib import Path
import shlex
import sys
import tempfile
import unittest
from unittest.mock import patch

from handoff import cli, slurm


ROOT = Path(__file__).resolve().parents[1]


class SlurmResourceTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        self.config = json.loads((ROOT / 'cloud_config.pileup.example.json').read_text())
        self.config.update(local_jobs=1, cpu_pool_limit=16,
                           memory_limit_bytes=384 * 1024**3)
        for key in ('data_root', 'output_root', 'state_root', 'bundled_assets_root'):
            self.config[key] = str(self.base / key)
        self.config['slurm']['concurrency'] = 1
        self.path = self.base / 'effective_config.json'
        self.path.write_text(json.dumps(self.config))
        self.selection = self.base / 'selected_samples.tsv'
        self.commands = slurm.commands(self.config, ROOT, self.path, self.selection, 1)

    def auxiliary_config(self, index, memory_mb):
        wrapped = next(arg.removeprefix('--wrap=') for arg in self.commands[index]
                       if arg.startswith('--wrap='))
        args = shlex.split(wrapped)
        output = io.StringIO()
        with patch.dict(os.environ, {'SLURM_JOB_ID': '123456',
                                     'SLURM_CPUS_PER_TASK': '1',
                                     'SLURM_MEM_PER_NODE': str(memory_mb)}), \
             patch.object(sys, 'argv', ['handoff', 'doctor', *args[3:]]), \
             redirect_stdout(output):
            self.assertEqual(cli.main(), 0)
        return json.loads(output.getvalue())['config']

    def test_prepare_uses_its_actual_one_cpu_allocation(self):
        config = self.auxiliary_config(0, 16 * 1024)
        self.assertEqual(config['sample_cpus'], 1)
        self.assertEqual(config['local_jobs'], 1)
        self.assertEqual(config['cpu_allocation_mode'], 'fixed_sample')

    def test_summary_uses_its_actual_one_cpu_allocation(self):
        config = self.auxiliary_config(2, 4 * 1024)
        self.assertEqual(config['sample_cpus'], 1)
        self.assertEqual(config['local_jobs'], 1)

    def test_sample_retains_fixed_sixteen_cpus(self):
        with patch.dict(os.environ, {'SLURM_JOB_ID': '123457',
                                     'SLURM_CPUS_PER_TASK': '16',
                                     'SLURM_MEM_PER_NODE': str(384 * 1024)}):
            config = cli.load_config(self.path)
        self.assertEqual(config['sample_cpus'], 16)
        self.assertEqual(config['cpu_allocation_mode'], 'fixed_sample')
        self.assertIn('--cpus-per-task=16', self.commands[1])
        self.assertIn('--mem=384G', self.commands[1])
        self.assertEqual(json.loads(self.path.read_text())['sample_cpus'], 16)


if __name__ == '__main__':
    unittest.main()
