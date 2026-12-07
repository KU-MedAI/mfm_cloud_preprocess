"""20vCPU/160GiB의 balanced 입장·HAP 병렬·RAM 보호를 검증함."""
from pathlib import Path
from types import SimpleNamespace
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from handoff import resources
from handoff.queue_resources import admit, full_ram
from integrate_wgs_rna.memory_policy import GIB
from integrate_wgs_rna.realign.align_resources import alignment_plan
from integrate_wgs_rna.rna_memory import apply_star_memory, estimate_star_memory

ROOT = Path(__file__).resolve().parents[1]


class Balanced160Tests(unittest.TestCase):
    def setUp(self):
        for name in ('handoff.resources.memory_budget', 'handoff.queue_resources.memory_budget'):
            guard = patch(name, return_value=160*GIB)
            guard.start();self.addCleanup(guard.stop)

    def config(self):
        config = json.loads((ROOT/'docker/config.pileup.example.json').read_text())
        config.update(sample_cpus=20, cpu_pool_limit=20, memory_limit_bytes=160*GIB, local_jobs=1)
        config['pipeline_env'].update(MFM_MEMORY_PROFILE='balanced', MFM_MEMORY_PROFILE_REQUESTED='balanced')
        config['slurm'].update(cpus=20, memory='160G', concurrency=1)
        return config

    def test_twenty_cpus_and_balanced_profile_are_resolved_without_low(self):
        with patch.object(resources, 'cgroup_limits', return_value=(0, 160*GIB, 20)):
            config = resources.resolve(self.config(), cpu_count=20,
                                       available_memory_bytes=160*GIB, free_storage_bytes=2*1024**4)
        self.assertEqual((config['sample_cpus'], config['cpu_pool_limit']), (20, 20))
        self.assertEqual(config['memory_limit_bytes'], 160*GIB)
        self.assertEqual(config['pipeline_env']['MFM_MEMORY_PROFILE'], 'balanced')
        self.assertNotIn('MFM_BWA_INDEX_BUILD_MANIFEST', config['pipeline_env'])
        with patch.object(resources, 'cgroup_limits', return_value=(0, 160*GIB, 2)):
            with self.assertRaisesRegex(ValueError, '실제 CPU 한도'):
                resources.resolve(self.config(), cpu_count=20,
                    available_memory_bytes=160*GIB, free_storage_bytes=2*1024**4)

    def test_cli_dry_run_with_container_cpu_override(self):
        with tempfile.TemporaryDirectory() as raw:
            config = self.config()
            for key in ('data_root', 'output_root', 'state_root', 'bundled_assets_root'):
                config[key] = str(Path(raw)/key)
            config['pipeline_env']['MFM_SCRATCH_ROOT'] = ''
            path = Path(raw)/'job.json';path.write_text(json.dumps(config))
            result = subprocess.run([sys.executable, '-m', 'handoff.cli', 'dry-run',
                '--target', 'azure_poc', '--sample', 'HG00308', '--config', str(path),
                '--executor', 'local', '--sample-cpus', '2', '--cpu-pool-limit', '2',
                '--local-jobs', '1'], cwd=ROOT, capture_output=True, text=True, timeout=30)
            self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
            plan = json.loads(result.stdout)
            self.assertEqual(plan['sample_ids'], ['HG00308'])
            self.assertEqual(plan['config']['sample_cpus'], 2)
            self.assertEqual(plan['config']['pipeline_env']['MFM_MEMORY_PROFILE'], 'balanced')

    def test_large_input_does_not_imply_a_whole_file_ram_reservation(self):
        row = dict(sample_id='S', platform='illumina', read_type='short_read',
                   wgs_input_format='cram', data_group='wgs_rna_pair',
                   vcf_source='illumina_panel', phase_source='provided',
                   known_input_total_bytes=1000*GIB)
        config = self.config();config['cpu_allocation_mode'] = 'dynamic'
        self.assertEqual(full_ram([row], config), 0)
        with tempfile.TemporaryDirectory() as root, \
                patch('handoff.queue_resources.cgroup_limits', return_value=(0, 160*GIB, 20)), \
                patch('handoff.queue_resources.read_observation', side_effect=FileNotFoundError):
            self.assertEqual(admit(config, root, [], row), (True, ''))
            with patch('handoff.queue_resources.cgroup_limits', return_value=(0, 64*GIB, 20)):
                allowed, reason = admit(config, root, [], row)
                self.assertTrue(allowed)
                self.assertEqual(reason, '')

    def test_balanced_shell_keeps_both_haps_and_the_original_sort_buffer(self):
        env = dict(PATH=os.environ['PATH'], MFM_MEMORY_PROFILE='balanced',
                   MFM_MEMORY_AVAILABLE_GIB_OVERRIDE='160', MFM_SAMPLE_CPU_BUDGET='20',
                   MFM_RAM_LIMIT_BYTES=str(160*GIB))
        result = subprocess.run(['bash', '-c', '''set -eu
source ./config_v2.sh
[[ "$WGS_HAP_JOBS" == 2 && "${MFM_HAP_PARALLEL_ALLOWED:-1}" == 1 ]]
[[ "${MFM_BWA_INDEX_HAP_JOBS:-auto}" == auto ]]
[[ "$RNA_STAR_INDEX_HAP_JOBS" == 2 && "$RNA_ALIGN_HAP_JOBS" == 2 ]]
[[ "$RNA_MARKDUP_HAP_JOBS" == 2 && "$RNA_COVERAGE_HAP_JOBS" == 2 ]]
[[ "$WGS_SORT_MEM" == 2G && "$RNA_PIPELINE_OVERLAP" != 0 ]]
'''], env=env, cwd=ROOT, capture_output=True, text=True, timeout=20)
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)

    def test_alignment_can_use_two_haps_within_twenty_cpus(self):
        config = SimpleNamespace(platform='illumina', illumina_aligner='bwa-mem2',
            threads=8, sort_threads=2, sort_mem='2G', hap_jobs=2, input_decode_threads=0,
            fastq_threads=0, bwa_index_file_bytes=15_812_000_000,
            output_qc_separate=True, bwa_batch_bases=0)
        env = dict(MFM_MEMORY_PROFILE='balanced', WGS_AUTO_THREADS='1',
                   MFM_WGS_ALIGN_REQUESTED='auto', MFM_WGS_SORT_REQUESTED='auto',
                   MFM_WGS_HAP_REQUESTED='auto')
        plan = alignment_plan(config, {1:2_875_000_000, 2:2_875_000_000}, 20, 128*GIB, env)
        self.assertIsNotNone(plan)
        self.assertEqual(plan['hap_jobs'], 2)
        self.assertLessEqual(plan['reserved_cpus'], 20)
        self.assertLessEqual(plan['reserved_memory_bytes'], 128*GIB)

    def test_star_haps_can_both_reserve_actual_memory_and_reject_excess(self):
        guard = patch.dict(os.environ, {'MFM_RESOURCE_RESERVATIONS':'1'})
        guard.start();self.addCleanup(guard.stop)
        with tempfile.TemporaryDirectory() as raw:
            root = Path(raw);(root/'leases').mkdir()
            (root/'leases/sample.json').write_text(json.dumps({'branch':'SAMPLE', 'memory_bytes':4*GIB}))
            paths = [root/'leases'/f'hap{h}.json' for h in (1, 2)]
            for path in paths:
                path.write_text(json.dumps({'branch':'RNA', 'cpus':10, 'memory_bytes':4*GIB}))
            with patch('integrate_wgs_rna.rna_memory.usable_memory', return_value=144*GIB):
                for mode in ('genomeGenerate', 'alignReads'):
                    plan = estimate_star_memory(mode, 10, reference_bases=3_216_000_000,
                        index_bytes=30_000_000_000, bam_sort_ram=8*GIB, profile='input_based')
                    for path in paths:
                        self.assertEqual(apply_star_memory(path, plan)['cpus'], 10)
                    total = sum(json.loads(p.read_text())['memory_bytes'] for p in (root/'leases').glob('*.json'))
                    self.assertLessEqual(total, 144*GIB)
                oversized = estimate_star_memory('alignReads', 10, index_bytes=30_000_000_000,
                    bam_sort_ram=160*GIB, profile='input_based')
                before = paths[0].read_text()
                with self.assertRaisesRegex(ValueError, '예산'):
                    apply_star_memory(paths[0], oversized)
                self.assertEqual(paths[0].read_text(), before)

    def test_star_entry_does_not_reserve_128_gib_per_hap(self):
        spec = importlib.util.spec_from_file_location('cpu_pool_160', ROOT/'scripts/cpu_pool.py')
        module = importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        with patch.dict(os.environ, {'MFM_MEMORY_PROFILE':'balanced',
                'MFM_RESOURCE_RESERVATIONS':'0',
                'MFM_RNA_MEMORY_PROFILE':'input_based', 'MFM_LONGREAD_MEMORY_PLAN':'',
                'MFM_CPU_POOL_LAYOUT':'original', 'MFM_RNA_BACKEND':'cpu'}):
            for stage in ('15', '16'):
                self.assertEqual(module.stage_memory('RNA', stage), 0)
            with patch.dict(os.environ, {'MFM_LONGREAD_MEMORY_PLAN':json.dumps({
                    'schema':'mfm_longread_stage_memory_v1', 'stage_estimates_bytes':{
                        'rna_star_index':128*GIB, 'rna_star_align':128*GIB}})}):
                for stage in ('15', '16'):
                    self.assertEqual(module.stage_memory('RNA', stage), 0)


if __name__ == '__main__':
    unittest.main()
