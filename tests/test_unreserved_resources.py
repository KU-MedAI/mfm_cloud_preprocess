"""과거 과다예약과 관계없이 실행하며 도구 예산·오류·보호 설정을 유지하는지 확인함."""
from pathlib import Path
import json
import os
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from handoff.download_only import download_memory_lease
from handoff.local_queue import Adapter
from handoff.queue_resources import active_ram, admit, download_admit, full_ram
from integrate_wgs_rna.memory_policy import GIB, memory_limit
from integrate_wgs_rna.resource_policy import reservations_enabled
from integrate_wgs_rna.sample_cpu import sample_slot

ROOT = Path(__file__).resolve().parents[1]


class UnreservedTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.pool = self.root/'pool'
        (self.pool/'leases').mkdir(parents=True)
        self.stale = self.pool/'leases/old.json'
        self.stale.write_text(json.dumps(dict(sample='old', branch='WGS', cpus=1000, memory_bytes=1000*GIB)))
        (self.pool/'policy.json').write_text(json.dumps(dict(live_limits=True, cpu_pool_limit=1, memory_limit_bytes=1)))
        self.config = dict(cpu_allocation_mode='fixed_sample', sample_cpus=2, cpu_pool_limit=2,
            memory_limit_bytes=64*GIB, state_root=str(self.root), run_id='test', data_root=str(self.root),
            pipeline_env={'MFM_RESOURCE_RESERVATIONS':'0', 'MFM_CPU_POOL_DIR':str(self.pool)})
        env = dict(os.environ, MFM_RESOURCE_RESERVATIONS='0', MFM_SAMPLE_CPU_BUDGET='2',
            MFM_CPU_BUDGET='2', MFM_CPU_ALLOCATION_MODE='fixed_sample', MFM_MEMORY_PROFILE='balanced',
            MFM_RAM_LIMIT_BYTES=str(64*GIB), MFM_CPU_POOL_LEASE_FILE=str(self.stale), MFM_FIXED_SAMPLE_TOKEN='old',
            PYTHONPATH=str(ROOT)+':'+str(ROOT/'src'))
        guard = patch.dict(os.environ, env, clear=True)
        guard.start();self.addCleanup(guard.stop)

    def test_default_and_explicit_legacy_mode(self):
        self.assertFalse(reservations_enabled({}))
        self.assertTrue(reservations_enabled({'MFM_RESOURCE_RESERVATIONS':'1'}))
        with self.assertRaises(ValueError):
            reservations_enabled({'MFM_RESOURCE_RESERVATIONS':'yes'})

    def test_queue_ignores_stale_cpu_ram_reservations(self):
        row = dict(sample_id='new', platform='illumina', known_input_total_bytes=1000*GIB)
        self.assertEqual(admit(self.config, self.pool, [], row), (True, ''))
        self.assertEqual(download_admit(self.config, self.pool), (True, ''))
        self.assertEqual(full_ram([row], self.config), 0)
        self.assertEqual(active_ram(self.pool, [], row, config=self.config), 0)
        self.config.update(min_output_free_bytes=10**30, output_root=str(self.root))
        self.assertFalse(admit(self.config, self.pool, [], row)[0])

    def test_sample_and_download_do_not_create_reservations_or_address_limits(self):
        before = self.stale.read_text()
        affinity = os.sched_getaffinity(0)
        with patch('handoff.download_only.limit_worker_address_space') as limit:
            with download_memory_lease(self.config, 'new'), sample_slot(self.config, 'new') as env:
                self.assertEqual(env['MFM_SAMPLE_CPU_BUDGET'], '2')
                self.assertEqual(env['MFM_CPU_POOL_LEASE_FILE'], '')
                self.assertEqual(env['MFM_FIXED_SAMPLE_TOKEN'], '')
            limit.assert_not_called()
        self.assertEqual(os.sched_getaffinity(0), affinity)
        self.assertEqual([p.name for p in (self.pool/'leases').glob('*.json')], ['old.json'])
        self.assertEqual(self.stale.read_text(), before)

    def test_star_and_realign_do_not_reacquire_stale_leases(self):
        from integrate_wgs_rna.realign.phases import RealignPhases
        from integrate_wgs_rna.rna_memory import apply_star_memory, prepare_star_resources
        before = self.stale.read_text()
        self.assertIsNone(RealignPhases().path)
        self.assertIsNone(apply_star_memory(self.stale, {'memory_bytes':1000*GIB}))
        for tool in ('STAR', 'star_gpu.sh'):
            prepare_star_resources([tool, '--runMode', 'genomeGenerate'])
        self.assertEqual(self.stale.read_text(), before)

    def test_no_reservation_allocator_is_started(self):
        adapter = object.__new__(Adapter)
        adapter.config = self.config
        with patch('handoff.local_queue.subprocess.Popen') as popen:
            adapter.ensure_watchdog()
            popen.assert_not_called()

    def test_read_group_keeps_large_samples_in_the_queue(self):
        from handoff import read_groups
        config = read_groups.cli.load_config(ROOT/'handoff_config.example.json',
            resource_overrides={'sample_cpus':2, 'cpu_pool_limit':2, 'local_jobs':1})
        config['pipeline_env']['MFM_LONGREAD_MEMORY_MODEL'] = 'legacy'
        config['pipeline_env']['MFM_RESOURCE_RESERVATIONS'] = '0'
        with patch('handoff.read_groups.effective_memory', return_value=64*GIB):
            item = read_groups.plans('medai', 'long_read', '001', config)[0]
        self.assertEqual(item['blocked'], {})
        self.assertEqual(len(item['rows']), item['total'])

    def test_detached_stage_is_detected_without_a_reservation(self):
        from handoff.queue_resources import live_leases
        pool = self.root/'observation_only'
        records = pool/'unreserved/memory_observers'
        records.mkdir(parents=True)
        record = records/'stage.json'
        record.write_text(json.dumps(dict(manager_pid=os.getpid(), sample='new', branch='WGS',
            stage='10', cpus=0, memory_bytes=0, observation_only=True)))
        adapter = object.__new__(Adapter)
        adapter.config = self.config
        adapter.SHARED_CPU_POOL = pool
        adapter.sample_state = lambda sample: self.root/'samples'
        self.assertEqual(live_leases(pool)['new'][0]['memory_bytes'], 0)
        self.assertTrue(adapter.detached_running({'sample_id':'new'}))
        record.unlink()
        self.assertFalse(adapter.detached_running({'sample_id':'new'}))

    def test_every_stage_runs_with_no_lease_and_reports_zero_reservations(self):
        code = 'import json,os; print(json.dumps({k:os.environ.get(k) for k in ["MFM_CPU_POOL_LEASE_FILE","MFM_FIXED_SAMPLE_TOKEN","MFM_SAMPLE_CPU_BUDGET","MFM_RAM_LIMIT_BYTES"]}))'
        for branch, stage in [('WGS', s) for s in ('01','03','06','09','10','12')] + [('RNA','15'),('RNA','16'),('IO','cram_crc')]:
            with self.subTest(branch=branch, stage=stage):
                audit = self.root/f'{branch}_{stage}.jsonl'
                result = subprocess.run([sys.executable, str(ROOT/'scripts/cpu_pool.py'),
                    '--pool-dir', str(self.pool), '--total-cpus', '2', '--branch', branch, '--stage', stage,
                    '--sample', 'new', '--audit', str(audit), '--', sys.executable, '-c', code],
                    cwd=ROOT, capture_output=True, text=True, timeout=15)
                self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
                child = json.loads(result.stdout.splitlines()[-1])
                self.assertIsNone(child['MFM_CPU_POOL_LEASE_FILE'])
                self.assertIsNone(child['MFM_FIXED_SAMPLE_TOKEN'])
                self.assertLessEqual(int(child['MFM_SAMPLE_CPU_BUDGET']), 2)
                self.assertEqual(int(child['MFM_RAM_LIMIT_BYTES']), memory_limit())
                row = json.loads(audit.read_text())
                self.assertEqual((row['reserved_cpus'], row['final_reserved_memory_bytes'], row['queue_wait_sec']), (0, 0, 0))
        self.assertFalse((self.pool/'waiters').exists())

    def test_failed_command_keeps_exit_code(self):
        result = subprocess.run([sys.executable, str(ROOT/'scripts/cpu_pool.py'),
            '--pool-dir', str(self.pool), '--total-cpus', '2', '--branch', 'WGS', '--stage', '01',
            '--sample', 'new', '--', sys.executable, '-c', 'raise SystemExit(7)'],
            cwd=ROOT, capture_output=True, text=True, timeout=15)
        self.assertEqual(result.returncode, 7, result.stdout+result.stderr)


if __name__ == '__main__':
    unittest.main()
