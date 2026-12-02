"""신규 경로·동시 공간 예약·보존/재개·QC 이후 정리와 실제 BAM 내용 동일성을 검사함."""
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import json
import os
import shutil
import subprocess
import tempfile
import unittest

from handoff.local_scratch import workspace, cleanup_targets, estimate


class LocalScratchTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.store = self.base/'nvme'
        self.output = self.base/'output'
        self.config = {'output_root': str(self.output)}
        self.env = {'MFM_SCRATCH_ROOT': str(self.store), 'MFM_SCRATCH_MIN_FREE_BYTES': '0',
                    'MFM_WGS_PAYLOAD': 'pileup_feature', 'MFM_CPU_BUDGET': '16'}
        self.row = dict(sample_id='S1', wgs_input_bytes='1000', rna_input_bytes='20', wgs_input_format='cram')
        self.root = self.output/'wgs_rna_pair/P/S1'
        self.work = self.output/'_work/run/wgs_rna_pair/P/S1'
        self.fs = patch('handoff.local_scratch._filesystem', return_value='xfs')
        self.fs.start(); self.addCleanup(self.fs.stop)
        self.disk = patch('handoff.local_scratch.shutil.disk_usage', return_value=SimpleNamespace(free=10**13))
        self.disk.start(); self.addCleanup(self.disk.stop)

    def context(self, **kwargs):
        return workspace(self.config, kwargs.get('row', self.row), kwargs.get('root', self.root),
                         kwargs.get('work', self.work), kwargs.get('env', self.env), kwargs.get('executor', 'local'))

    def receipt(self):return json.loads((self.root/'metadata/local_scratch.json').read_text())

    def test_new_work_and_index_tmp_paths_are_local_but_models_stay_at_output(self):
        with self.context() as env:
            self.assertTrue(self.work.is_symlink())
            self.assertTrue(self.work.resolve().is_relative_to(self.store))
            (self.work/'prepared.bam').write_bytes(b'input')
            self.assertEqual((Path(self.receipt()['base'])/'work/prepared.bam').read_bytes(), b'input')
            for name in ('MFM_STAGE11_SCRATCH_ROOT', 'MFM_STAGE12_SCRATCH_ROOT', 'TMPDIR'):
                self.assertTrue(Path(env[name]).is_relative_to(self.store))
            self.assertEqual(env['MFM_CPU_BUDGET'], '16')
            self.assertNotIn(str(self.store), str(self.root))
        self.assertEqual(self.receipt()['status'], 'retained')
        self.assertEqual(list((self.store/'claims').glob('*.json')), [])

    def test_disabled_is_unchanged(self):
        with self.context(env={}) as env:self.assertEqual(env, {})
        self.assertFalse(self.work.exists()); self.assertFalse(self.store.exists())

    def test_existing_work_and_personal_outputs_are_not_moved(self):
        self.work.mkdir(parents=True); (self.work/'keep').write_bytes(b'old')
        with self.context() as env:self.assertNotIn('MFM_SCRATCH_ROOT', env)
        self.assertFalse(self.work.is_symlink()); self.assertEqual((self.work/'keep').read_bytes(), b'old')
        shutil.rmtree(self.work)
        (self.root/'individual_fasta').mkdir(parents=True)
        with self.context() as env:self.assertNotIn('MFM_STAGE11_SCRATCH_ROOT', env)
        self.assertFalse(self.store.exists())

    def test_failure_preserves_input_and_resume_reuses_same_work(self):
        with self.assertRaisesRegex(RuntimeError, 'failed'):
            with self.context():
                (self.work/'reads').write_bytes(b'unchanged')
                raise RuntimeError('failed')
        original = self.work.resolve(); token = self.receipt()['token']
        with self.context() as env:
            self.assertEqual(self.work.resolve(), original)
            self.assertEqual((self.work/'reads').read_bytes(), b'unchanged')
            self.assertNotEqual(env['MFM_LOCAL_SCRATCH_TOKEN'], token)

    def test_second_owner_cannot_enter_while_first_owner_holds_lock(self):
        with self.context():
            with self.assertRaises(BlockingIOError):
                with self.context():self.fail('중복 샘플 진입')

    def test_capacity_counts_other_active_samples_without_holding_global_lock(self):
        peak = estimate(self.row, self.env)['estimated_peak_bytes']
        with patch('handoff.local_scratch.shutil.disk_usage', return_value=SimpleNamespace(free=peak+GIB)):
            with self.context():
                row = dict(self.row, sample_id='S2')
                with self.context(row=row, root=self.root.with_name('S2'), work=self.work.with_name('S2')) as env:
                    self.assertNotIn('MFM_SCRATCH_ROOT', env)
                self.assertFalse(self.work.with_name('S2').is_symlink())

    def test_no_space_fallback_does_not_create_empty_local_sample(self):
        with patch('handoff.local_scratch.shutil.disk_usage', return_value=SimpleNamespace(free=1)):
            with self.context() as env:self.assertNotIn('MFM_SCRATCH_ROOT', env)
        self.assertFalse(self.work.is_symlink())
        self.assertEqual(self.receipt()['status'], 'fallback')

    def test_stale_claim_does_not_reserve_future_bytes_but_files_are_preserved(self):
        with self.context():pass
        receipt = self.receipt(); receipt['pid'] = 999999999
        (self.store/'claims'/(receipt['key']+'.json')).write_text(json.dumps(receipt))
        row = dict(self.row, sample_id='S2')
        with self.context(row=row, root=self.root.with_name('S2'), work=self.work.with_name('S2')):
            self.assertTrue(self.work.exists())

    def test_unknown_input_size_falls_back(self):
        with self.context(row=dict(self.row, wgs_input_bytes='')) as env:
            self.assertNotIn('MFM_SCRATCH_ROOT', env)
        self.assertFalse(self.work.exists())

    def test_ram_disk_or_shared_storage_is_rejected(self):
        for fs in ('tmpfs', 'ramfs', 'lustre', 'nfs4'):
            with self.subTest(fs=fs), patch('handoff.local_scratch._filesystem', return_value=fs):
                with self.assertRaisesRegex(ValueError, '로컬 디스크'):
                    with self.context():pass

    def test_modified_receipt_or_missing_node_local_files_cannot_be_reused(self):
        with self.context():pass
        marker = Path(self.receipt()['base'])/'owner.json'
        marker.write_text('{}')
        with self.assertRaisesRegex(ValueError, '불일치'):
            with self.context():pass
        marker.unlink()
        with self.assertRaisesRegex(ValueError, '복구 필요'):
            with self.context():pass

    def test_cleanup_requires_token_and_preserves_another_sample(self):
        other = self.store/'other'; other.mkdir(parents=True); (other/'keep').write_text('keep')
        with self.context() as env:
            (self.work/'reads').write_bytes(b'large')
            base = Path(self.receipt()['base'])
            (base/'stage11').mkdir(); (base/'stage11/sort').write_bytes(b'sort')
            with self.assertRaisesRegex(ValueError, '정리 권한'):
                cleanup_targets(self.root, 'S1', self.work, self.output)
            with patch.dict(os.environ, env):
                targets = cleanup_targets(self.root, 'S1', self.work, self.output)
            for path in targets:
                if path.is_symlink():path.unlink()
                else:shutil.rmtree(path)
            self.assertTrue((base/'owner.json').exists())
        self.assertFalse(base.exists()); self.assertFalse(self.work.is_symlink())
        self.assertEqual(self.receipt()['status'], 'cleaned')
        self.assertEqual((other/'keep').read_text(), 'keep')

    def test_cleanup_rejects_foreign_work_symlink(self):
        self.work.parent.mkdir(parents=True)
        self.work.symlink_to(self.base/'outside')
        with self.assertRaises((ValueError, OSError)):
            cleanup_targets(self.root, 'S1', self.work, self.output)

    def test_interrupted_cleanup_keeps_owner_for_recovery(self):
        with self.context() as env:
            (self.work/'reads').write_text('reads')
            with patch.dict(os.environ, env):cleanup_targets(self.root, 'S1', self.work, self.output)
            self.work.unlink()
            shutil.rmtree(Path(self.receipt()['base'])/'work')
            self.assertTrue((Path(self.receipt()['base'])/'owner.json').exists())
            # 나머지 임시 자료가 남으면 표식까지 지우지 않음.
            (Path(env['TMPDIR'])/'spool').write_text('spool')
        self.assertEqual(self.receipt()['status'], 'retained')
        with self.context():
            self.assertTrue(self.work.is_dir())
            self.assertEqual((Path(self.receipt()['base'])/'tmp/spool').read_text(), 'spool')

    def test_full_cleanup_keeps_final_payload_and_existing_qc_failure_blocks_deletion(self):
        from handoff.cleanup import cleanup
        def write(path, value):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(value))
        with self.context() as env:
            (self.work/'logs').mkdir(); (self.work/'logs/tool.log').write_text('tool')
            (self.work/'prepared.bam').write_text('intermediate')
            layout = self.root/'compact/layout'
            write(layout/'manifest.json', dict(status='complete', validation_level='full',
                                              records={'chr1': dict(contig='chr1', status='pass')}))
            (layout/'chr1').mkdir(); (layout/'chr1/model.bin').write_bytes(b'model')
            write(self.root/'qc/stage12_trace/all/trace_manifest.json',
                  dict(status='pass', contigs={'chr1': 'pass'}, compact_root=str(layout)))
            with patch.dict(os.environ, env), patch('handoff.cleanup.validate_predelete', side_effect=ValueError('QC fail')):
                with self.assertRaisesRegex(ValueError, 'QC fail'):
                    cleanup(self.root, 'S1', 'wgs', self.work, self.output)
            self.assertEqual((self.work/'prepared.bam').read_text(), 'intermediate')
            validation = dict(schema='mfm_delivery_final_validation_v1', sample='S1', mode='wgs', status='pass', errors=[])
            with patch.dict(os.environ, env), patch('handoff.cleanup.validate_predelete', return_value={}), \
                    patch('handoff.final_check.validate', return_value=validation):
                planned = cleanup(self.root, 'S1', 'wgs', self.work, self.output, dry_run=True)
                self.assertEqual(planned['status'], 'planned')
                self.assertTrue((self.work/'prepared.bam').is_file())
                result = cleanup(self.root, 'S1', 'wgs', self.work, self.output)
            self.assertEqual(result['status'], 'complete')
            self.assertEqual((layout/'chr1/model.bin').read_bytes(), b'model')
            self.assertEqual((self.root/'logs/work/tool.log').read_text(), 'tool')
            self.assertFalse(self.work.is_symlink())
        self.assertEqual(self.receipt()['status'], 'cleaned')

    def test_pool_policy_applies_only_to_new_local_worker(self):
        pool = self.base/'pool'; pool.mkdir()
        (pool/'policy.json').write_text(json.dumps({'local_scratch': {'root': str(self.store), 'min_free_bytes': 0}}))
        self.config['pipeline_env'] = {'MFM_CPU_POOL_DIR': str(pool)}
        env = {k:v for k,v in self.env.items() if k != 'MFM_SCRATCH_ROOT'}
        with self.context(env=env):self.assertTrue(self.work.is_symlink())
        row = dict(self.row, sample_id='S2')
        with self.context(row=row, root=self.root.with_name('S2'), work=self.work.with_name('S2'),
                          env=env, executor='slurm') as child:
            self.assertNotIn('MFM_SCRATCH_ROOT', child)

    def test_estimate_keeps_cram_expansion_and_hap_index_in_budget(self):
        cram = estimate(self.row, self.env)
        bam = estimate(dict(self.row, wgs_input_format='bam'), self.env)
        self.assertEqual(cram['estimated_peak_bytes']-bam['estimated_peak_bytes'], 12_000)
        self.assertEqual(estimate(self.row, dict(self.env, MFM_WGS_PAYLOAD='sequence_only',
                                               MFM_SEQUENCE_DEFER_RNA='1'))['estimated_peak_bytes'], 96*GIB)

    @unittest.skipUnless(shutil.which('samtools'), 'samtools 필요')
    def test_real_bam_sort_has_identical_records_on_disk_and_logical_local_work(self):
        sam = self.base/'input.sam'
        sam.write_text('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:100\n'
                       'b\t0\tchr1\t20\t60\t4M\t*\t0\t0\tACGT\tIIII\tHP:i:2\n'
                       'a\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tHP:i:1\n')
        persistent = self.base/'persistent.bam'
        subprocess.run(['samtools', 'sort', '--no-PG', '-o', str(persistent), str(sam)], check=True)
        with self.context() as env:
            local = self.work/'prepared.bam'
            subprocess.run(['samtools', 'sort', '--no-PG', '-T', str(self.work/'sort'), '-o', str(local), str(sam)],
                           env=dict(os.environ, **env), check=True)
            a = subprocess.check_output(['samtools', 'view', str(persistent)])
            b = subprocess.check_output(['samtools', 'view', str(local)])
            self.assertEqual(a, b)


GIB = 1024**3
if __name__ == '__main__':unittest.main()
