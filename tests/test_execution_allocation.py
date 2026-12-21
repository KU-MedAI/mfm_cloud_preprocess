"""실제 AWS700/B200557 분담과 수신·실행·재개 경계에서의 누락/중복을 검사한다."""
import copy
import csv
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
import shutil
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from handoff import cli, execution_allocation as allocation, local_queue, planner

ROOT = Path(planner.__file__).resolve().parents[1]


class ExecutionAllocationTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.config = {'data_root': str(self.base/'input'), 'output_root': str(self.base/'output'),
                       'state_root': str(self.base/'state'), 'output_layout': 'run_root',
                       'sample_cpus': 16, 'local_jobs': 1, 'cpu_pool_limit': 16,
                       'memory_limit_bytes': 10**12, 'model_target_bytes': 1,
                       'slurm': {'cpus': 16, 'concurrency': 1}}

    def selected(self, target, **extra):
        args = dict(target=target, lab=None, batch=None, sample=None, selection=None,
                    effective_config=None, command='dry-run')
        args.update(extra)
        return cli.selection(SimpleNamespace(**args))

    def invoke(self, *args, config=None):
        out = io.StringIO()
        with patch.object(sys, 'argv', ['handoff', *args]), \
             patch.object(cli, 'load_config', return_value=copy.deepcopy(config or self.config)), \
             redirect_stdout(out):
            result = cli.main()
        return result, out.getvalue()

    def snapshot(self, target='aws_main'):
        rows = self.selected(target)
        config = cli.batch_config(dict(self.config, selection_target=target), rows)
        effective = self.base/'effective.json'
        effective.write_text(json.dumps(config))
        selected = self.base/'selection.tsv'
        planner.write_tsv(selected, rows)
        return rows, config, effective, selected

    def fixture(self, edit):
        root = self.base/'package'
        target = root/allocation.MANIFEST
        target.parent.mkdir(parents=True)
        shutil.copy2(ROOT/'manifests/클라우드_분담/aws_main.tsv', target.parent/'aws_main.tsv')
        with (ROOT/allocation.MANIFEST).open(encoding='utf-8-sig', newline='') as handle:
            reader = csv.DictReader(handle)
            fields = reader.fieldnames
            rows = list(reader)
        edit(rows)
        with target.open('w', encoding='utf-8-sig', newline='') as handle:
            writer = csv.DictWriter(handle, fields)
            writer.writeheader(); writer.writerows(rows)
        return root

    def test_full_cohort_is_partitioned_once_with_institutions_preserved(self):
        aws = self.selected('aws_main'); b200 = self.selected('b200')
        original = planner.read_tsv(ROOT/'manifests/클라우드_분담/aws_main.tsv')
        by_id = {r['sample_id']: r for r in original}
        aws_ids = {r['sample_id'] for r in aws}; b200_ids = {r['sample_id'] for r in b200}
        self.assertEqual((len(aws), len(b200)), (700, 557))
        self.assertFalse(aws_ids & b200_ids)
        self.assertEqual(aws_ids | b200_ids, set(by_id))
        self.assertEqual(sum(r['read_type'] == 'long_read' for r in aws), 136)
        self.assertTrue(all(r['read_type'] == 'short_read' for r in b200))
        self.assertTrue({'HG01094', 'HG03611'} <= aws_ids)
        for row in aws + b200:
            self.assertEqual(row, by_id[row['sample_id']])
            self.assertIn(row['assigned_lab'], {'MedAI', 'TGIL'})

    def test_invalid_allocation_fails_before_dispatch(self):
        for name, edit in [
            ('duplicate', lambda rows: rows.append(rows[0].copy())),
            ('missing', lambda rows: rows.pop()),
            ('unknown_sample', lambda rows: rows[0].update(sample_id='UNKNOWN')),
            ('unknown_executor', lambda rows: rows[0].update(처리환경='OTHER')),
            ('institution_changed', lambda rows: rows[0].update(기관='TGIL')),
        ]:
            with self.subTest(name=name):
                root = self.fixture(edit)
                with self.assertRaises(ValueError): allocation.select(root, 'aws_main')
                shutil.rmtree(root)

    def test_single_sample_and_resume_cannot_cross_executor(self):
        opposite = self.selected('b200')[0]['sample_id']
        for command in ['run', 'download', 'resume', 'dry-run']:
            with self.subTest(command=command), self.assertRaises(ValueError):
                self.selected('aws_main', sample=[opposite], command=command)

    def test_dispatches_correct_rows_to_existing_queue_and_downloader(self):
        from handoff import download_only
        for target, count in [('aws_main', 700), ('b200', 557)]:
            with self.subTest(target=target), patch.object(local_queue, 'run', return_value=0) as run:
                self.assertEqual(self.invoke('run', '--target', target)[0], 0)
                self.assertEqual(len(run.call_args.args[1]), count)
            with patch.object(download_only, 'run', return_value=0) as download:
                self.assertEqual(self.invoke('download', '--target', target, '--dry-run')[0], 0)
                self.assertEqual(len(download.call_args.args[1]), count)
        self.assertFalse((self.base/'state').exists())

    def test_new_state_and_worker_keep_allocation_snapshot(self):
        rows, config, effective, selected = self.snapshot()
        self.assertIn('_split_', config['batch_key'])
        self.assertNotEqual(config['batch_key'], 'cloud_aws_main')
        self.assertEqual(config['execution_allocation']['counts'], {'aws_main': 700, 'b200': 557})
        got = self.selected('aws_main', effective_config=str(effective), selection=str(selected), command='worker')
        self.assertEqual(got, rows)
        with patch.object(cli, 'worker', return_value=0) as worker:
            result, _ = self.invoke('worker', '--effective-config', str(effective),
                                    '--selection', str(selected), '--task-index', '699', config=config)
        self.assertEqual(result, 0)
        self.assertEqual(worker.call_args.args[1], rows[699])

    def test_changed_or_missing_allocation_snapshot_cannot_resume(self):
        _, config, effective, selected = self.snapshot()
        for changed in [None, dict(config['execution_allocation'], sha256='changed')]:
            saved = dict(config)
            if changed is None: saved.pop('execution_allocation')
            else: saved['execution_allocation'] = changed
            effective.write_text(json.dumps(saved))
            with self.subTest(changed=changed), self.assertRaisesRegex(ValueError, '분담표 버전'):
                self.selected('aws_main', effective_config=str(effective), selection=str(selected))

    def test_foreign_row_cannot_be_added_to_saved_scope(self):
        rows, config, effective, selected = self.snapshot()
        foreign = self.selected('b200')[0]
        planner.write_tsv(selected, rows + [foreign])
        config['selection_scope_samples'] = [r['sample_id'] for r in rows + [foreign]]
        effective.write_text(json.dumps(config))
        with self.assertRaises(ValueError):
            self.selected('aws_main', effective_config=str(effective), selection=str(selected))


if __name__ == '__main__':
    unittest.main()
