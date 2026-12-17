"""S3 전환의 실제 수신 정책과 인덱스 재사용·실패·동시 생성을 검증한다."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import pysam

from handoff import download_only, downloads, indexes, planner, source_policy

ROOT = Path(__file__).resolve().parents[1]


class IndexGenerationTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.data = self.root / 'data'
        self.data.mkdir()
        self.parent = self.data / 'sample.cram'
        self.reference = self.root / 'ref.fa'
        self.reference.write_text('>chr1\n' + 'ACGT' * 250 + '\n')
        pysam.faidx(str(self.reference))
        self.write_parent(2)
        self.resource = dict(path='sample.cram.crai', url='https://example.invalid/sample.cram.crai',
                             size_bytes='1', checksum='0' * 32, checksum_type='md5',
                             kind='wgs_index', action='generate_index', shared=False)
        self.target = self.data / self.resource['path']

    def write_parent(self, count):
        header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'chr1', 'LN': 1000}]}
        with pysam.AlignmentFile(str(self.parent), 'wc', header=header,
                                 reference_filename=str(self.reference)) as handle:
            for i in range(count):
                read = pysam.AlignedSegment()
                read.query_name = f'read{i}'
                read.query_sequence = 'ACGT' * 10
                read.flag = 0
                read.reference_id = 0
                read.reference_start = i * 100
                read.mapping_quality = 60
                read.cigarstring = '40M'
                read.query_qualities = pysam.qualitystring_to_array('I' * 40)
                handle.write(read)

    def run_index(self, resource=None):
        return downloads.fetch_or_index(resource or self.resource, self.data, self.root / 'state', threads=16)

    def receipt(self):
        key = hashlib.sha256(str(self.target).encode()).hexdigest()
        return self.data / '.download_records' / (key + '.json')

    def test_native_cram_index_generated_once_and_shared_by_concurrent_workers(self):
        native_run = subprocess.run
        with patch.object(downloads, 'fetch', side_effect=AssertionError('인덱스 원격 수신 금지')), \
             patch.object(indexes.subprocess, 'run', wraps=native_run) as run:
            with ThreadPoolExecutor(2) as pool:
                result = list(pool.map(lambda _: self.run_index(), range(2)))
            self.assertEqual(result, [self.target, self.target])
            self.assertEqual(run.call_count, 1)
            self.assertEqual(run.call_args.args[0][3], '15')
            self.run_index()
            self.assertEqual(run.call_count, 1)
        report = json.loads(self.receipt().read_text())
        self.assertEqual(report['status'], 'generated_index')
        with pysam.AlignmentFile(str(self.parent), 'rc', reference_filename=str(self.reference)) as handle:
            self.assertEqual(len(list(handle.fetch('chr1'))), 2)

    def test_parent_change_regenerates_and_url_change_only_reuses(self):
        self.run_index()
        self.resource['url'] = 'https://example.invalid/mirror/sample.cram.crai'
        with patch.object(indexes.subprocess, 'run', side_effect=AssertionError('불필요한 재생성')):
            self.run_index()
        self.assertEqual(json.loads(self.receipt().read_text())['url'], self.resource['url'])
        self.write_parent(4)
        self.run_index()
        with pysam.AlignmentFile(str(self.parent), 'rc', reference_filename=str(self.reference)) as handle:
            self.assertEqual(len(list(handle.fetch('chr1'))), 4)

    def test_verified_preexisting_original_is_reused_without_taking_ownership(self):
        self.run_index()
        self.receipt().unlink()
        self.resource.update(size_bytes=str(self.target.stat().st_size),
                             checksum=hashlib.md5(self.target.read_bytes()).hexdigest())
        with patch.object(indexes.subprocess, 'run', side_effect=AssertionError('기존 인덱스 재생성')):
            self.run_index()
        self.assertFalse(json.loads(self.receipt().read_text())['owned'])
        self.assertEqual(json.loads(self.receipt().read_text())['status'], 'verified')

    def test_failed_generation_preserves_owned_previous_index_and_receipt(self):
        self.run_index()
        old_bytes, old_receipt = self.target.read_bytes(), self.receipt().read_bytes()
        self.write_parent(3)
        def fail(command, **kwargs):
            Path(command[5]).write_bytes(b'partial')
            raise subprocess.CalledProcessError(1, command)
        with patch.object(indexes.subprocess, 'run', side_effect=fail):
            with self.assertRaises(subprocess.CalledProcessError):
                self.run_index()
        self.assertEqual(self.target.read_bytes(), old_bytes)
        self.assertEqual(self.receipt().read_bytes(), old_receipt)
        self.assertFalse(list(self.data.glob('*.part')))

    def test_unknown_user_index_is_never_overwritten(self):
        self.target.write_bytes(b'unknown-user-index')
        with patch.object(indexes.subprocess, 'run') as run:
            with self.assertRaisesRegex(ValueError, '사용자 index'):
                self.run_index()
        run.assert_not_called()
        self.assertEqual(self.target.read_bytes(), b'unknown-user-index')

    def test_download_only_defers_generation_and_never_transfers_placeholder(self):
        config = {'data_root': str(self.data), 'state_root': str(self.root / 'state'),
                  'pipeline_env': {}, 'sample_cpus': 16, 'operation': 'download_only'}
        with patch.dict(os.environ, {}), \
             patch.object(download_only, 'sample_resources', return_value=[self.resource]), \
             patch.object(download_only, 'sample_downloads', side_effect=lambda c, r, resources: resources), \
             patch.object(download_only, 'download_memory_lease', return_value=nullcontext()), \
             patch.object(download_only, 'fetch', side_effect=AssertionError('원격 인덱스 수신')):
            self.assertEqual(download_only.worker(config, {'sample_id': 'S'}, ROOT), 0)
        record = json.loads((self.root / 'state/samples/S.json').read_text())
        self.assertEqual(record['status'], 'success_with_missing_indexes')
        self.assertEqual(record['missing_indexes'][0]['status'], 'generate_on_preprocess')
        self.assertFalse(self.target.exists())


class S3PolicyTests(unittest.TestCase):
    def test_source_table_routes_every_short_sample_away_from_sra(self):
        counts = {'download': 0, 'generate_index': 0, 'scoped': 0}
        rows = planner.read_tsv(ROOT / 'manifests/handoff_preprocess_manifest.tsv')
        self.assertEqual(len(rows), 3212)
        short_count = 0
        for row in rows:
            if row['read_type'] != 'short_read':
                continue
            short_count += 1
            resources = [r for r in downloads.sample_resources(ROOT, row)
                         if r['kind'] in {'wgs_alignment', 'wgs_index'}]
            self.assertEqual(len(resources), 2)
            for resource in resources:
                self.assertTrue(resource['url'].startswith('https://1000genomes.s3.amazonaws.com/'))
                counts[resource['action']] += 1
                counts['scoped'] += resource['validated_scope'] == 'chr1-chr22'
        self.assertEqual(short_count, 2918)
        self.assertEqual(counts, {'download': 5491, 'generate_index': 345, 'scoped': 205})

    def test_autosome_policy_rejects_unverified_chromosome_scope(self):
        scoped = [{'validated_scope': 'chr1-chr22'}]
        for chroms in ['chr1-chr22', 'chr1', 'chr2,chr22', '1-22']:
            source_policy.check_scope(scoped, chroms)
        for chroms in ['chr1-chrX', 'chr23', 'chrX', 'chr1,chrM']:
            with self.assertRaisesRegex(ValueError, '검증 범위'):
                source_policy.check_scope(scoped, chroms)

    def test_duplicate_or_drifted_source_rows_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / 'manifests').mkdir()
            original = {'R': {'source_url': 'https://old.invalid/a.cram', 'resource_kind': 'wgs_alignment'}}
            row = dict(resource_id='R', original_url='https://old.invalid/a.cram',
                       source_url='https://new.invalid/a.cram', size_bytes='4',
                       checksum_type='md5', checksum_value='0' * 32, action='download', validated_scope='')
            path = root / 'manifests/download_sources.tsv'
            planner.write_tsv(path, [row, row])
            with self.assertRaisesRegex(ValueError, '중복'):
                source_policy.apply(root, {key: dict(value) for key, value in original.items()})
            row['original_url'] = 'https://changed.invalid/a.cram'
            planner.write_tsv(path, [row])
            with self.assertRaisesRegex(ValueError, '동결 원본'):
                source_policy.apply(root, original)


if __name__ == '__main__':
    unittest.main()
