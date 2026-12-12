"""원래 FASTQ와 배포별 실제 다운로드 선택의 일치를 검증함."""
import csv
from pathlib import Path
import unittest

from handoff.downloads import sample_resources

ROOT = Path(__file__).resolve().parents[1]


def read_tsv(relative):
    with (ROOT / relative).open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


class FastqInputPolicyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files = read_tsv('manifests/handoff_read_files.tsv')
        cls.samples = {r['sample_id']: r for r in read_tsv('manifests/handoff_preprocess_manifest.tsv')}
        cls._resources = {}

    def resources(self, sample):
        if sample not in self.__class__._resources:
            self.__class__._resources[sample] = {r['path']: r for r in sample_resources(ROOT, self.samples[sample])}
        return self.__class__._resources[sample]

    def test_fastq_reads_keep_original_path_size_quality_contract(self):
        fastq = [r for r in self.files if r['format'] in {'fastq', 'fastq_gz'}]
        self.assertEqual((len(fastq), len({r['sample_id'] for r in fastq})), (141, 36))
        for row in fastq:
            received = self.resources(row['sample_id'])[row['path']]
            self.assertEqual(received['kind'], 'wgs_read')
            self.assertEqual(str(received['size_bytes']), row['size_bytes'])
            self.assertEqual(received['checksum'], row['md5'])
            self.assertNotEqual(received.get('input_format'), 'ubam')

    def test_native_ubam_inputs_remain_available(self):
        native = [r for r in self.files if r['format'] == 'ubam']
        self.assertEqual(len(native), 133)
        largest = [r for r in native if r['sample_id'] == 'HG02554']
        self.assertEqual((len(largest), sum(int(r['size_bytes']) for r in largest)), (4, 486306490943))
        for row in native:
            received = self.resources(row['sample_id'])[row['path']]
            self.assertEqual(str(received['size_bytes']), row['size_bytes'])
            self.assertEqual(received['checksum'], row['md5'])

    @unittest.skipUnless((ROOT / 'manifests/클라우드_분담/azure_main.tsv').is_file(),
                         'Azure 분담 명단을 포함한 Cloud 패키지에서 실행함')
    def test_azure_long_read_budget_matches_actual_csv_downloads(self):
        selection = read_tsv('manifests/클라우드_분담/azure_main.tsv')
        self.assertEqual(len(selection), 1257)
        longs = [r for r in selection if r['read_type'].lower().startswith('long')]
        self.assertEqual(len(longs), 125)
        resources = [r for sample in longs for r in self.resources(sample['sample_id']).values()
                     if r['kind'] in {'wgs_read', 'wgs_alignment'}]
        self.assertEqual(sum(int(r['size_bytes']) for r in resources), 17208147889078)
        path = ROOT / 'manifests/클라우드_분담/입력URL/azure_main_1257.csv'
        with path.open(encoding='utf-8-sig', newline='') as handle:
            rows = list(csv.DictReader(handle))
        selected = {r['sample_id'] for r in longs}
        actual = [r for r in rows if r['sample_id'] in selected and r['resource_kind'] in {'wgs_read', 'wgs_alignment'}]
        expected = {(sample['sample_id'], r['kind'], r['url'], str(r['size_bytes']), r['checksum'])
                    for sample in longs for r in self.resources(sample['sample_id']).values()
                    if r['kind'] in {'wgs_read', 'wgs_alignment'}}
        self.assertEqual(len(actual), len(expected))
        self.assertEqual({(r['sample_id'], r['resource_kind'], r['file_url'], r['size_bytes'], r['checksum'])
                          for r in actual}, expected)


if __name__ == '__main__':
    unittest.main()
