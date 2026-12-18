"""NFS의 POSIX 잠금 권한 조건으로 공통 준비·worker의 참조 보호를 검사한다."""
import contextlib
import errno
import fcntl
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from handoff import cli


def posix_lock(file, operation):
    # NFS 클라이언트가 flock을 변환하는 POSIX 잠금의 실제 커널 권한 검사다.
    fcntl.lockf(file, operation)


class ReferenceLeaseTests(unittest.TestCase):
    def fixture(self, root):
        bed = root/'blacklist.bed'
        bed.write_text('chr1\t0\t1\n')
        c = dict(data_root=str(root/'input'), state_root=str(root/'state'),
                 output_root=str(root/'output'), run_id='lease_test',
                 sample_cpus=1, local_jobs=1, selection_target='azure_main',
                 selection_fingerprint='reference_lease_test',
                 pipeline_env={'BLACKLIST_BED': str(bed),
                               'MFM_SHORT_READ_OUTPUT_MODE': 'pileup_feature'})
        row = dict(sample_id='TEST', platform='illumina', read_type='short_read',
                   project_id='TEST', data_group='wgs', rna_path='')
        return c, row

    def test_write_only_descriptor_cannot_take_posix_read_lock(self):
        with tempfile.TemporaryDirectory() as raw:
            with (Path(raw)/'lease').open('a') as lease:
                with self.assertRaises(OSError) as caught:
                    posix_lock(lease, fcntl.LOCK_SH)
                self.assertEqual(caught.exception.errno, errno.EBADF)

    def test_prepare_preserves_shared_and_exclusive_lock_protection(self):
        with tempfile.TemporaryDirectory() as raw:
            root = Path(raw)
            c, row = self.fixture(root)
            lease = root/'input/references/active_samples.lock'
            lease.parent.mkdir(parents=True)
            lease.write_text('existing lease\n')
            inode = lease.stat().st_ino

            def contender(operation):
                program = ('import fcntl,sys; f=open(sys.argv[1],"a+"); '
                           'fcntl.lockf(f,int(sys.argv[2])|fcntl.LOCK_NB)')
                return subprocess.run([sys.executable, '-c', program, str(lease),
                                       str(operation)], capture_output=True, text=True)

            def prepare_refs(*args, **kwargs):
                self.assertEqual(contender(fcntl.LOCK_SH).returncode, 0)
                self.assertNotEqual(contender(fcntl.LOCK_EX).returncode, 0)
                return {'ncbi': 'reference.fa'}

            with patch('handoff.cli.fcntl.flock', side_effect=posix_lock), \
                    patch('handoff.references.prepare', side_effect=prepare_refs):
                self.assertEqual(cli.prepare(c, [row]), {'ncbi': 'reference.fa'})
            self.assertEqual(contender(fcntl.LOCK_EX).returncode, 0)
            self.assertEqual(lease.read_text(), 'existing lease\n')
            self.assertEqual(lease.stat().st_ino, inode)
            self.assertEqual(json.loads((root/'state/references.json').read_text()),
                             {'ncbi': 'reference.fa'})

    def test_worker_reaches_download_under_posix_shared_lock(self):
        with tempfile.TemporaryDirectory() as raw:
            root = Path(raw)
            c, row = self.fixture(root)
            with patch('handoff.cli.fcntl.flock', side_effect=posix_lock), \
                    patch('handoff.worker_resources.apply', return_value=c), \
                    patch('handoff.io_env.apply'), \
                    patch('handoff.archive_receipt.matches', return_value=None), \
                    patch('handoff.cli.processing_complete', return_value=False), \
                    patch('integrate_wgs_rna.gpu_compare_resources.sample_slot',
                          return_value=contextlib.nullcontext({})), \
                    patch('integrate_wgs_rna.sample_cpu.sample_slot',
                          return_value=contextlib.nullcontext({})), \
                    patch('handoff.cli.sample_resources',
                          side_effect=RuntimeError('download boundary reached')) as download:
                self.assertEqual(cli.worker(c, row), 1)
            download.assert_called_once()
            record = json.loads((root/'state/samples/TEST.json').read_text())
            self.assertEqual(record['error'], 'download boundary reached')


if __name__ == '__main__':
    unittest.main()
