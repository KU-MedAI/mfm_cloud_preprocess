"""207 직접 설치의 무결성과 기존 파일/제출 보존을 실제 Bash로 검증한다."""
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


class InstallTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name);self.src=self.root/'source';self.src.mkdir()
        self.ops=self.root/'ops';self.dst=self.ops/'tools'
        self.started=self.root/'started';self.queued=self.root/'queried'
        text=(Path(__file__).parent/'install.sh').read_text()
        text=text.replace('$(hostname -s)', 'instance-207')
        text=text.replace('condor_q -nobatch -af ClusterId ProcId MFMPrefetchSample DAGNodeName JobStatus RemoteHost', 'printf queried >> '+str(self.queued))
        text=text.replace('MFM_OPS=/data/mfm/control/trial10_261218/prefetch10','MFM_OPS='+str(self.ops))
        (self.src/'install.sh').write_text(text)
        for name in ['prefetch10.py','worker.sh','README.md']:(self.src/name).write_text('fixture\n')
        (self.src/'207_시작.sh').write_text('#!/bin/bash\nprintf started >> '+str(self.started)+'\n')
        self.hashes()
        binary=self.root/'bin';binary.mkdir()
        (binary/'hostname').write_text('#!/bin/bash\necho instance-207\n')
        (binary/'condor_q').write_text('#!/bin/bash\nprintf queried >> '+str(self.queued)+'\n')
        for name in ['hostname','condor_q']:(binary/name).chmod(0o755)
        self.env=dict(os.environ,PATH=str(binary)+':/usr/bin:/bin')

    def hashes(self):
        names=['prefetch10.py','worker.sh','207_시작.sh','install.sh','README.md']
        (self.src/'SHA256SUMS').write_text(''.join(hashlib.sha256((self.src/n).read_bytes()).hexdigest()+'  '+n+'\n' for n in names))

    def run_install(self):
        return subprocess.run(['bash',str(self.src/'install.sh')],env=self.env,text=True,capture_output=True)

    def test_install_verifies_and_starts(self):
        result=self.run_install()
        self.assertEqual(result.returncode,0,result.stderr)
        self.assertEqual(self.started.read_text(),'started')
        self.assertEqual((self.dst/'prefetch10.py').read_bytes(),(self.src/'prefetch10.py').read_bytes())

    def test_changed_existing_file_is_preserved(self):
        self.dst.mkdir(parents=True)
        target=self.dst/'prefetch10.py';target.write_text('user code\n')
        self.assertNotEqual(self.run_install().returncode,0)
        self.assertEqual(target.read_text(),'user code\n')
        self.assertFalse(self.started.exists())

    def test_bad_checksum_never_installs(self):
        (self.src/'prefetch10.py').write_text('corrupt\n')
        self.assertNotEqual(self.run_install().returncode,0)
        self.assertFalse(self.dst.exists())
        self.assertFalse(self.started.exists())

    def test_existing_receipt_only_checks_queue(self):
        self.ops.mkdir();(self.ops/'submission.json').write_text('{"status":"submitted"}\n')
        result=self.run_install()
        self.assertEqual(result.returncode,0,result.stderr)
        self.assertTrue(self.queued.exists())
        self.assertFalse(self.started.exists())
        self.assertFalse(self.dst.exists())

    def test_reinstall_same_files_does_not_overwrite_them(self):
        self.assertEqual(self.run_install().returncode,0)
        target=self.dst/'prefetch10.py';before=target.stat().st_mtime_ns
        self.assertEqual(self.run_install().returncode,0)
        self.assertEqual(before,target.stat().st_mtime_ns)


if __name__=='__main__':unittest.main()
