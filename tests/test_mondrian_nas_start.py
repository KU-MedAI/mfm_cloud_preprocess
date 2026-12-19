"""NAS 자동 수신 시작의 중복 방지·잠금·버전 확인을 실제 셸로 검증한다."""
from pathlib import Path
import fcntl
import json
import os
import signal
import subprocess
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]


class NasStartTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name);self.nas=self.root/'nas';self.nas.mkdir()
        data=self.nas/'mfm_data';data.mkdir()
        self.source=data/'_transfer_lists/261126_autopull';self.source.mkdir(parents=True)
        self.receiver=data/'_transfer_lists/mondrian_261218'
        self.destination=data/'_mondrian_trial10/final_pileup'
        self.key=self.root/'test_key';self.key.write_text('fixture only\n')
        self.args=self.root/'args.json'
        # 외부 NAS/SSH만 셸 함수로 대체하고 시작기/잠금/백그라운드 기동은 실제 실행한다.
        self.prefix='hostname(){ echo korea-1; }; mountpoint(){ return 0; }; findmnt(){ echo nfs4; }; ssh(){ return 0; }; '
        original=(ROOT/'tools/mondrian_trial10/start_nas_receiver.sh').read_text()
        content=original.replace('/NFS_DATA3',str(self.nas)).replace('$HOME/.ssh/mondrian_207',str(self.key))
        content=content.replace('python3',sys.executable)
        self.script=self.root/'start.sh';self.script.write_text(content)
        self.helper=self.source/'pull_completed.py'
        helper=('import sys,time,json,fcntl\nfrom pathlib import Path\n'
          'if "--help" in sys.argv:\n print("--additional-source-config --receive-jobs rsync_copy_v1");sys.exit(0)\n'
          'destination=Path(sys.argv[sys.argv.index("--destination")+1])\n'
          'lock=(destination/".nas_pull.lock").open("a+")\nfcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)\n'
          f'Path({str(self.args)!r}).write_text(json.dumps(sys.argv))\n'
          'print("자동 수신 시작 시험",flush=True)\ntime.sleep(20)\n')
        self.helper.write_text(helper)
        (self.source/'nas_verification.py').write_text('# test fixture\n')

    def run_start(self):
        return subprocess.run(['bash','-c',self.prefix+'source "$1"','test-nas-start',str(self.script)],
                              text=True,capture_output=True,timeout=10)

    def cleanup_child(self):
        pidfile=self.receiver/'receiver.pid'
        if pidfile.exists():
            try:os.kill(int(pidfile.read_text()),signal.SIGTERM)
            except ProcessLookupError:pass

    def test_starts_ten_max_and_repeated_start_keeps_the_same_receiver(self):
        self.addCleanup(self.cleanup_child)
        result=self.run_start();self.assertEqual(result.returncode,0,result.stderr)
        args=json.loads(self.args.read_text())
        self.assertEqual(args[args.index('--batch-size')+1],'10')
        self.assertEqual(args[args.index('--receive-jobs')+1],'10')
        self.assertEqual(args[args.index('--verification')+1],'rsync_copy_v1')
        self.assertIn('--remove-source',args)
        self.assertIn('--additional-source-config',args)
        pid=(self.receiver/'receiver.pid').read_text()
        repeat=self.run_start();self.assertEqual(repeat.returncode,0,repeat.stderr)
        self.assertEqual((self.receiver/'receiver.pid').read_text(),pid)
        self.assertIn('기존 몬드리안 수신기',repeat.stdout)

    def test_existing_destination_lock_prevents_any_receiver(self):
        self.destination.mkdir(parents=True)
        with (self.destination/'.nas_pull.lock').open('a+') as lease:
            fcntl.flock(lease,fcntl.LOCK_EX|fcntl.LOCK_NB)
            result=self.run_start()
        self.assertNotEqual(result.returncode,0)
        self.assertFalse(self.args.exists())
        self.assertFalse((self.receiver/'receiver.pid').exists())

    def test_unsupported_existing_tools_are_not_started(self):
        self.helper.write_text('print("legacy help")\n')
        result=self.run_start()
        self.assertNotEqual(result.returncode,0)
        self.assertIn('지원하지 않습니다',result.stderr)
        self.assertFalse((self.receiver/'receiver.pid').exists())


if __name__=='__main__':unittest.main()
