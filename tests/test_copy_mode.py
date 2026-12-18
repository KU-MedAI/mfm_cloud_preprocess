"""실제 rsync 복사와 실패/재시도·기존 SHA 계약의 구분을 검사한다."""
import copy
import json
import os
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from test_nas_transfer import NasTransferTests
from handoff import cli,nas_transfer as transfer,archive_receipt,nas_verification
from test_nas_transfer import receiver,ROOT

class CopyModeTests(unittest.TestCase):
    setUp=NasTransferTests.setUp
    sample=NasTransferTests.sample
    prepare=NasTransferTests.prepare

    def batch(self):
        self.config['nas_verification']='rsync_copy_v1'
        transfer.save(self.state/'effective_config.json',self.config)
        return self.prepare(batch_size=1,verification='rsync_copy_v1')

    def receipt(self,b):
        r=NasTransferTests.receipt(self,b)
        r.update(verification='rsync_copy_v1',copy_confirmed=True,rsync_exit_code=0,copied_at=1)
        return r

    def test_new_receiver_requests_explicit_copy_mode(self):
        self.config.pop('nas_verification')
        b=self.prepare(batch_size=1,verification='rsync_copy_v1')
        self.assertEqual(b['verification'],'rsync_copy_v1')

    def test_same_size_source_rewrite_even_restored_mtime_blocks_delete(self):
        b=self.batch();p=self.sample('S1')/'compact/fake/chr1/0';before=p.stat()
        p.write_bytes(b'TGCA');os.utime(p,ns=(before.st_atime_ns,before.st_mtime_ns))
        with self.assertRaisesRegex(ValueError,'변경'):
            transfer.commit(self.config,self.rows,self.receipt(b),True)
        self.assertTrue(p.exists())

    def test_copy_commit_does_not_rehash_payload_or_claim_SHA(self):
        b=self.batch();original=archive_receipt.digest
        def no_payload(p):
            if '/compact/' in str(p) or '/rna_personal/' in str(p):raise AssertionError('본문 재해시')
            return original(p)
        with patch.object(archive_receipt,'digest',side_effect=no_payload),patch.object(transfer,'verify_source',side_effect=AssertionError('전수 SHA 호출')):
            transfer.commit(self.config,self.rows,self.receipt(b),True)
        proof=archive_receipt.read(self.sample('S1'))
        self.assertEqual(proof['verification'],'rsync_copy_v1')
        self.assertIsNone(proof['verified_at'])
        self.assertFalse((self.sample('S1')/'compact').exists())
        self.assertTrue(cli.processing_complete(self.sample('S1'),'S1','rna'))
        transfer.commit(self.config,self.rows,self.receipt(b),True)

    def test_failed_copy_or_fake_SHA_never_deletes(self):
        b=self.batch()
        for change in [{'rsync_exit_code':23},{'copy_confirmed':False},{'verification':'sha256_all_files'}]:
            with self.subTest(change=change),self.assertRaises(ValueError):
                transfer.commit(self.config,self.rows,{**self.receipt(b),**change},True)
            self.assertTrue((self.sample('S1')/'compact').exists())

    def test_existing_batch_without_mode_still_requires_full_SHA(self):
        b=self.prepare(batch_size=1);b.pop('verification');transfer.save(transfer.batch_path(self.config,b['batch_id']),b)
        with self.assertRaises(ValueError):transfer.commit(self.config,self.rows,self.receipt(b),True)
        transfer.commit(self.config,self.rows,NasTransferTests.receipt(self,b),True)
        self.assertEqual(archive_receipt.read(self.sample('S1'))['verification'],'sha256_all_files')

    def test_real_rsync_copy_proof_before_source_delete_and_retry(self):
        b=self.batch();self.nas.mkdir()
        ssh=self.base/'fake_ssh.py';ssh.write_text("import os,sys\nos.execv('/bin/sh',['sh','-c',' '.join(sys.argv[2:])])\n")
        args=SimpleNamespace(destination=str(self.nas),source='local-test',ssh=[sys.executable,str(ssh)],source_code=str(ROOT),source_config=str(self.state/'effective_config.json'),source_python=sys.executable,remove_source=True,watch=True)
        with patch.object(receiver,'verify',side_effect=AssertionError('NAS 전체 SHA 호출')):
            receiver.receive(args,b)
        final=Path(b['samples'][0]['destination'])
        self.assertEqual((final/'compact/fake/chr1/0').read_bytes(),b'ACGT')
        self.assertFalse((self.sample('S1')/'compact').exists())
        proof=next((self.nas/'_transfer_records').rglob('*.copied.json'))
        self.assertEqual(json.loads(proof.read_text())['verification'],'rsync_copy_v1')
        receiver.receive(args,self.prepare(batch_id=b['batch_id']))

    def test_missing_copy_file_or_symlink_rejected(self):
        b=self.batch();item=b['samples'][0];root=self.sample('S1');p=root/'compact/fake/chr1/0'
        p.unlink()
        with self.assertRaises(ValueError):nas_verification.verify_copy(root,item['inventory_path'],item,source_snapshot=True)
        p.symlink_to('/etc/hosts')
        with self.assertRaises(ValueError):nas_verification.verify_copy(root,item['inventory_path'],item,source_snapshot=True)

    def test_old_receiver_without_negotiation_stays_SHA(self):
        self.config['nas_verification']='rsync_copy_v1'
        b=self.prepare(batch_size=1)
        self.assertEqual(b['verification'],'sha256_all_files')

    def test_existing_prepared_SHA_batch_is_not_downgraded(self):
        b=self.prepare(batch_size=1)
        again=self.prepare(batch_size=1,verification='rsync_copy_v1')
        self.assertEqual(again['batch_id'],b['batch_id'])
        self.assertEqual(again['verification'],'sha256_all_files')

    def test_partial_source_cleanup_can_resume_without_rehash(self):
        b=self.batch();remove=transfer.shutil.rmtree
        def stop_after_first(path):
            if path.name=='rna_personal':raise OSError('의도적 삭제 중단')
            return remove(path)
        with patch.object(transfer.shutil,'rmtree',side_effect=stop_after_first),self.assertRaises(OSError):
            transfer.commit(self.config,self.rows,self.receipt(b),True)
        self.assertEqual(archive_receipt.read(self.sample('S1'))['status'],'nas_copied')
        transfer.commit(self.config,self.rows,self.receipt(b),True)
        self.assertEqual(archive_receipt.read(self.sample('S1'))['status'],'archived')

    def test_copy_prepare_does_not_read_payload_for_SHA(self):
        original=archive_receipt.digest
        def no_payload(p):
            if '/compact/' in str(p) or '/rna_personal/' in str(p):raise AssertionError('준비 중 본문 SHA')
            return original(p)
        with patch.object(archive_receipt,'digest',side_effect=no_payload):b=self.batch()
        entries=[json.loads(line) for line in Path(b['samples'][0]['inventory_path']).read_text().splitlines()]
        self.assertTrue(all(x['sha256'] is None for x in entries if x['path'].startswith(('compact/','rna_personal/'))))
        self.assertTrue(all(len(x['sha256'])==64 for x in entries if x['path'].startswith(('qc/','metadata/'))))
