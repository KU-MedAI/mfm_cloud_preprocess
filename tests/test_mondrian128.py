"""128GB 단일VM의 CPU·RAM 계획을 실제 작은 입력과 별도로 검사한다."""
import os
from pathlib import Path
import tempfile
import threading
import time
import unittest
from unittest.mock import patch
from tools.configure_mondrian import build
from handoff import condor,condor_runtime as runtime
from integrate_wgs_rna.haplotag_resources import chromosome_plan
from integrate_wgs_rna.haplotag_parallel import ChromosomeBudget

class Mondrian128Tests(unittest.TestCase):
    def test_node32_is_distinct_from_sample24_or26_and_one_memory_margin(self):
        with tempfile.TemporaryDirectory() as t:
            c=build(str(Path(t)/'shared'),str(Path(t)/'local'),'/opt/jj_mfm/bin/python',confirm_shared=True,confirm_slot=True)
            job=dict(RequestCpus=32,RequestMemory=120000,ClusterId=1,ProcId=0);machine=dict(Cpus=32,Memory=122070)
            for kind,cpus in [('short_read',24),('long_read',26)]:
                with self.subTest(kind=kind),patch('handoff.condor_runtime.cgroup_limits',return_value=(None,None,None)):
                    result=runtime.allocated_config(c,job,machine,affinity=32,memory_bytes=128000000000,row={'read_type':kind})
                self.assertEqual(result['sample_cpus'],cpus)
                self.assertEqual(result['_condor_allocation']['slot_allocated_cpus'],32)
                self.assertEqual(result['memory_limit_bytes'],120000*1024**2)
                with patch.dict(os.environ,{'MFM_RAM_LIMIT_BYTES':str(result['memory_limit_bytes']),'MFM_HAPLOTAG_WORKER_MEMORY_BYTES':str(32*1024**3),'MFM_HAPLOTAG_MAX_JOBS':'auto'},clear=True):
                    plan=chromosome_plan(cpus,22)
                self.assertEqual(plan['jobs'],3)
                self.assertLessEqual(plan['jobs']*32*1024**3+4*1024**3,result['_condor_allocation']['memory_budget_bytes'])
            sub=condor._submit_text('/tmp/launch','sample',condor.options(c),'/tmp/log','S',0)
            self.assertIn('request_cpus = 32',sub)
            self.assertIn('request_memory = 120000MB',sub)

    def test_weighted_memory_never_exceeds_capacity_and_oversized_chrom_fails(self):
        env={'MFM_RAM_LIMIT_BYTES':'128000000000','MFM_HAPLOTAG_MEMORY_PER_RECORD_BYTES':'320','MFM_HAPLOTAG_WORKER_MEMORY_BYTES':str(32*1024**3),'MFM_HAPLOTAG_MAX_JOBS':'auto'}
        with patch.dict(os.environ,env,clear=True):
            plan=chromosome_plan(24,3,{'chr1':100000000,'chr2':100000000,'chr3':100000000})
            with self.assertRaises(MemoryError):chromosome_plan(24,1,{'chr1':500000000})
        limit=plan['memory_capacity_bytes'];budget=ChromosomeBudget(24,3,24,limit);seen=[]
        def worker(n):
            cost=plan['chromosome_memory_bytes'][n];budget.acquire(cost)
            seen.append(budget.active_memory);time.sleep(.02);budget.release(cost)
        threads=[threading.Thread(target=worker,args=(n,)) for n in plan['chromosome_memory_bytes']]
        with patch.dict(os.environ,{},clear=True):
            for t in threads:t.start()
            for t in threads:t.join(3);self.assertFalse(t.is_alive())
        self.assertLessEqual(max(seen),limit)

class MondrianCopyLifecycleTests(unittest.TestCase):
    def test_copy_receipt_preserves_catalog_after_shared_payload_removed(self):
        import shutil
        from test_mondrian import MondrianTests,save
        from handoff import nas_transfer as nas,archive_receipt
        from tools.package_paths import receipt
        fixture=MondrianTests('test_entire_local_compute_publish_cleanup_then_nas_commit')
        fixture.setUp()
        try:
            fixture.successful_run()
            b=nas.prepare(fixture.c,[fixture.row],fixture.base/'nas/final_pileup',batch_size=1,verification='rsync_copy_v1')
            item=b['samples'][0];dst=Path(item['destination']);dst.parent.mkdir(parents=True);shutil.copytree(fixture.target(),dst)
            records=fixture.base/'nas/final_pileup/_transfer_records'/b['batch_id'];records.mkdir(parents=True)
            shutil.copy2(item['inventory_path'],records/'S1.files.jsonl')
            proof={k:item[k] for k in ('sample','destination','inventory_sha256','file_count','total_bytes')}
            proof.update(batch_id=b['batch_id'],token=b['token'],verification='rsync_copy_v1',copy_confirmed=True,rsync_exit_code=0,copied_at=1)
            save(records/'S1.copied.json',proof)
            done=nas.commit(fixture.c,[fixture.row],proof,True)
            self.assertEqual(done['status'],'archived')
            self.assertFalse((fixture.target()/'compact').exists())
            self.assertTrue((dst/'compact').is_dir())
            self.assertIsNotNone(receipt(dst))
            self.assertTrue(nas.catalog_snapshot(dst,'P')['training_eligible'])
            self.assertEqual(archive_receipt.read(fixture.target())['verification'],'rsync_copy_v1')
        finally:fixture.doCleanups()
