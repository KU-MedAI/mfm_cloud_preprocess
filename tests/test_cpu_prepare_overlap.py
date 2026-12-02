"""동일 BAM/FASTQ/CRAM·고정 CPU·실패/재개의 CPU 준비 중첩을 검사함."""
from pathlib import Path
from dataclasses import replace
from unittest.mock import patch
import json
import os
import random
import shutil
import signal
import subprocess
import sys
import tempfile
import unittest

import pysam
import test_prepared_cache as fixture
from integrate_wgs_rna import personal_realign as personal
from integrate_wgs_rna.prepare_alignment import bwa_mem2_index_ready_hint
from integrate_wgs_rna.realign import gpu_prepare_overlap as module
from integrate_wgs_rna.realign.phases import RealignPhases, _atomic, index_memory
from integrate_wgs_rna.sample_cpu import process_start
from integrate_wgs_rna.memory_policy import GIB

ROOT=Path(__file__).resolve().parents[1]


class CpuOverlapTests(unittest.TestCase):
    def setUp(self):
        self.fixture=fixture.PreparedCacheTests();self.fixture.setUp();self.addCleanup(self.fixture.doCleanups)
        self.root=self.fixture.root
        self.binary=shutil.which('bwa-mem2')
        if not self.binary:self.skipTest('실제 BWA-MEM2 필요함')
        before=os.sched_getaffinity(0)
        if len(before)<16:self.skipTest('실제 고정16CPU affinity 검사임')
        self.ids=sorted(before)[:16]
        self.addCleanup(os.sched_setaffinity,0,before);os.sched_setaffinity(0,self.ids)
        self.cfg=replace(self.fixture.config,route_jobs=16,bwa_mem2_bin=self.binary,
                         samtools_bin=shutil.which('samtools'))
        self.work=self.root/'overlap';self.work.mkdir()
        self.realigned=self.root/'realigned';self.logs=self.root/'logs';self.logs.mkdir()
        self.haps={h:self.root/f'HAP{h}' for h in [1,2]}
        sequence=''.join(random.Random(17).choices('ACGT',k=2000))
        for h,d in self.haps.items():
            d.mkdir();(d/'chr1.fa').write_text('>chr1\n'+sequence+'\n')
            pysam.faidx(str(d/'chr1.fa'))
            (d/'chr1.chain').write_text('chain 0 chr1 2000 + 0 2000 chr1 2000 + 0 2000 1\n2000\n')
        self.pool=self.root/'pool';(self.pool/'leases').mkdir(parents=True);(self.pool/'waiters').mkdir()
        _atomic(self.pool/'leases/sample_A.json',dict(sample_cpu_owner=True,sample='S',
            fixed_sample_token='A',cpus=16,cpu_ids=self.ids,memory_bytes=4*GIB,
            manager_pid=os.getpid(),manager_start=process_start(os.getpid())))
        self.lease=self.pool/'leases/own.json'
        _atomic(self.lease,dict(manager_pid=os.getpid(),manager_start=process_start(os.getpid()),
            child_pid=None,cpus=16,total_cpus=16,memory_bytes=4*GIB,branch='WGS',stage='10',
            fixed_sample_token='A',sample='S'))
        _atomic(self.pool/'policy.json',dict(cpu_pool_limit=16,memory_limit_bytes=64*GIB,cpu_backfill={'enabled':False}))
        self.env=patch.dict(os.environ,dict(MFM_CPU_POOL_LEASE_FILE=str(self.lease),MFM_CPU_BUDGET='16',
            MFM_CPU_POOL_GRANTED='16',MFM_RAM_LIMIT_BYTES=str(64*GIB),MFM_WGS_BACKEND='cpu',
            MFM_GPU_COMPARE_UNRESERVED='0',MFM_CPU_ALLOCATION_MODE='fixed_sample',MFM_FIXED_SAMPLE_TOKEN='A',
            MFM_CPU_POOL_DIR=str(self.pool),MFM_WGS_ALIGN_REQUESTED='auto',MFM_WGS_SORT_REQUESTED='auto',
            MFM_WGS_HAP_REQUESTED='auto',MFM_WGS_ROUTE_REQUESTED='auto',MFM_BWA_INDEX_HAP_JOBS='auto',
            WGS_AUTO_THREADS='1',PYTHONPATH=os.environ['PYTHONPATH']))
        self.env.start();self.addCleanup(self.env.stop)

    def prepare(self,metrics,phases=None):
        # KB fixture의 공간 하한만 우회하며 CPU/RAM/affinity는 실제 코드임.
        with patch.object(module,'_disk_fits',return_value=True):
            return module.prepare(self.cfg,'S',self.fixture.source,['chr1'],self.haps,self.realigned,
                self.work,self.logs,[1,2],phases or RealignPhases(),metrics,cpu_index=True)

    def fastq(self,path):
        return subprocess.check_output([self.cfg.samtools_bin,'fastq','-@','0','-T','HP,PS,XU,OD',
            '-0','/dev/null','-s','/dev/null','-n','-o','-',str(path)],stderr=subprocess.DEVNULL)

    def test_real_bam_fastq_and_index_match_and_warm_cache_keeps_serial_path(self):
        baseline=self.fixture.prepare(replace(self.cfg,route_jobs=2))
        phases=RealignPhases();metrics={};result=self.prepare(metrics,phases)
        self.assertEqual(metrics['status'],'pass')
        self.assertEqual(self.fastq(baseline.path),self.fastq(result.path))
        with pysam.AlignmentFile(str(baseline.path),'rb') as a,pysam.AlignmentFile(str(result.path),'rb') as b:
            self.assertEqual([r.to_string() for r in a],[r.to_string() for r in b])
        self.assertEqual(baseline.input_counts,result.input_counts)
        for key in baseline.stats:
            if key not in {'input_metrics_execution','prepared_cache','route_jobs'}:
                self.assertEqual(baseline.stats[key],result.stats[key],key)
        self.assertEqual(metrics['initial_reserved_cpus'],16)
        self.assertEqual(metrics['input_cpus'],13);self.assertEqual(metrics['index_cpus'],2)
        self.assertLessEqual(metrics['initial_reserved_memory_bytes'],64*GIB*9//10)
        groups=[set(x) for x in metrics['cpu_affinity_ids'].values()]
        self.assertEqual([len(x) for x in groups],[13,1,1])
        self.assertEqual(sum(map(len,groups)),len(set.union(*groups)))
        self.assertTrue(set.union(*groups)<set(self.ids))
        for h in (1,2):
            info=metrics['index_results'][f'index_{h}'];self.assertEqual(info['index']['status'],'created')
            self.assertGreater(info['execution']['actual_cpu_seconds'],0)
            self.assertTrue(bwa_mem2_index_ready_hint(self.realigned/f'HAP{h}/target.fa',self.work/'bwa_mem2_index'))
        row=json.loads(self.lease.read_text())
        self.assertEqual((row['cpus'],row['memory_bytes'],row['prepare_components']),(1,4*GIB,{}))
        warm={};self.assertIsNone(self.prepare(warm));self.assertEqual(warm['mode'],'indexes_already_cached')

    def test_explicit_unowned_and_other_platforms_keep_old_path(self):
        phase=RealignPhases();self.assertTrue(module.cpu_prepare_enabled(self.cfg,phase))
        for overrides in [dict(MFM_FIXED_SAMPLE_TOKEN=''),dict(MFM_CPU_ALLOCATION_MODE='dynamic'),
                          dict(MFM_WGS_ALIGN_REQUESTED='8'),dict(MFM_WGS_SORT_REQUESTED='3'),
                          dict(MFM_WGS_HAP_REQUESTED='1'),dict(MFM_WGS_ROUTE_REQUESTED='2'),
                          dict(MFM_BWA_INDEX_HAP_JOBS='1'),dict(WGS_AUTO_THREADS='0'),
                          dict(MFM_WGS_BACKEND='parabricks')]:
            with self.subTest(overrides=overrides),patch.dict(os.environ,overrides):
                self.assertFalse(module.cpu_prepare_enabled(self.cfg,phase))
        for platform in ('hifi','ont'):
            self.assertFalse(module.cpu_prepare_enabled(replace(self.cfg,platform=platform),phase))
        self.assertFalse(module.cpu_prepare_enabled(replace(self.cfg,read_routing_policy='hp_only'),phase))

    def test_memory_and_disk_shortage_do_not_start_workers(self):
        for h in (1,2):
            personal.build_target_fasta(self.cfg,self.haps[h],self.realigned/f'HAP{h}/target.fa',['chr1'],'chr1')
        phase=RealignPhases()
        with patch.object(phase,'ceiling',return_value=12*GIB),patch.object(module.subprocess,'Popen') as start:
            metrics={};result=self.prepare(metrics,phase)
        self.assertIsNone(result);start.assert_not_called();self.assertEqual(metrics['mode'],'budget_fallback')
        with patch.object(module,'_disk_fits',return_value=False),patch.object(module.subprocess,'Popen') as start:
            metrics={};result=module.prepare(self.cfg,'S',self.fixture.source,['chr1'],self.haps,
                self.realigned,self.work,self.logs,[1,2],RealignPhases(),metrics,cpu_index=True)
        self.assertIsNone(result);start.assert_not_called();self.assertEqual(metrics['mode'],'disk_fallback')
        self.assertEqual(json.loads(self.lease.read_text())['cpus'],1)

    def test_other_sample_ram_uses_serial_fallback(self):
        for h in (1,2):
            personal.build_target_fasta(self.cfg,self.haps[h],self.realigned/f'HAP{h}/target.fa',['chr1'],'chr1')
        _atomic(self.pool/'leases/other.json',dict(manager_pid=os.getppid(),cpus=1,total_cpus=16,memory_bytes=30*GIB))
        metrics={}
        with patch.object(module.subprocess,'Popen') as start:result=self.prepare(metrics)
        self.assertIsNone(result);start.assert_not_called();self.assertEqual(metrics['mode'],'memory_fallback')

    def test_failure_reaps_only_owned_groups_and_resume_succeeds(self):
        metrics={};phases=RealignPhases()
        with patch.object(self,'cfg',replace(self.cfg,bwa_mem2_bin='/bin/false')):
            with self.assertRaises(RuntimeError):self.prepare(metrics,phases)
        self.assertEqual(metrics['status'],'failed')
        for record in metrics['runs'].values():self.assertFalse(module._group_members(record['pid']))
        row=json.loads(self.lease.read_text());self.assertEqual((row['cpus'],row['memory_bytes']),(1,4*GIB))
        self.assertFalse(list((self.work/'bwa_mem2_index').glob('*/complete.json')))
        resumed={};self.assertIsNotNone(self.prepare(resumed));self.assertEqual(resumed['status'],'pass')

    def test_rss_and_address_space_use_original_index_formula(self):
        memory,address=index_memory({1:3_000_000_000,2:2_900_000_000})
        self.assertEqual(memory,(3_000_000_000*28+2*GIB)*12//10)
        self.assertEqual(address,(3_000_000_000*40+2*GIB)*11//10)
        self.assertGreater(address,memory)

    def test_full_two_hap_cram_matches_original_serial_preparation(self):
        observed=[]
        for overlap in (False,True):
            cfg=replace(self.cfg,output_root=self.root/('full'+str(int(overlap))),alignment=self.fixture.source,
                reference_fasta=self.haps[1]/'chr1.fa',hap1_fasta_dir=self.haps[1],hap2_fasta_dir=self.haps[2],
                min_mapped_frac=0.5,hap_jobs=2)
            with patch.object(module,'cpu_prepare_enabled',return_value=overlap),patch.object(module,'_disk_fits',return_value=True):
                result=personal.run_personal_realign_generation(cfg)
            self.assertEqual(result['ok_count'],1,result)
            root=cfg.output_root/'S';timing=json.loads((root/'qc/S.stage11_timing.json').read_text())
            if overlap:
                self.assertEqual(timing['cpu_prepare_overlap']['status'],'pass')
                self.assertTrue(all(r['index_status']=='created' for r in timing['bwa_index_execution']))
            else:self.assertNotIn('cpu_prepare_overlap',timing)
            sides=[]
            for hap in (1,2):
                folder=root/f'realigned/HAP{hap}'
                with pysam.AlignmentFile(str(folder/f'S.personal.HAP{hap}.cram'),'rc',
                        reference_filename=str(folder/'target.fa')) as align:
                    sides.append([read.to_string() for read in align])
                info=json.loads((folder/'S.realign.json').read_text())
                self.assertEqual(info['records']['duplicate_primary'],2)
                self.assertEqual(info['records']['od_tag_primary'],0)
            observed.append(sides)
        self.assertEqual(observed[0],observed[1])

    def test_sigterm_reaps_children_releases_budget_and_restores_handlers(self):
        previous={s:signal.getsignal(s) for s in (signal.SIGINT,signal.SIGTERM)}
        commit=module.commit_components
        def stop_after_completion(phases,components,**kwargs):
            result=commit(phases,components,**kwargs)
            if 0<len(components)<3:os.kill(os.getpid(),signal.SIGTERM)
            return result
        metrics={}
        with patch.object(module,'commit_components',side_effect=stop_after_completion),patch.object(module,'stop_group',wraps=module.stop_group) as stopped:
            with self.assertRaises(InterruptedError):self.prepare(metrics)
        self.assertEqual(metrics['status'],'failed')
        self.assertEqual(json.loads(self.lease.read_text())['cpus'],1)
        for call in stopped.call_args_list:self.assertFalse(module._group_members(call.args[0]))
        for sig,handler in previous.items():self.assertEqual(signal.getsignal(sig),handler)

    def test_signal_during_spawn_registers_child_before_cleanup(self):
        spawn=module.subprocess.Popen;started=[];metrics={}
        def interrupt_at_spawn(*args,**kwargs):
            child=spawn(*args,**kwargs)
            if kwargs.get('start_new_session'):
                started.append(child.pid)
                if len(started)==3:os.kill(os.getpid(),signal.SIGTERM)
            return child
        with patch.object(module.subprocess,'Popen',side_effect=interrupt_at_spawn):
            with self.assertRaises(InterruptedError):self.prepare(metrics)
        self.assertEqual(len(started),3)
        self.assertTrue(all(not module._group_members(pid) for pid in started))
        self.assertEqual(json.loads(self.lease.read_text())['cpus'],1)


class PlanningTests(unittest.TestCase):
    def test_index_rss_and_virtual_memory_match_original_formula(self):
        reserved,address=index_memory({1:3_000_000_000,2:2_900_000_000})
        self.assertEqual(reserved,(3_000_000_000*28+2*GIB)*12//10)
        self.assertEqual(address,(3_000_000_000*40+2*GIB)*11//10)
        self.assertGreater(address,reserved)

    def test_worker_environment_cannot_reuse_parent_lease(self):
        with patch.dict(os.environ,{'MFM_CPU_POOL_LEASE_FILE':'parent','MFM_GPU_LOCAL_LEASE_FILE':'parent'}):
            env=module.child_environment(13,26*GIB)
        self.assertNotIn('MFM_CPU_POOL_LEASE_FILE',env)
        self.assertNotIn('MFM_GPU_LOCAL_LEASE_FILE',env)
        self.assertEqual(env['MFM_CPU_BUDGET'],'13')
        self.assertEqual(int(env['MFM_RAM_LIMIT_BYTES'])*9//10,26*GIB-1)


if __name__=='__main__':unittest.main()
