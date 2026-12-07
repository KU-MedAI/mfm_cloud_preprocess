"""고정 소유 CPU를 검증한 HAP 겹침과 RAM/명시 설정의 보존을 검사함."""
from pathlib import Path
from dataclasses import replace
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'src')]
from integrate_wgs_rna.memory_policy import GIB
from integrate_wgs_rna.sample_cpu import process_start
from integrate_wgs_rna.realign.align_resources import alignment_plan
from integrate_wgs_rna.realign.config import PersonalRealignConfig
from integrate_wgs_rna.realign.hap_resources import HaplotypeResources
from integrate_wgs_rna.realign.phases import RealignPhases, _atomic
from integrate_wgs_rna.realign.stream_resources import mapper_finished


class FixedRealignCpuTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        (self.root / 'leases').mkdir()
        (self.root / 'waiters').mkdir()
        self.ids = list(range(16))
        self.owner = self.root / 'leases/sample_A.json'
        _atomic(self.owner, dict(sample='S', sample_cpu_owner=True, fixed_sample_token='A',
            cpus=16, cpu_ids=self.ids, memory_bytes=4*GIB, pool_dir=str(self.root),
            manager_pid=os.getpid(), manager_start=process_start(os.getpid())))
        self.env = dict(MFM_RESOURCE_RESERVATIONS='1', MFM_CPU_ALLOCATION_MODE='fixed_sample', MFM_FIXED_SAMPLE_TOKEN='A',
            MFM_CPU_POOL_DIR=str(self.root), MFM_CPU_BUDGET='16', MFM_RAM_LIMIT_BYTES=str(512*GIB),
            MFM_WGS_ALIGN_REQUESTED='auto', MFM_WGS_SORT_REQUESTED='auto', MFM_WGS_HAP_REQUESTED='auto')
        self.config = PersonalRealignConfig(cohort='T', output_root=self.root, sample_list=None,
            samples=['S'], chroms=['chr1'], sequence_variant_policy='snv_indel',
            dataset_role='pre_training', platform='hifi', threads=2, sort_threads=1,
            hap_jobs=2, sort_mem='2G')
        self.lengths = {1: 3_000_000_000, 2: 3_000_000_000}
        mask = patch('os.sched_getaffinity', return_value=set(self.ids))
        mask.start(); self.addCleanup(mask.stop)

    def plan(self, env=None, ram=900*GIB, cpus=16, config=None, lengths=None):
        return alignment_plan(config or self.config, lengths or self.lengths,
                              cpus, ram, self.env if env is None else env)

    def test_owned_affinity_overlaps_two_haps_with_one_physical_budget(self):
        plan = self.plan()
        self.assertEqual((plan['hap_jobs'], plan['threads'], plan['sort_threads'],
                          plan['input_decode_threads']), (2, 8, 1, 1))
        self.assertEqual(plan['reserved_cpus'], 16)
        self.assertEqual(plan['logical_pipeline_cpus'], 30)
        self.assertEqual(plan['cpu_affinity_ids'], self.ids)
        self.assertEqual(plan['memory_model']['active_haps'], 2)
        self.assertEqual(plan['memory_model']['reference_index_bytes'], 96_000_000_000)

    def test_missing_dead_or_unpinned_owner_uses_strict_thread_budget(self):
        for overrides in [dict(MFM_CPU_ALLOCATION_MODE='dynamic'), dict(MFM_FIXED_SAMPLE_TOKEN=''),
                          dict(MFM_FIXED_SAMPLE_TOKEN='missing')]:
            plan = self.plan(dict(self.env, **overrides))
            self.assertEqual(plan['hap_jobs'], 1)
            self.assertNotIn('cpu_execution_policy', plan)
        with patch('os.sched_getaffinity', return_value=set(range(32))):
            self.assertEqual(self.plan()['hap_jobs'], 1)
        with patch('os.sched_getaffinity', return_value=set(range(8))):
            self.assertEqual(self.plan()['hap_jobs'], 1)
        row=json.loads(self.owner.read_text()); row['manager_start'] = -1; _atomic(self.owner,row)
        self.assertEqual(self.plan()['hap_jobs'], 1)

    def test_explicit_settings_other_platforms_and_budgets_keep_existing_policy(self):
        cases = [dict(WGS_AUTO_THREADS='0'), dict(MFM_WGS_ALIGN_REQUESTED='6'),
                 dict(MFM_WGS_SORT_REQUESTED='2'), dict(MFM_WGS_HAP_REQUESTED='1'),
                 dict(MFM_HAP_PARALLEL_ALLOWED='0'), dict(MFM_WGS_CPU_BALANCE='mapping'),
                 dict(MFM_WGS_CPU_BALANCE='legacy'),
                 dict(MFM_MINIMAP_DECODE_THREADS='0'), dict(MFM_WGS_BACKEND='parabricks')]
        for overrides in cases:
            plan = self.plan(dict(self.env, **overrides))
            self.assertTrue(plan is None or 'cpu_execution_policy' not in plan, overrides)
        for platform in ['ont']:
            plan = self.plan(config=replace(self.config, platform=platform))
            self.assertTrue(plan is None or 'cpu_execution_policy' not in plan)
        for cpus in [8, 12, 32, 68]:
            plan = self.plan(cpus=cpus)
            self.assertTrue(plan is None or 'cpu_execution_policy' not in plan)
        self.assertEqual(self.plan(lengths={1:3_000_000_000})['hap_jobs'],1)

    def test_illumina_fixed_affinity_uses_eight_mapper_threads_and_same_batch(self):
        config = replace(self.config, platform='illumina')
        plan = self.plan(config=config)
        self.assertEqual((plan['hap_jobs'], plan['threads'], plan['sort_threads'],
                          plan['input_decode_threads']), (2, 8, 3, 0))
        self.assertEqual(plan['reserved_cpus'], 16)
        self.assertEqual(plan['logical_pipeline_cpus'], 34)
        self.assertEqual(plan['fastq_threads'], 2)
        self.assertEqual(plan['fastq_native_thread_limit'], 4)
        self.assertEqual(plan['memory_model']['fastq_extra_threads'], 3)
        self.assertEqual(plan['bwa_batch_bases'], 40_000_000)
        self.assertEqual(plan['memory_model']['sort_buffers_bytes'], 12*GIB)
        old = self.plan(dict(self.env, MFM_WGS_CPU_BALANCE='legacy'), config=config)
        self.assertEqual(old['threads'], 4)
        self.assertEqual(old['fastq_threads'], 0)
        self.assertEqual(plan['bwa_batch_bases'], old['threads'] * 10_000_000)
        # 큰 메모리 요청이 실제 CPU 예산 증가를 뜻하지 않음.
        self.assertGreaterEqual(plan['reserved_memory_bytes'], old['reserved_memory_bytes'])
        fallback = self.plan(config=config, ram=old['reserved_memory_bytes'])
        self.assertEqual((fallback['hap_jobs'], fallback['threads']), (2, 4))
        self.assertNotIn('bwa_batch_bases', fallback)
        minimap = self.plan(config=replace(config, illumina_aligner='minimap2'))
        self.assertNotIn('cpu_execution_policy', minimap)
        self.assertEqual(minimap['fastq_threads'], 0)

    def test_illumina_fastq_decoder_keeps_manual_and_unowned_cpu_plans_unchanged(self):
        config = replace(self.config, platform='illumina')
        for overrides in [{'MFM_WGS_ALIGN_REQUESTED':'6'}, {'MFM_WGS_SORT_REQUESTED':'1'},
                          {'MFM_WGS_HAP_REQUESTED':'1'}, {'MFM_FIXED_SAMPLE_TOKEN':''},
                          {'MFM_WGS_BACKEND':'parabricks'}]:
            with self.subTest(overrides=overrides):
                plan = self.plan(dict(self.env, **overrides), config=config)
                self.assertTrue(plan is None or plan['fastq_threads']==0)
        for cpus in [8,12,32,68]:
            plan = self.plan(config=config, cpus=cpus)
            self.assertTrue(plan is None or plan['fastq_threads']==0)

    @unittest.skipUnless(shutil.which('bwa-mem2') and shutil.which('samtools'), 'BWA-MEM2/samtools 필요')
    def test_parallel_fastq_keeps_full_bwa_alignment_cram_and_tags(self):
        import pysam
        from integrate_wgs_rna import personal_realign as module
        from integrate_wgs_rna.realign.config import PreparedPairedInput
        from test_stage22_bwa import make_record
        rng = random.Random(17)
        sequence = ''.join(rng.choice('ACGT') for _ in range(3000))
        reference = self.root/'target.fa'; reference.write_text('>chr1\n'+sequence+'\n')
        pysam.faidx(str(reference))
        source = self.root/'paired.bam'
        with pysam.AlignmentFile(str(source),'wb',header={'HD':{'VN':'1.6','SO':'unsorted'},
                'SQ':[{'SN':'chr1','LN':len(sequence)}]}) as output:
            for i in range(3):
                for flag,start,mate in [(99,100+i*500,300+i*500),(147,300+i*500,100+i*500)]:
                    read=make_record('p'+str(i),flag,start,mate,sequence[start:start+100])
                    if i==0:read.set_tag('OD',1,value_type='i')
                    if i==1:read.set_tag('XU',1,value_type='i')
                    output.write(read)
            output.write(make_record('singleton',73,2100,2100,sequence[2100:2200]))
        with (self.root/'index.log').open('wb') as log:
            index=module.ensure_bwa_mem2_index(reference,bwa_mem2=shutil.which('bwa-mem2'),
                                              index_root=self.root/'index',log=log)
        prepared=PreparedPairedInput(source,'all_to_both',{},name_collated=True)
        observed=[];counts=[]
        for threads in [0,2]:
            folder=self.root/('decode'+str(threads)); folder.mkdir()
            config=replace(self.config,platform='illumina',threads=8,sort_threads=3,
                           fastq_threads=threads,bwa_batch_bases=40_000_000,
                           samtools_bin=shutil.which('samtools'),bwa_mem2_bin=shutil.which('bwa-mem2'),sort_mem='64M')
            output=folder/'out.cram'
            script=module.write_illumina_paired_realign_script(config,'S',1,prepared,reference,output,folder,folder,index)
            self.assertIn('-K 40000000',script.read_text())
            self.assertIn('fastq -@ '+str(threads),script.read_text())
            env=dict(os.environ,MFM_CPU_POOL_LEASE_FILE='',MFM_DUP_RESTORE_ENGINE='auto')
            result=subprocess.run(['bash',str(script)],env=env,capture_output=True)
            self.assertEqual(result.returncode,0,result.stderr.decode())
            with pysam.AlignmentFile(str(output),'rc',reference_filename=str(reference)) as align:
                observed.append([read.to_string() for read in align])
            counts.append(json.loads((folder/'S.HAP1.duplicate_restore.json').read_text()))
        self.assertEqual(observed[0],observed[1]);self.assertEqual(counts[0],counts[1])
        self.assertEqual(len(observed[0]),6)
        self.assertEqual(counts[0]['duplicate_flags_restored'],2)
        self.assertTrue(all('\tOD:' not in line for line in observed[0]))

    def test_illumina_three_sort_threads_keep_ram_and_explicit_sort_policy(self):
        config = replace(self.config, platform='illumina', bwa_index_file_bytes=15*GIB,
                         output_qc_separate=True)
        plan = self.plan(config=config)
        self.assertEqual(plan['sort_threads'], 3)
        self.assertEqual(plan['memory_model']['sort_buffers_bytes'], 12*GIB)
        cap = plan['reserved_memory_bytes']-GIB
        limited = self.plan(config=config, ram=cap)
        self.assertIsNotNone(limited)
        self.assertLessEqual(limited['reserved_memory_bytes'], cap)
        self.assertEqual(limited['hap_jobs'], 2)
        explicit = self.plan(dict(self.env, MFM_WGS_SORT_REQUESTED='1'), config=config)
        self.assertEqual(explicit['sort_threads'], 1)
        self.assertNotIn('cpu_execution_policy', explicit)

    def test_three_sort_threads_release_only_finished_mapper_cpu(self):
        lease = self.root/'leases/stage.json'
        plan = self.plan(config=replace(self.config, platform='illumina'))
        _atomic(lease, dict(plan, cpus=16, memory_bytes=plan['reserved_memory_bytes'],
            realign_phase='align_restore_sort_qc', hap_resources={
                '1':dict(cpus=8,memory_bytes=plan['reserved_memory_bytes']//2),
                '2':dict(cpus=8,memory_bytes=plan['reserved_memory_bytes']//2)}))
        before = json.loads(lease.read_text())
        mapper_finished(1,3,lease)
        first = json.loads(lease.read_text())
        self.assertEqual(first['cpus'],13)
        self.assertEqual(first['hap_resources']['2'],before['hap_resources']['2'])
        self.assertEqual(first['memory_bytes'],before['memory_bytes'])
        mapper_finished(2,3,lease)
        after = json.loads(lease.read_text())
        self.assertEqual(after['cpus'],10)
        self.assertEqual(after['memory_bytes'],before['memory_bytes'])
        self.assertEqual(json.loads(self.owner.read_text())['cpus'],16)

    def test_illumina_overlap_requires_owner_and_automatic_requests(self):
        config = replace(self.config, platform='illumina')
        for overrides in [dict(MFM_CPU_ALLOCATION_MODE='dynamic'), dict(MFM_FIXED_SAMPLE_TOKEN='missing'),
                          dict(WGS_AUTO_THREADS='0'), dict(MFM_WGS_ALIGN_REQUESTED='6'),
                          dict(MFM_WGS_SORT_REQUESTED='2'), dict(MFM_WGS_HAP_REQUESTED='1'),
                          dict(MFM_WGS_CPU_BALANCE='legacy'), dict(MFM_WGS_BACKEND='parabricks')]:
            plan = self.plan(dict(self.env, **overrides), config=config)
            self.assertTrue(plan is None or 'cpu_execution_policy' not in plan, overrides)

    def test_illumina_generated_script_preserves_the_previous_batch_boundary(self):
        from integrate_wgs_rna.personal_realign import write_illumina_paired_realign_script
        from integrate_wgs_rna.realign.config import PreparedPairedInput
        config = replace(self.config, platform='illumina', threads=8, bwa_batch_bases=40_000_000)
        prepared = PreparedPairedInput(self.root/'source.bam', 'all_to_both', {}, name_collated=True)
        script = write_illumina_paired_realign_script(config, 'S', 1, prepared,
            self.root/'target.fa', self.root/'S.cram', self.root, self.root,
            {'index_prefix': str(self.root/'index')})
        self.assertIn('mem -p -Y -C -t 8 -K 40000000 ', script.read_text())
        config.bwa_batch_bases = 0
        script = write_illumina_paired_realign_script(config, 'S', 1, prepared,
            self.root/'target.fa', self.root/'S.cram', self.root, self.root,
            {'index_prefix': str(self.root/'index')})
        self.assertNotIn(' -K ', script.read_text())

    @unittest.skipUnless(shutil.which('bwa-mem2'), 'BWA-MEM2 실행 파일이 필요함')
    def test_actual_bwa_threads_preserve_pairs_and_tags_across_multiple_batches(self):
        import pysam
        rng = random.Random(2711)
        sequence = ''.join(rng.choice('ACGT') for _ in range(10000))
        ref = self.root/'ref.fa'; ref.write_text('>chr1\n'+sequence+'\n')
        reads = self.root/'reads.fq'
        rc = str.maketrans('ACGT', 'TGCA')
        with reads.open('w') as stream:
            for i in range(200):
                start = i*37; size = 350+i%11*10
                for mate, seq in enumerate([sequence[start:start+150],
                        sequence[start+size-150:start+size].translate(rc)[::-1]], 1):
                    stream.write(f'@r{i}/{mate}\tHP:i:{i%3}\tOD:i:{i%2}\n{seq}\n+\n'+ 'I'*150+'\n')
        subprocess.run([shutil.which('bwa-mem2'), 'index', str(ref)], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, check=True)
        results=[]
        for threads in [4, 8]:
            path = self.root/f'out{threads}.sam'
            with path.open('wb') as output:
                subprocess.run([shutil.which('bwa-mem2'),'mem','-p','-Y','-C','-t',str(threads),
                                '-K','6000',str(ref),str(reads)], stdout=output,
                               stderr=subprocess.DEVNULL,check=True)
            with pysam.AlignmentFile(str(path)) as alignments:
                results.append(sorted(read.to_string() for read in alignments))
        self.assertEqual(len(results[0]),400)
        self.assertEqual(results[0],results[1])

    def test_ram_shortage_falls_back_to_single_hap_before_launch(self):
        old = self.plan(dict(self.env, MFM_CPU_ALLOCATION_MODE='dynamic'))
        plan = self.plan(ram=old['reserved_memory_bytes'])
        self.assertEqual(plan['hap_jobs'], 1)
        self.assertLessEqual(plan['reserved_memory_bytes'],old['reserved_memory_bytes'])
        self.assertIsNone(self.plan(ram=8*GIB))

    def test_mapper_tail_and_hap_completion_preserve_sibling_memory_and_parent(self):
        lease=self.root/'leases/stage.json';plan=self.plan()
        _atomic(lease,dict(plan,cpus=16,total_cpus=16,memory_bytes=plan['reserved_memory_bytes'],
            fixed_sample_token='A',manager_pid=os.getpid(),realign_phase='align_restore_sort_qc'))
        env=dict(self.env,MFM_CPU_POOL_LEASE_FILE=str(lease))
        # CPU 장부의 가상 RAM을 작은 CI 호스트의 실제 RAM과 분리함. 도구는 실행하지 않음.
        with (patch.dict(os.environ,env,clear=True),
              patch('integrate_wgs_rna.pool_leases.cgroup_cpu_limit',return_value=None),
              patch('integrate_wgs_rna.realign.phases.RealignPhases.ceiling',return_value=450*GIB),
              patch('integrate_wgs_rna.realign.hap_resources.available_memory',return_value=450*GIB)):
            phase=RealignPhases();group=HaplotypeResources(phase,self.config,[1,2])
            before=json.loads(lease.read_text());sibling=before['hap_resources']['2'].copy()
            mapper_finished(1,1,lease)
            after=json.loads(lease.read_text())
            self.assertEqual(after['hap_resources']['2'],sibling)
            self.assertEqual(after['memory_bytes'],before['memory_bytes'])
            self.assertLessEqual(after['cpus'],16)
            group.controller(1).reserve('output_index',max_units=16,base_memory=4*GIB)
            self.assertLessEqual(json.loads(lease.read_text())['cpus'],16)
            group.release(1);group.release(2)
        self.assertEqual(json.loads(self.owner.read_text())['cpus'],16)
        self.assertEqual(json.loads(lease.read_text())['cpus'],1)


@unittest.skipUnless(shutil.which('bwa-mem2') and shutil.which('samtools'), 'BWA-MEM2와 samtools가 필요함')
class ActualFixedIllumina(unittest.TestCase):
    def test_full_paired_pipeline_keeps_reads_flags_and_tags(self):
        import pysam
        from integrate_wgs_rna.personal_realign import run_personal_realign_generation
        from integrate_wgs_rna.sample_cpu import sample_slot
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw);rng=random.Random(271127)
            sequence=''.join(rng.choice('ACGT') for _ in range(10000))
            ref=root/'ref.fa';ref.write_text('>chr1\n'+sequence+'\n');pysam.faidx(str(ref))
            source=root/'source.bam';unsorted=root/'unsorted.bam'
            header={'HD':{'VN':'1.6','SO':'unsorted'},'SQ':[{'SN':'chr1','LN':len(sequence)}],
                    'RG':[{'ID':'r','SM':'S','PL':'ILLUMINA'}]}
            with pysam.AlignmentFile(str(unsorted),'wb',header=header) as output:
                for i in range(20):
                    start=100+i*300;end=start+350
                    for mate,pos in enumerate([start,end]):
                        read=pysam.AlignedSegment(output.header);read.query_name=f'r{i}'
                        read.query_sequence=sequence[pos:pos+150];read.query_qualities=pysam.qualitystring_to_array('I'*150)
                        read.reference_id=read.next_reference_id=0;read.reference_start=pos
                        read.next_reference_start=end if mate==0 else start
                        read.template_length=500 if mate==0 else -500
                        read.flag=(99 if mate==0 else 147) | (0x400 if i%4==0 else 0)
                        read.mapping_quality=60;read.cigarstring='150M'
                        read.set_tag('HP',i%3);read.set_tag('PS',1);read.set_tag('RG','r');output.write(read)
            pysam.sort('-o',str(source),str(unsorted));pysam.index(str(source))
            hapdirs={}
            for hap in [1,2]:
                folder=root/f'HAP{hap}';folder.mkdir();seq=sequence
                if hap==2:seq=seq[:1500]+('A' if seq[1500]!='A' else 'C')+seq[1501:]
                path=folder/'chr1.fa';path.write_text('>chr1\n'+seq+'\n');pysam.faidx(str(path))
                (folder/'chr1.chain').write_text('chain 0 chr1 10000 + 0 10000 chr1 10000 + 0 10000 1\n10000\n')
                hapdirs[hap]=folder
            results=[]
            for label in ['legacy','auto']:
                pool=root/f'pool_{label}';(pool/'leases').mkdir(parents=True);(pool/'waiters').mkdir()
                lease=pool/'leases/stage.json'
                env=dict(PATH=os.environ['PATH'],PYTHONPATH=os.environ.get('PYTHONPATH',''),
                         MFM_RAM_LIMIT_BYTES='1650000000000',MFM_CPU_BUDGET='16',
                         MFM_SAMPLE_CPU_BUDGET='16',MFM_CPU_POOL_LEASE_FILE=str(lease),
                         MFM_REALIGN_PHASE_RESOURCES='1',MFM_WGS_CPU_BALANCE=label,
                         MFM_WGS_ALIGN_REQUESTED='auto',MFM_WGS_SORT_REQUESTED='auto',
                         MFM_WGS_HAP_REQUESTED='auto',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
                cfg=replace(PersonalRealignConfig(cohort='T',output_root=root/label,sample_list=None,
                    samples=['S'],chroms=['chr1'],sequence_variant_policy='snv_indel',dataset_role='pre_training'),
                    platform='illumina',alignment=source,hap1_fasta_dir=hapdirs[1],hap2_fasta_dir=hapdirs[2],
                    reference_fasta=ref,hap_read_mode='all_to_both',threads=4,sort_threads=1,
                    bwa_mem2_bin=shutil.which('bwa-mem2'),samtools_bin=shutil.which('samtools'),
                    sort_mem='32M',hap_jobs=2,include_unmapped=False,inspect_reads=40)
                fixed=dict(cpu_allocation_mode='fixed_sample',sample_cpus=16,cpu_pool_limit=16,
                    memory_limit_bytes=1650000000000,state_root=str(root),run_id=label,
                    pipeline_env={'MFM_CPU_POOL_DIR':str(pool),'MFM_RESOURCE_RESERVATIONS':'1'})
                with patch.dict(os.environ,env,clear=True),sample_slot(fixed,'S') as owned:
                    with patch.dict(os.environ,owned):
                        _atomic(lease,dict(manager_pid=os.getpid(),cpus=4,total_cpus=16,
                            memory_bytes=4*GIB,fixed_sample_token=owned['MFM_FIXED_SAMPLE_TOKEN']))
                        run_personal_realign_generation(cfg)
                reads=[]
                for hap in [1,2]:
                    path=root/label/f'S/realigned/HAP{hap}/S.personal.HAP{hap}.cram'
                    with pysam.AlignmentFile(str(path),reference_filename=str(path.parent/'target.fa')) as bam:
                        reads.append(sorted(read.to_string() for read in bam))
                    script=(root/label/f'S/logs/personal_realign/S.HAP{hap}.realign.sh').read_text()
                    if label=='auto':
                        self.assertIn('mem -p -Y -C -t 8 -K 40000000 ',script)
                        self.assertIn('fastq -@ 2 ',script)
                    else:
                        self.assertIn('mem -p -Y -C -t 4 -R ',script)
                        self.assertIn('fastq -@ 0 ',script)
                results.append(reads)
            self.assertEqual(results[0],results[1])
            self.assertEqual([len(reads) for reads in results[0]],[40,40])


@unittest.skipUnless(shutil.which('samtools'), 'samtools가 필요함')
class SortSpillEqualityTests(unittest.TestCase):
    def test_one_and_three_threads_preserve_spilled_cram_records(self):
        import hashlib
        import re
        import pysam
        with tempfile.TemporaryDirectory() as raw:
            root = Path(raw)
            sequence = 'ACGT'*250000
            ref = root/'ref.fa'
            ref.write_text('>chr1\n'+sequence+'\n')
            pysam.faidx(str(ref))
            source = root/'source.bam'
            header = {'HD': {'VN':'1.6', 'SO':'unsorted'}, 'SQ':[{'SN':'chr1', 'LN':len(sequence)}]}
            number = 180000
            with pysam.AlignmentFile(str(source), 'wb', header=header) as out:
                for i in range(number):
                    pos = i*15427 % 20000
                    read = pysam.AlignedSegment(out.header)
                    read.query_name = f'r{i:07d}'
                    read.reference_id = 0
                    read.reference_start = pos
                    read.query_sequence = sequence[pos:pos+150]
                    read.query_qualities = [40]*150
                    read.flag = (16 if i%2 else 0) | (1024 if i%7 == 0 else 0)
                    read.mapping_quality = 60
                    read.cigarstring = '150M'
                    for key, value in [('HP',i%3), ('PS',1), ('OD',i%2), ('NM',0)]:
                        read.set_tag(key,value)
                    read.set_tag('MD','150')
                    out.write(read)
            results = []
            for threads in [1, 3]:
                output = root/f'sort{threads}.cram'
                done = subprocess.run(['samtools','sort','-@',str(threads),'-m','1M','-T',str(root/f'tmp{threads}'),
                    '--no-PG','-O','CRAM','--reference',str(ref),
                    '--output-fmt-option','store_md=1','--output-fmt-option','store_nm=1',
                    '-o',str(output),str(source)],capture_output=True,text=True,check=True)
                spilled = re.search(r'merging from (\d+) files',done.stderr)
                self.assertIsNotNone(spilled,done.stderr)
                self.assertGreater(int(spilled.group(1)),0)
                digest = hashlib.sha256()
                observed = 0
                previous = -1
                with pysam.AlignmentFile(str(output),reference_filename=str(ref)) as bam:
                    for read in bam:
                        self.assertGreaterEqual(read.reference_start,previous)
                        previous = read.reference_start
                        self.assertTrue(read.has_tag('HP') and read.has_tag('OD'))
                        digest.update(read.to_string().encode()+b'\n')
                        observed += 1
                self.assertEqual(observed,number)
                results.append(digest.hexdigest())
            self.assertEqual(results[0],results[1])


if __name__=='__main__':unittest.main()
