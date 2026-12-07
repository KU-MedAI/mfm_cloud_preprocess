"""64GiB 입장·단계 예약·HAP 직렬화와 기존 동작 보존을 검증한다."""
from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from handoff.queue_resources import admit, active_ram, full_ram
from handoff.stage_resources import starting_memory
from integrate_wgs_rna.low_memory import GIB, stage_memory, chromosome_jobs, index_builder
from integrate_wgs_rna.rna_memory import estimate_star_memory
from integrate_wgs_rna.realign.phases import index_memory
from integrate_wgs_rna.realign.align_resources import alignment_plan


class Tests(unittest.TestCase):
    def setUp(self):
        guard = patch.dict(os.environ, {'MFM_RESOURCE_RESERVATIONS':'1'})
        guard.start();self.addCleanup(guard.stop)
        # 작은 실제 입력으로 예약을 시험하므로 CI 호스트 RAM과 모델을 분리한다.
        host=patch('integrate_wgs_rna.memory_policy.allocation_memory_limit',return_value=64*GIB)
        host.start();self.addCleanup(host.stop)

    def test_정렬BAM이64GiB풀에서_실제변환되고_레코드보존(self):
        import pysam
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw);(root/'leases').mkdir();(root/'waiters').mkdir()
            source=root/'source.bam';output=root/'output.bam'
            header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':1000}]}
            with pysam.AlignmentFile(source,'wb',header=header) as f:
                for i in range(10):
                    read=pysam.AlignedSegment(f.header);read.query_name='read'+str(i)
                    read.query_sequence='A'*50;read.query_qualities=pysam.qualitystring_to_array('I'*50)
                    read.reference_id=0;read.reference_start=i*10;read.cigarstring='50M';read.mapping_quality=60
                    read.set_tag('HP',1);f.write(read)
            (root/'policy.json').write_text(json.dumps({'live_limits':True,
                'memory_limit_bytes':64*GIB,'cpu_pool_limit':16,'cpu_backfill':{'enabled':False}}))
            lease=root/'leases/own.json'
            lease.write_text(json.dumps({'cpus':16,'total_cpus':16,'memory_bytes':32*GIB}))
            (root/'leases/parent.json').write_text(json.dumps({'cpus':0,'memory_bytes':4*GIB}))
            env=os.environ.copy()
            for name in ['MFM_FIXED_SAMPLE_TOKEN','MFM_FIXED_SAMPLE_IDS','MFM_PREPARE_INPUT_CONTRACT']:
                env.pop(name,None)
            env.update(MFM_CPU_POOL_LEASE_FILE=str(lease),MFM_RAM_LIMIT_BYTES=str(64*GIB),
                MFM_CPU_BUDGET='16',MFM_SAMPLE_CPU_BUDGET='16',MFM_MEMORY_PROFILE='low',
                MFM_MEMORY_PROFILE_RESOLVED='low',MFM_IO_BACKEND='cpu')
            script='''import signal,sys
from pathlib import Path
from unittest.mock import patch
from integrate_wgs_rna.prepare_alignment import transcode_aligned_source
signal.alarm(8)
with patch('integrate_wgs_rna.memory_policy.allocation_memory_limit',return_value=64*1024**3), Path(sys.argv[3]).open('wb') as log:
    counts=transcode_aligned_source({'path':sys.argv[1],'format':'bam'},Path(sys.argv[2]),
        samtools='samtools',sort_threads=7,sort_memory='512M',fallback_reference=None,log=log)
assert counts['records']==10
'''
            result=subprocess.run([sys.executable,'-B','-c',script,str(source),str(output),str(root/'log')],
                env=env,capture_output=True,text=True,timeout=20)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            with pysam.AlignmentFile(source,'rb') as first,pysam.AlignmentFile(output,'rb') as second:
                self.assertEqual([r.to_string() for r in first],[r.to_string() for r in second])
            reservation=json.loads(lease.read_text())['memory_bytes']
            self.assertLessEqual(reservation+4*GIB,64*GIB*9//10)

    def row(self):
        return dict(sample_id='S', platform='illumina', read_type='short_read',
                    vcf_source='illumina_panel', phase_source='provided',
                    wgs_input_format='cram', data_group='wgs_rna_pair',
                    known_input_total_bytes=20*GIB)

    def config(self, profile):
        return dict(memory_limit_bytes=64*GIB, sample_cpus=16,
                    cpu_allocation_mode='dynamic', pipeline_env={'MFM_MEMORY_PROFILE':profile, 'MFM_RESOURCE_RESERVATIONS':'1'})

    def test_64GiB에서_기존차단과_저메모리입장을_구분(self):
        with patch('handoff.queue_resources.cgroup_limits', return_value=(0,64*GIB,None)), \
                patch('handoff.queue_resources.live_leases',return_value={}), \
                patch('handoff.queue_resources.read_observation',side_effect=FileNotFoundError):
            before=admit(self.config('balanced'),'/tmp/unused',[],self.row())
            after=admit(self.config('low'),'/tmp/unused',[],self.row())
            self.assertFalse(before[0]);self.assertIn('RAM 예약 초과',before[1])
            self.assertEqual(after,(True,''))
            self.assertEqual(active_ram('/tmp/unused',[],self.row(),config=self.config('low')),36*GIB)
            self.assertEqual(full_ram([self.row()]),80*GIB)

    def test_시작예약과_실제단계예약이_같음(self):
        self.assertEqual(starting_memory(self.row(),self.config('low')),stage_memory('WGS','01'))
        for branch,stages in [('WGS',['01','02','03','06','09','10','11','12']),
                              ('RNA',['13','14','15','16','17','18','20','21','22','25'])]:
            for stage in stages:
                self.assertLessEqual(stage_memory(branch,stage)+4*GIB,64*GIB*9//10)

    def test_미검증_입력경로는_작은예약으로_우회하지않음(self):
        row=self.row();row['phase_source']='self'
        with self.assertRaisesRegex(ValueError,'검증'):
            starting_memory(row,self.config('low'))

    def test_STAR_실제버퍼_조절과_기본모델보존(self):
        for mode in ['genomeGenerate','alignReads']:
            low=estimate_star_memory(mode,16,reference_bases=3_200_000_000,
                index_bytes=27_000_000_000,bam_sort_ram=2*GIB,
                io_buffer_bytes=8*1024**2,profile='low')
            self.assertLessEqual(low['memory_bytes']+4*GIB,64*GIB*9//10)
        self.assertGreaterEqual(estimate_star_memory('genomeGenerate',16)['memory_bytes'],128*GIB)
        small=estimate_star_memory('alignReads',16,index_bytes=27_000_000_000,
            bam_sort_ram=2*GIB,profile='low')
        big=estimate_star_memory('alignReads',16,index_bytes=27_000_000_000,
            bam_sort_ram=32*GIB,profile='low')
        self.assertGreater(big['memory_bytes'],small['memory_bytes'])

    def test_haplotag_작업수에_부모와_작업별RAM포함(self):
        self.assertEqual(chromosome_jobs(16,52*GIB),2)
        self.assertEqual(chromosome_jobs(16,28*GIB),1)
        self.assertEqual(chromosome_jobs(1,52*GIB),1)
        self.assertEqual(stage_memory('WGS','06'),52*GIB)

    def test_BWA_검증되지않은생성기와_변조바이너리거부(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as raw:
            root=Path(raw);binary=root/'builder';binary.write_bytes(b'validated');binary.chmod(0o700)
            manifest=root/'verified.json'
            manifest.write_text(json.dumps(dict(builder_path=str(binary),
                builder_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                memory_model='streaming_v1',bwa_version='2.3',byte_equivalence=True)))
            with patch.dict(os.environ,{'MFM_MEMORY_PROFILE':'low','MFM_MEMORY_PROFILE_RESOLVED':'low',
                    'MFM_BWA_INDEX_BUILD_MANIFEST':str(manifest)}):
                self.assertEqual(index_builder(),binary)
                ram,address=index_memory({1:2_870_000_000})
                self.assertLessEqual(ram+4*GIB,64*GIB*9//10)
                self.assertGreater(address,ram)
                (root/'leases').mkdir();(root/'waiters').mkdir()
                lease=root/'leases/index.json'
                lease.write_text(json.dumps({'cpus':16,'total_cpus':16,'memory_bytes':4*GIB}))
                (root/'leases/sample.json').write_text(json.dumps({'cpus':0,'memory_bytes':4*GIB}))
                (root/'policy.json').write_text(json.dumps({'live_limits':True,
                    'memory_limit_bytes':64*GIB,'cpu_pool_limit':16,'cpu_backfill':{'enabled':False}}))
                script='''import signal,sys,json
from pathlib import Path
from unittest.mock import patch
from integrate_wgs_rna.realign.phases import RealignPhases
signal.alarm(8)
with patch('integrate_wgs_rna.memory_policy.allocation_memory_limit',return_value=64*1024**3):
    assert RealignPhases().index_jobs({1:2_870_000_000,2:2_870_000_000},'auto')==1
assert json.loads(Path(sys.argv[1]).read_text())['memory_bytes']+4*1024**3<=64*1024**3*9//10
'''
                env=os.environ.copy();env.update(MFM_CPU_POOL_LEASE_FILE=str(lease),
                    MFM_RAM_LIMIT_BYTES=str(64*GIB),MFM_CPU_BUDGET='16')
                result=subprocess.run([sys.executable,'-B','-c',script,str(lease)],env=env,
                    capture_output=True,text=True,timeout=20)
                self.assertEqual(result.returncode,0,result.stdout+result.stderr)
                binary.write_bytes(b'changed')
                with self.assertRaisesRegex(ValueError,'서명'):
                    index_builder()

    def test_HAP순차화에서도_기존BWA배치40M보존(self):
        config=SimpleNamespace(platform='illumina',illumina_aligner='bwa-mem2',
            threads=8,sort_threads=1,sort_mem='512M',hap_jobs=2,input_decode_threads=0,
            fastq_threads=0,bwa_index_file_bytes=15_811_000_000,output_qc_separate=True,bwa_batch_bases=0)
        env=dict(MFM_MEMORY_PROFILE='low',WGS_AUTO_THREADS='1',MFM_WGS_ALIGN_REQUESTED='auto',
                 MFM_WGS_SORT_REQUESTED='auto',MFM_WGS_HAP_REQUESTED='auto',MFM_HAP_PARALLEL_ALLOWED='0')
        result=alignment_plan(config,{1:2_870_000_000,2:2_870_000_000},16,53*GIB,env)
        self.assertIsNotNone(result)
        self.assertEqual((result['hap_jobs'],result['bwa_batch_bases']),(1,40_000_000))
        self.assertLessEqual(result['reserved_cpus'],16)


if __name__=='__main__':
    unittest.main()
