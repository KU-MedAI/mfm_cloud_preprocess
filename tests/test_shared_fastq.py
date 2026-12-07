"""공유 공급의 바이트·역압·중단·오류 미게시와 실제 두HAP CRAM을 검사함."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import patch
import json,os,signal,subprocess,sys,time,unittest

import pysam
import test_cpu_prepare_overlap as fixture
from integrate_wgs_rna import personal_realign as personal
from integrate_wgs_rna.realign import shared_fastq as module
from integrate_wgs_rna.realign.phases import RealignPhases
from integrate_wgs_rna.realign.gpu_prepare_overlap import _group_members
from integrate_wgs_rna.gpu_stream_inputs import _Mirror
from threading import Event


class SharedFastqTests(unittest.TestCase):
    def setUp(self):
        self.base=fixture.CpuOverlapTests();self.base.setUp();self.addCleanup(self.base.doCleanups)
        self.root=self.base.root;self.logs=self.base.logs
        self.config=replace(self.base.cfg,hap_jobs=2,threads=8,sort_threads=3,fastq_threads=2,bwa_batch_bases=40_000_000)
        self.prepared=self.base.fixture.prepare(replace(self.config,route_jobs=2))

    def stream(self):
        return module.SharedFastq(self.config,'S',self.prepared.path,self.base.work,self.logs)

    def consumer(self,stream,hap,delay=0):
        path=self.root/f'received{hap}.fq'
        code="import sys,time;from pathlib import Path\nf=Path(sys.argv[1]).open('rb');o=Path(sys.argv[2]).open('wb')\nwhile b:=f.read(4096):\n o.write(b)\n time.sleep(float(sys.argv[3]))\nf.close();o.close()"
        return [sys.executable,'-S','-c',code,str(stream.paths[hap]),str(path),str(delay)]

    def consumers(self,stream,*,fail=None,slow=0):
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs=[pool.submit(stream.run,h,(['/bin/false'] if h==fail else self.consumer(stream,h,slow if h==2 else 0)),dict(os.environ)) for h in (1,2)]
            try:
                for job in jobs:job.result(timeout=15)
            except BaseException as error:stream.abort(error);raise

    def test_actual_bam_fastq_order_tags_bytes_and_cleanup_match(self):
        stream=self.stream()
        with stream:self.consumers(stream)
        expected=subprocess.check_output(stream.source_command(),stderr=subprocess.DEVNULL)
        self.assertEqual([expected,expected],[(self.root/f'received{h}.fq').read_bytes() for h in (1,2)])
        self.assertEqual(stream.metrics['status'],'pass');self.assertEqual(stream.metrics['bytes_per_hap'],len(expected))
        self.assertEqual(stream.metrics['source_count'],1);self.assertEqual(stream.metrics['accepted_haps'],[1,2])
        self.assertLessEqual(stream.metrics['queue_blocks_observed'],2*module.QUEUE_BLOCKS)
        self.assertFalse(Path(stream.directory.name).exists());self.assertFalse(stream.thread.is_alive())
        self.assertTrue(all(not m.thread.is_alive() for m in stream.mirrors))

    def test_slow_reader_has_bounded_queue_without_byte_loss(self):
        payload=b'@read HP:i:1\tPS:i:10\nACGT\n+\nIIII\n'*20000
        source=self.root/'source.fastq';source.write_bytes(payload);stream=self.stream()
        with patch.object(module,'BLOCK',4096),patch.object(module,'QUEUE_BLOCKS',2),patch.object(stream,'source_command',return_value=['cat',str(source)]):
            with stream:self.consumers(stream,slow=.0001)
        self.assertEqual([(self.root/f'received{h}.fq').read_bytes() for h in (1,2)],[payload,payload])
        self.assertLessEqual(stream.metrics['queue_blocks_observed'],4)

    def test_default_smaller_queues_backpressure_without_byte_loss(self):
        record=b'@read HP:i:1\tPS:i:10\n'+b'A'*150+b'\n+\n'+b'I'*150+b'\n'
        payload=record*(((module.QUEUE_BLOCKS+8)*module.BLOCK)//len(record)+1)
        source=self.root/'bounded_default.fastq';source.write_bytes(payload);stream=self.stream()
        with patch.object(stream,'source_command',return_value=['/bin/cat',str(source)]):
            with stream:self.consumers(stream,slow=.0001)
        for hap in (1,2):
            self.assertEqual((self.root/f'received{hap}.fq').read_bytes(),payload)
        self.assertEqual(stream.metrics['queue_capacity_bytes'],64*1024**2)
        self.assertEqual(stream.metrics['memory_upper_bytes'],128*1024**2)
        self.assertGreaterEqual(stream.metrics['queue_blocks_observed'],module.QUEUE_BLOCKS)
        self.assertLessEqual(stream.metrics['queue_blocks_observed'],2*module.QUEUE_BLOCKS)
        self.assertEqual(stream.metrics['accepted_haps'],[1,2])

    def test_consumer_failure_before_fifo_open_reaps_other_groups(self):
        stream=self.stream();began=time.monotonic()
        with self.assertRaises((RuntimeError,subprocess.CalledProcessError)):
            with stream:self.consumers(stream,fail=1)
        self.assertEqual(stream.metrics['status'],'failed')
        self.assertLess(time.monotonic()-began,5)
        self.assertFalse(stream.thread.is_alive());self.assertFalse(_group_members(stream.source.pid))
        self.assertFalse(Path(stream.directory.name).exists())

    def test_late_producer_failure_is_not_accepted_as_complete_input(self):
        payload=subprocess.check_output(self.stream().source_command(),stderr=subprocess.DEVNULL)
        stream=self.stream();code='import sys;sys.stdout.buffer.write('+repr(payload)+');sys.stdout.flush();sys.exit(7)'
        with patch.object(stream,'source_command',return_value=[sys.executable,'-S','-c',code]):
            with self.assertRaisesRegex(RuntimeError,'생산자 실패'):
                with stream:self.consumers(stream)
        self.assertEqual(stream.metrics['status'],'failed');self.assertEqual(stream.metrics['accepted_haps'],[])
        self.assertIn('생산자 실패',stream.metrics['error'])

    def test_ownership_explicit_modes_and_one_hap_resume_keep_independent_input(self):
        prepared={1:self.prepared,2:self.prepared};needs={1:True,2:True};phase=RealignPhases()
        self.assertTrue(module.eligible(self.config,'S',prepared,needs,phase))
        for cfg in [replace(self.config,hap_jobs=1),replace(self.config,fastq_threads=0),
                    replace(self.config,overwrite=True),replace(self.config,dry_run=True),
                    replace(self.config,platform='hifi')]:
            self.assertFalse(module.eligible(cfg,'S',prepared,needs,phase))
        for change in [dict(MFM_FIXED_SAMPLE_TOKEN=''),dict(MFM_WGS_HAP_REQUESTED='2'),dict(MFM_WGS_BACKEND='parabricks')]:
            with patch.dict(os.environ,change):self.assertFalse(module.eligible(self.config,'S',prepared,needs,phase))
        self.assertFalse(module.eligible(self.config,'S',prepared,{1:True,2:False},phase))
        self.assertFalse(module.eligible(self.config,'S',{1:self.prepared,2:replace(self.prepared)},needs,phase))
        self.assertFalse(module.eligible(self.config,'S',prepared,needs,SimpleNamespace(total=8)))
        output=self.config.output_root/'S/realigned/HAP1/S.personal.HAP1.cram';output.parent.mkdir(parents=True);output.write_bytes(b'previous')
        self.assertFalse(module.eligible(self.config,'S',prepared,needs,phase))

    def test_signal_at_producer_spawn_restores_handler_and_reaps_registered_pid(self):
        before={s:signal.getsignal(s) for s in (signal.SIGINT,signal.SIGTERM)}
        spawn=module.subprocess.Popen;children=[];stream=self.stream()
        def interrupted(*args,**kwargs):
            child=spawn(*args,**kwargs)
            if kwargs.get('start_new_session'):
                children.append(child.pid);os.kill(os.getpid(),signal.SIGTERM)
            return child
        with patch.object(module.subprocess,'Popen',side_effect=interrupted):
            with self.assertRaises(InterruptedError):
                with stream:raise AssertionError('중단이 전달되어야 함')
        self.assertTrue(children);self.assertTrue(all(not _group_members(pid) for pid in children))
        self.assertEqual(before,{s:signal.getsignal(s) for s in before})
        self.assertFalse(Path(stream.directory.name).exists())

    def test_producer_exec_preserves_default_unblocked_native_signals(self):
        stream=self.stream()
        with patch.object(module,'BLOCK',4096),patch.object(module,'QUEUE_BLOCKS',2),patch.object(stream,'source_command',return_value=['/bin/cat','/dev/zero']):
            with self.assertRaisesRegex(RuntimeError,'test cancel'):
                with stream:
                    proc=Path('/proc')/str(stream.source.pid);deadline=time.monotonic()+2
                    while proc.joinpath('comm').read_text().strip()!='cat':
                        if time.monotonic()>deadline:raise AssertionError('native exec 대기 초과')
                        time.sleep(.01)
                    values=dict(line.split(':',1) for line in proc.joinpath('status').read_text().splitlines() if ':' in line)
                    for signum in (signal.SIGINT,signal.SIGTERM):self.assertFalse(int(values['SigBlk'],16)&(1<<(signum-1)))
                    self.assertFalse(int(values['SigIgn'],16)&(1<<(signal.SIGPIPE-1)))
                    raise RuntimeError('test cancel')

    def test_full_bwa_cram_matches_independent_supply_and_late_failure_can_resume(self):
        observed=[]
        for shared in (False,True):
            cfg=replace(self.config,output_root=self.root/('full'+str(int(shared))),alignment=self.base.fixture.source,
                reference_fasta=self.base.haps[1]/'chr1.fa',hap1_fasta_dir=self.base.haps[1],hap2_fasta_dir=self.base.haps[2],min_mapped_frac=.5)
            with patch.object(module,'eligible',return_value=shared),patch('integrate_wgs_rna.realign.gpu_prepare_overlap._disk_fits',return_value=True):
                result=personal.run_personal_realign_generation(cfg)
            self.assertEqual(result['ok_count'],1,result)
            root=cfg.output_root/'S';timing=json.loads((root/'qc/S.stage11_timing.json').read_text())
            if shared:self.assertEqual(timing['shared_fastq']['status'],'pass')
            else:self.assertNotIn('shared_fastq',timing)
            sides=[]
            for h in (1,2):
                folder=root/f'realigned/HAP{h}'
                with pysam.AlignmentFile(str(folder/f'S.personal.HAP{h}.cram'),'rc',reference_filename=str(folder/'target.fa')) as a:
                    sides.append([r.to_string() for r in a])
                qc=json.loads((folder/'S.realign.json').read_text());self.assertEqual(qc['records']['duplicate_primary'],2)
            observed.append(sides)
        self.assertEqual(observed[0],observed[1])
        cfg=replace(cfg,output_root=self.root/'failure')
        payload=subprocess.check_output(self.stream().source_command(),stderr=subprocess.DEVNULL)
        command=[sys.executable,'-S','-c','import sys;sys.stdout.buffer.write('+repr(payload)+');sys.stdout.flush();sys.exit(7)']
        with patch.object(module.SharedFastq,'source_command',return_value=command),patch('integrate_wgs_rna.realign.gpu_prepare_overlap._disk_fits',return_value=True):
            with self.assertRaises(RuntimeError):personal.run_personal_realign_generation(cfg)
        self.assertFalse(list((cfg.output_root/'S/realigned').glob('HAP*/*.cram')))
        self.assertFalse(list((cfg.output_root/'S/realigned').glob('HAP*/*.cram.part')))
        with patch('integrate_wgs_rna.realign.gpu_prepare_overlap._disk_fits',return_value=True):
            resumed=personal.run_personal_realign_generation(cfg)
        self.assertEqual(resumed['ok_count'],1,resumed)

    def test_multiple_bwa_batches_preserve_alignment_and_tags_with_fifo_input(self):
        config=replace(self.config,bwa_batch_bases=100)
        indexes={}
        for hap in (1,2):
            with (self.logs/f'multi{hap}.index.err').open('wb') as log:
                indexes[hap]=personal.ensure_bwa_mem2_index(self.base.haps[hap]/'chr1.fa',
                    bwa_mem2=config.bwa_mem2_bin,index_root=self.root/'multi_index',log=log)
        observed=[]
        for shared in (False,True):
            folder=self.root/('multi'+str(int(shared)));folder.mkdir()
            stream=module.SharedFastq(config,'S',self.prepared.path,self.base.work,self.logs) if shared else None
            def align(hap):
                output=folder/f'HAP{hap}.cram';target=self.base.haps[hap]/'chr1.fa'
                script=personal.write_illumina_paired_realign_script(config,'S',hap,self.prepared,target,
                    output,folder,folder,indexes[hap],fastq_fifo=stream.paths[hap] if stream else None)
                self.assertIn('-K 100',script.read_text())
                env=dict(os.environ);env.pop('MFM_CPU_POOL_LEASE_FILE',None)
                if stream:
                    stream.run(hap,['bash',str(script)],env);os.replace(str(output)+'.part',output)
                else:subprocess.run(['bash',str(script)],env=env,check=True)
                with pysam.AlignmentFile(str(output),'rc',reference_filename=str(target)) as result:
                    return [r.to_string() for r in result]
            from contextlib import nullcontext
            with (stream if stream else nullcontext()):
                with ThreadPoolExecutor(max_workers=2) as pool:
                    jobs=[pool.submit(align,h) for h in (1,2)]
                    try:sides=[job.result(timeout=15) for job in jobs]
                    except BaseException as error:
                        if stream:stream.abort(error)
                        raise
            observed.append(sides)
        self.assertEqual(observed[0],observed[1])


class BufferPlanTests(unittest.TestCase):
    def test_queue_and_logical_cpu_fit_existing_decoder_reservation(self):
        self.assertLess(2*(module.QUEUE_BLOCKS+2)*module.BLOCK,module.MEMORY_BYTES)
        self.assertLess(module.MEMORY_BYTES,3*(1<<28))
        self.assertLess(4+3,2*4)
        with self.assertRaises(ValueError):_Mirror(Path('unused'),Event(),queue_capacity=0)


if __name__=='__main__':unittest.main()
