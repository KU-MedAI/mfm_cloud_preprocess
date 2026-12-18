"""고정 배정, 제출 중복/경합 차단과 정식 worker의 입력 재사용을 검사한다."""
import contextlib
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import types
import unittest
from unittest.mock import patch
import prefetch10 as p
from handoff import cli, planner
from handoff.condor_storage import local_paths, private_config, check_owner
from handoff.downloads import fetch


class DeploymentTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)
        self.bundles={role:self.root/role/'condor' for role in ('workers','control')}
        self.ops=self.root/'ops';self.scratch=self.root/'scratch';self.scratch.mkdir()
        self.original={}
        self.configs={};self.rows={}
        for role,directory in self.bundles.items():
            directory.mkdir(parents=True)
            rows=[dict(sample_id=s,data_group='wgs',rna_path='',read_type='short_read',platform='illumina')
                  for s in p.HOSTS if (s=='NA12336')==(role=='control')]
            c=dict(state_root=str(directory.parent),run_id='trial_'+role,selection_fingerprint='fixed_'+role,
                   data_root=str(self.root/'common'),output_root=str(self.root/'out'),pipeline_env={},
                   package_root=str(self.root),condor=dict(storage_mode='mondrian',scratch_root=str(self.scratch),
                   cpus=28 if role=='control' else 32,scratch_min_free_bytes=1024))
            self.configs[role]=c;self.rows[role]=rows
            cli.atomic_json(directory.parent/'effective_config.json',c)
            planner.write_tsv(directory.parent/'selected_samples.tsv',rows)
            cli.atomic_json(directory/'binding.json',{
              'config_sha256':hashlib.sha256((directory.parent/'effective_config.json').read_bytes()).hexdigest(),
              'selection_sha256':hashlib.sha256((directory.parent/'selected_samples.tsv').read_bytes()).hexdigest()})
            for i,r in enumerate(rows):
                path=directory/('S%05d.sub'%i)
                path.write_text(f'arguments = /code/launch.sh sample {i}\nrequirements = (TARGET.TotalSlotCpus == {c["condor"]["cpus"]})\nqueue 1\n')
                self.original[path]=path.read_text()
        self.jobs=[dict(ClusterId=i,ProcId=0,JobStatus=2) for i in (11,12)]
        self.jobs += [dict(ClusterId=i+2,ProcId=0,JobStatus=2,DAGManJobId=i,DAGNodeName='PREPARE') for i in (11,12)]
        self.submissions=[]

    def command(self,args):
        if args[0]=='condor_status':
            return json.dumps([dict(Machine=h,Cpus=28 if h=='instance-207' else 32) for h in p.HOSTS.values()])
        if args[0]=='condor_submit' and '-dry-run' in args:return 'dry run success'
        if args[0]=='condor_submit':
            self.submissions.append(args)
            return 'Submitting job(s).\n10 job(s) submitted to cluster 50.\n'
        raise AssertionError(args)

    @contextlib.contextmanager
    def environment(self):
        with contextlib.ExitStack() as stack:
            for name,value in [('OPS',self.ops),('SCRATCH',self.scratch),('BUNDLES',self.bundles)]:
                stack.enter_context(patch.object(p,name,value))
            stack.enter_context(patch.object(p.socket,'gethostname',return_value='instance-207'))
            stack.enter_context(patch.object(p,'queue',return_value=self.jobs))
            stack.enter_context(patch.object(p,'command',side_effect=self.command))
            yield

    def test_fixed_assignments_preserve_bindings_and_submit_only_once(self):
        with self.environment():
            p.prepare()
            planned=p.tasks()  # 원래 config/selection SHA 검사를 다시 통과해야 한다.
            p.prepare()
        self.assertEqual(len(self.submissions),1)
        self.assertEqual(len(planned),10)
        for t in planned:
            path=Path(t['bundle'])/('S%05d.sub'%t['index'])
            self.assertIn(f'TARGET.Machine == "{t["host"]}"',path.read_text())
        receipt=json.loads((self.ops/'submission.json').read_text())
        backup=Path(receipt['backup'])
        for t in planned:
            original=self.original[Path(t['bundle'])/('S%05d.sub'%t['index'])]
            self.assertEqual((backup/(t['sample']+'.sub')).read_text(),original)
        self.assertNotIn('condor_submit_dag',(self.ops/'prefetch.sub').read_text())
        self.assertNotIn('TotalSlotCpus',(self.ops/'prefetch.sub').read_text())
        self.assertIn('keep_claim_idle = 0',(self.ops/'prefetch.sub').read_text())
        self.assertEqual(len((self.ops/'tasks.tsv').read_text().splitlines()),10)

    def test_existing_sample_job_blocks_modification(self):
        self.jobs.append(dict(DAGManJobId=11,DAGNodeName='S00000',JobStatus=1))
        with self.environment(),self.assertRaisesRegex(ValueError,'이미 제출'):
            p.prepare()
        for path,old in self.original.items():self.assertEqual(path.read_text(),old)
        self.assertFalse(self.submissions)

    def test_new_sample_between_checks_blocks_new_submission(self):
        new=self.jobs+[dict(DAGManJobId=11,DAGNodeName='S00000',JobStatus=2)]
        with self.environment(),patch.object(p,'queue',side_effect=[self.jobs,self.jobs,new]),self.assertRaisesRegex(ValueError,'이미 제출'):
            p.prepare()
        self.assertFalse(self.submissions)
        self.assertFalse((self.ops/'submission.json').exists())

    def test_conflicting_requirement_is_preserved(self):
        path=next(iter(self.original))
        original=path.read_text().replace('requirements = ','requirements = other && ')
        path.write_text(original)
        with self.environment(),self.assertRaisesRegex(ValueError,'requirements'):
            p.prepare()
        self.assertEqual(path.read_text(),original)
        self.assertFalse(self.submissions)

    def test_ambiguous_submit_is_never_retried_automatically(self):
        real=self.command
        def fail(args):
            if args[0]=='condor_submit' and '-dry-run' not in args:
                self.submissions.append(args)
                raise subprocess.CalledProcessError(1,args)
            return real(args)
        with self.environment(),patch.object(p,'command',side_effect=fail),self.assertRaises(subprocess.CalledProcessError):
            p.prepare()
        with self.environment(),self.assertRaisesRegex(ValueError,'불명확'):
            p.prepare()
        self.assertEqual(len(self.submissions),1)

    @contextlib.contextmanager
    def download_environment(self):
        with self.environment(),patch('handoff.local_scratch._filesystem',return_value='ext4'),\
             patch('handoff.local_scratch.estimate',return_value={'estimated_peak_bytes':100}),\
             patch.object(p.os,'sched_setaffinity'):
            yield

    def download_inputs(self):
        c=self.configs['control'];row=self.rows['control'][0]
        task=dict(sample='NA12336',host='instance-207')
        source=self.root/'source.vcf.gz';source.write_bytes(b'public sample VCF\n')
        row['rna_path']=''
        resource=dict(path='public_vcf/sample.vcf.gz',url=source.as_uri(),size_bytes=source.stat().st_size,
              checksum_type='md5',checksum=hashlib.md5(source.read_bytes()).hexdigest(),
              shared=False,kind='sample_vcf',action='download')
        api=types.SimpleNamespace(ROOT=self.root,atomic_json=cli.atomic_json,fetch=fetch,
             sample_resources=lambda *a:[resource,dict(shared=True,kind='shared_vcf',path='common.vcf.gz')])
        return c,row,task,resource,api

    def test_prefetched_file_has_exact_worker_path_owner_and_native_fetch_reuse(self):
        c,row,task,r,api=self.download_inputs()
        with self.download_environment():
            result=p.download(c,row,task,api)
            base=local_paths(c,row);check_owner(c,row,base)
            central=Path(c['state_root'])
            for filename in ['references.json','condor/common_resources.json','condor/common_resources_meta.json']:
                cli.atomic_json(central/filename,{})
            actual=private_config(c,row)
            self.assertEqual(actual['data_root'],str(base/'input'))
            with patch('handoff.downloads.shutil.copyfile',side_effect=AssertionError('재수신 금지')):
                reused=fetch(r,actual['data_root'],actual['state_root'])
            self.assertEqual(reused.read_bytes(),b'public sample VCF\n')
            self.assertEqual(len(result['files']),1)
            recs=list((base/'input/.download_records').glob('*.json'))
            self.assertTrue(any(json.loads(f.read_text()).get('owned') for f in recs))

    def test_original_pipeline_started_means_no_new_download(self):
        c,row,task,r,api=self.download_inputs()
        cli.atomic_json(Path(c['state_root'])/'samples/NA12336.json',dict(status='running'))
        api.fetch=lambda *a:(_ for _ in ()).throw(AssertionError('다운로드 금지'))
        with self.download_environment():result=p.download(c,row,task,api)
        self.assertEqual(result['status'],'skipped_pipeline_started')

    def test_unowned_local_files_are_never_replaced(self):
        c,row,task,r,api=self.download_inputs()
        base=local_paths(c,row);base.mkdir(parents=True)
        (base/'precious').write_text('keep')
        with self.download_environment(),self.assertRaisesRegex(ValueError,'소유권'):
            p.download(c,row,task,api)
        self.assertEqual((base/'precious').read_text(),'keep')

    def test_generated_index_is_deferred_without_changing_download_policy(self):
        c,row,task,r,api=self.download_inputs()
        index=dict(r,kind='wgs_index',action='generate_index',path='wgs/a.crai')
        api.sample_resources=lambda *a:[r,index]
        with self.download_environment():result=p.download(c,row,task,api)
        self.assertEqual(result['files'][-1]['status'],'generate_on_preprocess')
        self.assertEqual(index['action'],'generate_index')

    def test_wrong_host_does_not_create_inputs(self):
        c,row,task,r,api=self.download_inputs()
        task['host']='instance-223'
        with self.download_environment(),self.assertRaisesRegex(ValueError,'배정'):
            p.download(c,row,task,api)
        self.assertFalse(local_paths(c,row).exists())

    def test_low_disk_prevents_download(self):
        c,row,task,r,api=self.download_inputs()
        with self.download_environment(),patch.object(p.shutil,'disk_usage',return_value=types.SimpleNamespace(free=1)),self.assertRaisesRegex(ValueError,'공간'):
            p.download(c,row,task,api)
        self.assertFalse(local_paths(c,row).exists())


    def test_binding_change_blocks_pinning_and_submission(self):
        path=self.bundles['control'].parent/'selected_samples.tsv'
        path.write_text(path.read_text()+'\n')
        with self.environment(),self.assertRaisesRegex(ValueError,'제출 이후'):
            p.prepare()
        self.assertFalse(self.submissions)

    def test_failed_transfer_keeps_partial_input_and_marks_failure(self):
        c,row,task,r,api=self.download_inputs()
        r['url']='https://example.test/sample.vcf.gz'
        base=local_paths(c,row);base.mkdir(parents=True)
        from handoff.condor_storage import _owner
        cli.atomic_json(base/'.mondrian_owner.json',dict(_owner(c,row),host='instance-207'))
        partial=base/'input'/str(r['path']+'.part')
        partial.parent.mkdir(parents=True);partial.write_bytes(b'partial prefix')
        with self.download_environment(),patch('handoff.download_retry.transfer',side_effect=subprocess.CalledProcessError(28,['test'])),self.assertRaises(subprocess.CalledProcessError):
            p.download(c,row,task,api)
        self.assertEqual(partial.read_bytes(),b'partial prefix')
        report=Path(c['state_root'])/'condor/prefetch/NA12336.json'
        self.assertEqual(json.loads(report.read_text())['status'],'failed')

    def test_duplicate_download_worker_is_blocked(self):
        c,row,task,r,api=self.download_inputs()
        lock=Path(c['state_root'])/'condor/prefetch/NA12336.lock'
        lock.parent.mkdir(parents=True)
        with lock.open('a+') as held:
            fcntl.flock(held,fcntl.LOCK_EX|fcntl.LOCK_NB)
            with self.download_environment(),self.assertRaises(BlockingIOError):
                p.download(c,row,task,api)
        self.assertFalse(local_paths(c,row).exists())

    def test_worker_entry_requires_both_native_ad_and_pinned_submit(self):
        with self.environment():p.prepare()
        job=self.root/'job.ad';machine=self.root/'machine.ad'
        job.write_text('RequestCpus = 2\nRequestMemory = 4096\n')
        machine.write_text('Cpus = 2\n')
        with self.environment(),patch.dict(p.os.environ,{'_CONDOR_JOB_AD':str(job),'_CONDOR_MACHINE_AD':str(machine)}),patch.object(p,'download',return_value={'status':'test'}) as call:
            self.assertEqual(p.worker('NA12336')['status'],'test')
            self.assertEqual(call.call_args.args[1]['sample_id'],'NA12336')
            source=self.bundles['control']/'S00000.sub'
            source.write_text(self.original[source])
            with self.assertRaisesRegex(ValueError,'VM 고정'):p.worker('NA12336')
            self.assertEqual(call.call_count,1)


if __name__=='__main__':unittest.main()
