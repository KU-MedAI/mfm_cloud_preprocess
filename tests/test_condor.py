"""Condor 신규 분기만 모의 검증하며 실제 다운로드/전처리/제출하지 않음."""
import copy
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch,Mock
from handoff import condor
from handoff import condor_runtime as runtime


def config(root):
    return dict(data_root=str(root/'data'),output_root=str(root/'output'),state_root=str(root/'state'),
        pipeline_env={'WINDOW_DROP_N':'0','MFM_CPU_POOL_DIR':'/old/shared/pool'},
        condor=dict(python='/opt/conda/envs/jj_mfm/bin/python',scratch_root=str(root/'local'),
                    shared_filesystem_confirmed=True,one_slot_per_vm_confirmed=True))


def row(name='HG00706'):
    return dict(sample_id=name,estimated_model_bytes='30000000000',wgs_input_bytes='140000000000',
                rna_input_bytes='0',read_type='long_read',rna_path='',data_group='wgs_only',project_id='HPRC_R2')


class CondorTests(unittest.TestCase):
    def test_submission_resources_do_not_use_controller_size(self):
        c=config(Path('/tmp/example'));before=copy.deepcopy(c)
        result=condor.submission_config(c)
        self.assertEqual((result['sample_cpus'],result['local_jobs']),(32,1))
        self.assertEqual(result['resource_resolution']['effective_total_cpu_budget'],32)
        self.assertEqual(c,before)
        with self.assertRaises(ValueError):condor.submission_config(c,{'sample_cpus':16})

    def test_confirmations_and_positive_options(self):
        for key,value in [('shared_filesystem_confirmed',False),('one_slot_per_vm_confirmed',False),
                          ('cpus',True),('memory_mib',0),('max_jobs',11),('retries',6)]:
            with self.subTest(key=key):
                c=config(Path('/tmp/example'));c['condor'][key]=value
                with self.assertRaises(ValueError):condor.options(c)

    def test_dry_plan_has_no_side_effects(self):
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw);c=config(root)
            with patch('subprocess.run',side_effect=AssertionError('실제 제출 금지')):
                result=condor.plan(c,[row()],root)
            self.assertEqual(result['max_jobs'],9)
            self.assertEqual(list(root.iterdir()),[])
            self.assertFalse(result['submitted'])

    def test_bad_path_or_duplicate_selection_rejected(self):
        c=config(Path('/tmp/example'))
        for rows,path in [([row(),row()],'/tmp/code'),([row()],'path with space'),([row('../bad')],'/tmp/code')]:
            with self.assertRaises(ValueError):condor.plan(c,rows,path)

    def test_gpu_rejected(self):
        c=config(Path('/tmp/example'));c['acceleration']={'mode':'gpu'}
        with self.assertRaises(ValueError):condor.plan(c,[row()],'/tmp/code')

    def test_submit_dag_and_immutable_binding(self):
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw);c=config(root)
            with patch('handoff.condor.shutil.which',return_value='/usr/bin/condor_submit_dag'),patch(
                'handoff.condor.subprocess.run',return_value=subprocess.CompletedProcess([],0,'1 job(s) submitted to cluster 123.')) as run:
                result=condor.submit(c,[row(),row('HG01081')],root)
                self.assertEqual(result['cluster_id'],123)
                self.assertEqual(run.call_count,1)
                directory=root/'state/condor';dag=(directory/'pipeline.dag').read_text()
                self.assertIn('MAXJOBS SAMPLES 9',dag)
                self.assertIn('SCRIPT DEFER 75 60 PRE S00000',dag)
                self.assertIn('SCRIPT POST S00000',dag)
                self.assertIn('RETRY S00000 0 UNLESS-EXIT 78',dag)
                self.assertIn('FINAL SUMMARY summary.sub',dag)
                self.assertEqual(len(list(directory.glob('S*.sub'))),2)
                sub=(directory/'S00000.sub').read_text()
                self.assertEqual(sub.count('queue 1'),1)
                self.assertIn('should_transfer_files = NO',sub)
                self.assertIn('getenv = false',sub)
                self.assertIn('request_cpus = 32',sub)
                self.assertIn('TARGET.TotalSlotCpus == 32',sub)
                self.assertIn('universe = local',(directory/'prepare.sub').read_text())
                c2,rows=runtime.load_bundle(directory)
                self.assertEqual(len(rows),2)
                self.assertEqual(c2,c)
                with self.assertRaises(ValueError):condor.submit(c,[row()],root)
                self.assertEqual(run.call_count,1)
                (root/'state/effective_config.json').write_text('{}')
                with self.assertRaises(ValueError):runtime.load_bundle(directory)

    def test_unknown_submit_is_not_silently_repeated(self):
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw);c=config(root)
            with patch('handoff.condor.shutil.which',return_value='cmd'),patch(
                'handoff.condor.subprocess.run',return_value=subprocess.CompletedProcess([],1,'connection failed')) as run:
                with self.assertRaises(ValueError):condor.submit(c,[row()],root)
                receipt=json.loads((root/'state/condor/submission.json').read_text())
                self.assertEqual(receipt['status'],'submission_unknown')
                with self.assertRaises(ValueError):condor.submit(c,[row()],root)
                self.assertEqual(run.call_count,1)

    def test_old_state_not_overwritten(self):
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw);c=config(root);p=root/'state/effective_config.json'
            p.parent.mkdir();p.write_text('old')
            with patch('handoff.condor.shutil.which',return_value='cmd'):
                with self.assertRaises(ValueError):condor.submit(c,[row()],root)
            self.assertEqual(p.read_text(),'old')

    def test_missing_condor_does_not_write(self):
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw);c=config(root)
            with patch('handoff.condor.shutil.which',return_value=None):
                with self.assertRaises(ValueError):condor.submit(c,[row()],root)
            self.assertFalse((root/'state').exists())

    def test_allocated_resources_and_environment_ceiling(self):
        c=config(Path('/tmp/example'));before=copy.deepcopy(c)
        job=dict(RequestCpus=32,RequestMemory=229376,ClusterId=42,ProcId=0)
        machine=dict(Cpus=24,Memory=131072)
        with patch('handoff.condor_runtime.cgroup_limits',return_value=(None,100*1024**3,20)):
            result=runtime.allocated_config(c,job,machine,affinity=26,memory_bytes=200*1024**3)
        self.assertEqual(result['sample_cpus'],20)
        self.assertEqual(result['memory_limit_bytes'],90*1024**3)
        self.assertEqual(result['local_jobs'],1)
        self.assertEqual(c,before)
        env=runtime.enforce_environment(result,{'MFM_RAM_LIMIT_BYTES':'999999999999',
             'MFM_CPU_BUDGET':'68','MFM_CPU_POOL_DIR':'/old/shared','WINDOW_DROP_N':'0'})
        self.assertEqual(env['MFM_CPU_BUDGET'],'20')
        self.assertEqual(env['MFM_RAM_LIMIT_BYTES'],str(90*1024**3))
        self.assertIn('/local/condor_pools/42_0',env['MFM_CPU_POOL_DIR'])
        self.assertEqual(env['WINDOW_DROP_N'],'0')
        self.assertEqual(env['MFM_RESOURCE_RESERVATIONS'],'0')

    def test_controller_leaves_headroom(self):
        c=config(Path('/tmp/example'));c['condor']['controller_host']='manager'
        with patch('handoff.condor_runtime.cgroup_limits',return_value=(None,None,None)),patch(
            'handoff.condor_runtime.socket.gethostname',return_value='manager'):
            result=runtime.allocated_config(c,dict(RequestCpus=32,RequestMemory=229376),
                dict(Cpus=32,Memory=262144),affinity=32,memory_bytes=256*1024**3)
        self.assertEqual(result['sample_cpus'],30)
        self.assertEqual(result['memory_limit_bytes'],int((224-8)*1024**3*.9))

    def test_invalid_or_missing_ads_fail_closed(self):
        c=config(Path('/tmp/example'))
        with self.assertRaises(ValueError):runtime.allocated_config(c,{},dict(Cpus=32,Memory=256000))
        with patch.dict(os.environ,{},clear=True):
            with self.assertRaises(ValueError):runtime.sample(c,row())

    def test_ad_numeric_parser_does_not_evaluate_expressions(self):
        with tempfile.TemporaryDirectory() as raw:
            p=Path(raw)/'job.ad';p.write_text('RequestCpus = 32\nRequestMemory = 200000\nX = exec(1)\nName = "a"\n')
            self.assertEqual(runtime.read_ad(p),dict(RequestCpus=32,RequestMemory=200000))

    def test_shared_admission_accounts_for_other_jobs_and_releases(self):
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw);c=config(root)
            with patch('handoff.condor_runtime.free_bytes',return_value=1_000_000_000_000),patch(
                'handoff.sequence_mode.runtime_environment',return_value={'MFM_WGS_PAYLOAD':'pileup_feature'}):
                self.assertEqual(runtime.admit(c,row()),0)
                with self.assertRaises(runtime.Deferred):runtime.admit(c,row('HG01081'))
                self.assertEqual(runtime.release(c,row(),78),78)
                self.assertEqual(runtime.admit(c,row('HG01081')),0)
                self.assertEqual(runtime.release(c,row('HG01081'),-9),1)

    def test_full_space_not_bypassed_by_disabled_resource_reservations(self):
        with tempfile.TemporaryDirectory() as raw:
            c=config(Path(raw));c['pipeline_env']['MFM_RESOURCE_RESERVATIONS']='0'
            with patch('handoff.condor_runtime.free_bytes',return_value=499_000_000_000):
                with self.assertRaises(runtime.Deferred):runtime.admit(c,row())

    def test_release_preserves_failure_code(self):
        with tempfile.TemporaryDirectory() as raw:
            c=config(Path(raw))
            for code in (0,1,75,78,255):self.assertEqual(runtime.release(c,row(),code),code)

    def test_vm_slot_rejects_concurrent_sample(self):
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw)/'local'
            with patch('handoff.local_scratch._store',side_effect=lambda p:p.mkdir(parents=True,exist_ok=True)):
                with runtime.vm_slot(root):
                    with self.assertRaises(runtime.Deferred):
                        with runtime.vm_slot(root):pass
                with runtime.vm_slot(root):pass

    def test_completed_output_skip_requires_policy_match(self):
        c=config(Path('/tmp/example'));api=Mock()
        api.sample_root.return_value=Path('/tmp/example/output/HG00706')
        api.processing_complete.return_value=True;api.model_bytes.return_value=123
        with patch('handoff.archive_receipt.matches',return_value=None),patch(
            'handoff.sequence_mode.payload_matches',return_value=True):
            self.assertTrue(runtime.completed(c,row(),api))
            self.assertEqual(api.atomic_json.call_args[0][1]['status'],'success')
            self.assertEqual(runtime.sample(c,row(),api),0)
            api.worker.assert_not_called()
        with patch('handoff.archive_receipt.matches',return_value=None),patch(
            'handoff.sequence_mode.payload_matches',return_value=False):
            with self.assertRaises(ValueError):runtime.completed(c,row(),api)

    def test_worker_receives_condor_resources_without_nested_queue(self):
        from contextlib import nullcontext
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw);c=config(root);job=root/'job.ad';machine=root/'machine.ad'
            job.write_text('RequestCpus = 32\nRequestMemory = 229376\nClusterId = 5\nProcId = 0\n')
            machine.write_text('Cpus = 32\nMemory = 240000\n')
            api=Mock();api.worker.return_value=0
            from handoff.cli import atomic_json
            api.atomic_json=atomic_json
            with patch.dict(os.environ,{'_CONDOR_JOB_AD':str(job),'_CONDOR_MACHINE_AD':str(machine)}),patch(
                'handoff.condor_runtime.completed',return_value=False),patch(
                'handoff.condor_runtime.vm_slot',return_value=nullcontext()),patch(
                'handoff.condor_runtime.free_bytes',return_value=2_000_000_000_000),patch(
                'handoff.condor_runtime.cgroup_limits',return_value=(None,None,None)),patch(
                'os.sched_getaffinity',return_value=set(range(32))),patch('os.sched_setaffinity') as affinity:
                self.assertEqual(runtime.sample(c,row(),api),0)
                bound,selected,executor=api.worker.call_args[0]
                self.assertEqual((bound['local_jobs'],bound['sample_cpus'],executor),(1,32,'condor'))
                self.assertEqual(bound['pipeline_env']['MFM_RESOURCE_RESERVATIONS'],'0')
                affinity.assert_called_once_with(0,list(range(32)))
                self.assertEqual(selected['sample_id'],'HG00706')

    def test_relocated_incomplete_sample_is_not_reused(self):
        from contextlib import nullcontext
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw);c=config(root);owner=root/'state/condor/owners/HG00706.json'
            owner.parent.mkdir(parents=True);owner.write_text(json.dumps({'host':'other-host'}))
            job=root/'job.ad';job.write_text('RequestCpus = 32\nRequestMemory = 229376\n')
            machine=root/'machine.ad';machine.write_text('Cpus = 32\nMemory = 240000\n')
            with patch.dict(os.environ,{'_CONDOR_JOB_AD':str(job),'_CONDOR_MACHINE_AD':str(machine)}),patch(
                'handoff.condor_runtime.completed',return_value=False),patch(
                'handoff.condor_runtime.vm_slot',return_value=nullcontext()),patch(
                'handoff.condor_runtime.free_bytes',return_value=2_000_000_000_000),patch(
                'handoff.condor_runtime.cgroup_limits',return_value=(None,None,None)):
                with self.assertRaisesRegex(ValueError,'다른 VM'):runtime.sample(c,row(),Mock())
            self.assertEqual(json.loads(owner.read_text())['host'],'other-host')

    def test_launch_activates_environment_from_code_directory(self):
        import sys
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw);code=root/'code';package=code/'handoff';package.mkdir(parents=True)
            (package/'__init__.py').write_text('')
            (package/'environment.sh').write_text('handoff_environment() { test -f handoff/environment.sh; }\n')
            (package/'condor_runtime.py').write_text('import os,sys,json;print(json.dumps([os.getcwd(),sys.argv[1:]]))\n')
            c=config(root);c['condor']['python']=sys.executable
            with patch('handoff.condor.shutil.which',return_value='condor_submit_dag'),patch(
                'handoff.condor.subprocess.run',return_value=subprocess.CompletedProcess([],0,'submitted to cluster 123.')):
                condor.submit(c,[row()],code)
            launch=root/'state/condor/launch.sh'
            result=subprocess.run(['bash',str(launch),'prepare'],cwd=root,text=True,capture_output=True)
            self.assertEqual(result.returncode,0,result.stderr)
            where,args=json.loads(result.stdout)
            self.assertEqual(where,str(code))
            self.assertEqual(args[-1],'prepare')

    def test_unmodified_environment_outside_condor(self):
        env={'MFM_CPU_BUDGET':'16'}
        self.assertIs(runtime.enforce_environment({},env),env)


if __name__=='__main__':unittest.main()
