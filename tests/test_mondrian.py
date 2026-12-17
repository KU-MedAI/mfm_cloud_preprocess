"""실제 소형 파일로 경로 분리·공유 게시·회수 계약을 검사함. 유전체 실측 아님."""
from pathlib import Path
import copy
import importlib.util
import json
import os
import shutil
import tempfile
import unittest
from unittest.mock import patch,Mock
from handoff import cli,condor,condor_runtime,condor_storage as storage,condor_publish as pub,condor_space as space
from handoff import nas_transfer as nas,archive_receipt
from tools.configure_mondrian import build
from tools.package_paths import json_at,digest
from integrate_wgs_rna.pileup_features.schema import FEATURE_SET


def save(p,value):
    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(value)+'\n')


def setup_config(base):
    c=build(str(base/'shared'),str(base/'local'),'/opt/conda/envs/jj_mfm/bin/python',
            confirm_shared=True,confirm_slot=True)
    c.update(selection_fingerprint='a'*64,selection_target='azure_main',sample_cpus=32,local_jobs=1)
    c['condor'].update(shared_min_free_bytes=32,shared_work_bytes=1,scratch_min_free_bytes=32)
    for name in ['data_root','output_root','state_root','bundled_assets_root']:Path(c[name]).mkdir(parents=True)
    save(Path(c['state_root'])/'references.json',{'ncbi':str(base/'shared/common/ref.fa')})
    save(Path(c['state_root'])/'condor/common_resources.json',{})
    save(Path(c['state_root'])/'condor/common_resources_meta.json',{})
    return c


def row(name='S1'):
    return dict(sample_id=name,data_group='wgs',project_id='P',cohort='P',read_type='short_read',
                platform='illumina',rna_path='',estimated_model_bytes='1000',wgs_input_bytes='10')


def fixture(root,sample='S1'):
    root=Path(root);layout=root/'compact/layout';records={};chroms={}
    for index in range(1,23):
        chrom='chr'+str(index);contig=layout/chrom;contig.mkdir(parents=True)
        for name in ['hap_sequence.zarr','pileup.zarr']:
            (contig/name).mkdir();(contig/name/'.zgroup').write_text('{"zarr_format":2}')
            (contig/name/'0').write_bytes(bytes([index])*32)
        (contig/'windows.tsv').write_text('start\tend\n0\t32\n')
        records[chrom]=dict(contig=chrom,status='pass');chroms[chrom]='pass'
    save(layout/'manifest.json',dict(status='complete',validation_level='full',wgs_payload='pileup_feature',records=records))
    save(root/'qc/stage12_trace/all_to_both/trace_manifest.json',
         dict(status='pass',contigs=chroms,compact_root=str(layout)))
    report=dict(sample=sample,mode='wgs',status='pass',failed_checks=[],wgs_payload='pileup_feature',pileup_feature_set=FEATURE_SET)
    save(root/'qc/final_package_validation.json',report)
    post=dict(schema='mfm_delivery_final_validation_v1',sample=sample,mode='wgs',status='pass',errors=[])
    save(root/'qc/delivery_final_validation.json',post)
    save(root/'metadata/cleanup_completed.json',dict(schema='mfm_delivery_cleanup_v1',sample=sample,mode='wgs',dry_run=False,
         status='complete',post_cleanup_validation=post))
    save(root/'metadata/window_policy.json',dict(storage_policy='annotated_acgtn_v1'))
    save(root/'metadata/sample.json',dict(sample_id=sample,layout_name='layout',hap_read_mode='all_to_both',
        sequence_variant_policy='snv_indel',dataset_role='pre_training',read_type='short_read'))


class MondrianTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.base=Path(self.temp.name);self.c=setup_config(self.base);self.row=row()

    def source(self):return self.base/'source/S1'
    def target(self):return cli.sample_root(self.c,self.row)

    def test_unconfigured_template_cannot_accidentally_run(self):
        p=Path(cli.ROOT)/'condor/mondrian.example.json'
        with self.assertRaisesRegex(ValueError,'실제 경로가 미정'):cli.load_config(p,executor='condor')

    def test_generated_paths_are_user_selected_and_no_vm_paths_are_assumed(self):
        c=build('/provider/team/shared','/provider/local/jobdata','/envs/jj_mfm/bin/python')
        self.assertEqual(c['data_root'],'/provider/team/shared/common/cache')
        self.assertEqual(c['output_root'],'/provider/team/shared/final_pileup')
        self.assertFalse(c['condor']['shared_filesystem_confirmed'])
        self.assertFalse(c['condor']['one_slot_per_vm_confirmed'])
        with self.assertRaises(ValueError):build('relative','/local','/python')
        with self.assertRaises(ValueError):build('/shared','/shared/nested','/python')

    def test_profile_rejects_rna_and_misplaced_common_paths(self):
        with self.assertRaises(ValueError):storage.validate_rows([{**self.row,'rna_path':'rna/S1.bam'}])
        c=copy.deepcopy(self.c);c['data_root']=str(self.base/'outside')
        with self.assertRaises(ValueError):storage.configured(c)

    def test_private_config_keeps_every_personal_area_local(self):
        local=storage.private_config(self.c,self.row)
        base=storage.local_paths(self.c,self.row)
        for key in ['data_root','output_root','state_root']:
            self.assertTrue(base in Path(local[key]).parents)
        self.assertEqual(local['bundled_assets_root'],self.c['bundled_assets_root'])
        self.assertEqual(local['pipeline_env']['MFM_SCRATCH_ROOT'],'')
        self.assertEqual(local['local_jobs'],1)
        self.assertTrue(local['remove_owned_raw_inputs'])
        self.assertEqual(cli.sample_root(local,self.row),base/'output/wgs/P/S1')
        self.assertEqual(self.target(),Path(self.c['output_root'])/'short_read_pileup/wgs_only/P/S1')
        self.assertEqual(self.c['data_root'],str(self.base/'shared/common/cache'))

    def test_common_input_routes_directly_to_shared_and_cannot_fall_back(self):
        common=Path(self.c['data_root'])/'public_vcf/joint.vcf.gz';common.parent.mkdir();common.write_bytes(b'common')
        save(Path(self.c['state_root'])/'condor/common_resources.json',{'public_vcf/joint.vcf.gz':str(common)})
        stat=common.stat()
        save(Path(self.c['state_root'])/'condor/common_resources_meta.json',{'public_vcf/joint.vcf.gz':[stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns,stat.st_ino]})
        local=storage.private_config(self.c,self.row)
        resource=dict(path='public_vcf/joint.vcf.gz',shared=True)
        self.assertTrue(storage.resource_prepared(local,resource))
        self.assertEqual(resource['bundled_path'],str(common))
        self.assertFalse((Path(local['data_root'])/'public_vcf/joint.vcf.gz').exists())
        with self.assertRaises(ValueError):storage.resource_prepared(local,dict(path='other.vcf.gz',shared=True))
        private=storage.common_path(local,'wgs/P/S1/raw.bam')
        self.assertTrue(Path(local['data_root']) in private.parents)

    def test_missing_or_foreign_owner_blocks_local_deletion(self):
        local=storage.private_config(self.c,self.row);base=Path(local['_mondrian_local_base'])
        raw=base/'input/raw';raw.write_bytes(b'keep')
        value=json.loads((base/'.mondrian_owner.json').read_text());value['sample']='OTHER'
        save(base/'.mondrian_owner.json',value)
        with self.assertRaises(ValueError):storage.cleanup_private(self.c,local,self.row,published=True)
        self.assertEqual(raw.read_bytes(),b'keep')

    def test_publish_preserves_all_payload_and_qc_bytes_and_original_provenance(self):
        fixture(self.source());before={r:digest(p) for p,r in pub._files(self.source())}
        value=pub.publish(self.c,self.row,self.source(),self.target())
        self.assertEqual(value['status'],'ready');pub.validate_published(self.target(),files=True)
        self.assertEqual(before,{r:digest(self.target()/r) for r in before})
        stored=json.loads((self.target()/'qc/stage12_trace/all_to_both/trace_manifest.json').read_text())
        self.assertEqual(stored['compact_root'],str(self.source()/'compact/layout'))
        resolved=json_at(self.target()/'qc/stage12_trace/all_to_both/trace_manifest.json')
        self.assertEqual(resolved['compact_root'],str(self.target()/'compact/layout'))
        self.assertTrue(self.source().exists())
        self.assertFalse((self.target()/'input').exists())

    def test_publish_is_idempotent_but_different_execution_cannot_overwrite(self):
        fixture(self.source());first=pub.publish(self.c,self.row,self.source(),self.target())
        again=pub.publish(self.c,self.row,self.source(),self.target())
        self.assertEqual(again['created'],first['created'])
        c=copy.deepcopy(self.c);c['run_id']='different'
        with self.assertRaises(ValueError):pub.publish(c,self.row,self.source(),self.target())

    def test_partial_copy_failure_preserves_source_and_does_not_publish(self):
        fixture(self.source());real=pub.digest
        def fail(path):
            if '.incoming' in Path(path).parts and Path(path).name=='0':raise ValueError('본문 손상 모의')
            return real(path)
        with patch.object(pub,'digest',side_effect=fail):
            with self.assertRaises(ValueError):pub.publish(self.c,self.row,self.source(),self.target())
        self.assertFalse(self.target().exists());self.assertTrue((self.source()/'compact').is_dir())
        pub.publish(self.c,self.row,self.source(),self.target())
        pub.validate_published(self.target(),files=True)

    def test_qc_failure_or_extra_intermediate_cannot_publish(self):
        fixture(self.source());save(self.source()/'qc/final_package_validation.json',dict(status='fail'))
        with self.assertRaises(ValueError):pub.publish(self.c,self.row,self.source(),self.target())
        self.assertFalse(self.target().exists())

    def test_hash_or_path_tampering_is_rejected(self):
        fixture(self.source());pub.publish(self.c,self.row,self.source(),self.target())
        (self.target()/'qc/final_package_validation.json').write_text('{}')
        with self.assertRaises(ValueError):pub.validate_published(self.target(),files=True)

    def test_shared_high_low_thresholds_keep_hysteresis(self):
        c=copy.deepcopy(self.c);c['condor'].update(completed_high_bytes=100,completed_low_bytes=50)
        with patch('handoff.condor_runtime.free_bytes',return_value=10**9):
            space.update(c,self.row,phase='ready',written_bytes=100)
            with self.assertRaises(condor_runtime.Deferred):space.admit(c,row('S2'))
            space.update(c,self.row,phase='ready',written_bytes=60)
            with self.assertRaises(condor_runtime.Deferred):space.admit(c,row('S2'))
            space.update(c,self.row,phase='ready',written_bytes=50)
            self.assertEqual(space.admit(c,row('S2')),0)

    def test_ready_bytes_are_not_double_reserved_and_release_keeps_publication(self):
        c=copy.deepcopy(self.c)
        with patch('handoff.condor_runtime.free_bytes',return_value=1100):
            space.update(c,self.row,phase='ready',written_bytes=90)
            # 1100-32 > 신규1001. 이미 df에 반영된 ready90을 다시 빼지 않음.
            self.assertEqual(space.admit(c,row('S2')),0)
        self.assertEqual(space.release(c,self.row,0),0)
        ledger=json.loads(space._path(c).read_text())
        self.assertEqual(ledger['entries'][space._entry(c,self.row)]['phase'],'ready')
        space.archived(c,self.row)
        self.assertEqual(json.loads(space._path(c).read_text())['entries'][space._entry(c,self.row)]['written_bytes'],0)

    def test_worker_failure_keeps_local_inputs_and_never_records_success(self):
        def worker(c,r,executor):
            (Path(c['data_root'])/'raw.bam').write_bytes(b'keep');return 1
        with patch.object(cli,'worker',side_effect=worker):self.assertEqual(storage.run(self.c,self.row,cli),1)
        local=storage.local_paths(self.c,self.row)
        self.assertTrue((local/'input/raw.bam').exists());self.assertFalse(self.target().exists())
        self.assertEqual(json.loads((Path(self.c['state_root'])/'samples/S1.json').read_text())['status'],'failed')

    def test_open_local_file_blocks_cleanup(self):
        local=storage.private_config(self.c,self.row)
        p=Path(local['data_root'])/'raw.bam';p.write_bytes(b'raw')
        with p.open('rb'):
            with self.assertRaisesRegex(ValueError,'열려'):storage.cleanup_private(self.c,local,self.row)
        self.assertTrue(p.exists())

    def test_personal_intermediate_is_never_published(self):
        fixture(self.source());(self.source()/'realigned').mkdir()
        (self.source()/'realigned/raw.bam').write_bytes(b'raw')
        with self.assertRaises(ValueError):pub.publish(self.c,self.row,self.source(),self.target())
        self.assertFalse(self.target().exists())

    def test_corrupt_model_chunk_is_detected(self):
        fixture(self.source());pub.publish(self.c,self.row,self.source(),self.target())
        (self.target()/'compact/layout/chr1/pileup.zarr/0').write_bytes(b'x'*32)
        with self.assertRaises(ValueError):pub.validate_published(self.target(),files=True)

    def test_local_payload_cleanup_can_resume_after_publication(self):
        calls=[]
        def opened(paths):
            calls.append(1)
            return [] if len(calls)==1 else [dict(pid=1,path='mock')]
        def worker(c,r,executor):
            fixture(cli.sample_root(c,r));return 0
        with patch.object(cli,'worker',side_effect=worker),patch('handoff.completion_cleanup._opened',side_effect=opened):
            with self.assertRaises(ValueError):storage.run(self.c,self.row,cli)
        self.assertTrue((self.target()/'compact').is_dir())
        self.assertTrue(condor_runtime.completed(self.c,self.row,cli))
        # 시험용 tmpfs의 물리FS 판정만 모의하고 삭제/영수증 검사는 실제 파일로 수행함.
        with patch('handoff.local_scratch._filesystem',return_value='ext4'):
            storage.reconcile_local(self.c,self.row)
        self.assertFalse((storage.local_paths(self.c,self.row)/'output').exists())

    def test_prepare_fetches_common_once_without_personal_download(self):
        c=copy.deepcopy(self.c);c['condor']['common_prepare_reserve_bytes']=32
        shared=dict(path='public_vcf/joint.vcf.gz',shared=True,url='file:///common')
        private=dict(path='wgs/P/S1/raw.bam',shared=False,url='file:///personal')
        api=Mock(ROOT=Path(cli.ROOT));api.sample_resources.return_value=[shared,private]
        def fetch(resource,data,state,threads):
            target=Path(data)/resource['path'];target.parent.mkdir(parents=True,exist_ok=True)
            target.write_bytes(b'common');return target
        with patch('handoff.resume.sample_downloads',side_effect=lambda c,r,rs:rs),patch(
            'handoff.bundled_assets.get',return_value=None),patch('handoff.downloads.fetch_or_index',side_effect=fetch) as download:
            storage.prepare(c,[self.row,row('S2')],api)
        self.assertEqual(download.call_count,1)
        self.assertEqual(download.call_args[0][0]['url'],'file:///common')
        self.assertFalse((Path(c['data_root'])/'wgs').exists())
        local=storage.private_config(c,self.row);resource=copy.deepcopy(shared)
        storage.resource_prepared(local,resource)
        Path(resource['bundled_path']).write_bytes(b'changed')
        with self.assertRaises(ValueError):storage.resource_prepared(local,copy.deepcopy(shared))

    def test_old_root_overrides_cannot_redirect_personal_output(self):
        local=storage.private_config(self.c,self.row);local['_condor_allocation']={'cluster':1,'process':0}
        local['pipeline_env'].update(MFM_CPU_POOL_DIR=str(self.base/'local/pool'),MFM_CPU_BUDGET='32',
            MFM_SAMPLE_CPU_BUDGET='32',MFM_RAM_LIMIT_BYTES='1024',MFM_LOCAL_JOBS='1',MFM_CPU_ALLOCATION_MODE='fixed_sample',
            MFM_RESOURCE_RESERVATIONS='0')
        env=condor_runtime.enforce_environment(local,{'INPUT_ROOT':'/wrong/shared','OUTPUT_ROOT':'/wrong/shared','PIPELINE_MANIFEST':'/wrong/file'})
        self.assertEqual(env['INPUT_ROOT'],local['data_root'])
        self.assertEqual(env['OUTPUT_ROOT'],local['output_root'])
        self.assertTrue(env['PIPELINE_MANIFEST'].startswith(local['state_root']))

    def test_unverified_package_move_does_not_claim_training_eligibility(self):
        fixture(self.source());pub.publish(self.c,self.row,self.source(),self.target())
        unknown=self.base/'unknown/final_pileup/short_read_pileup/wgs_only/P/S1'
        unknown.parent.mkdir(parents=True);shutil.copytree(self.target(),unknown)
        from tools.package_paths import receipt
        with self.assertRaises(ValueError):receipt(unknown)

    def successful_run(self):
        def worker(c,r,executor):
            self.assertEqual(executor,'condor')
            fixture(cli.sample_root(c,r))
            (Path(c['data_root'])/'raw.bam').write_bytes(b'raw')
            (Path(c['output_root'])/'_work').mkdir();(Path(c['output_root'])/'_work/tmp.bam').write_bytes(b'tmp')
            save(Path(c['state_root'])/'samples/S1.json',dict(sample='S1',status='success'))
            self.assertFalse((Path(self.c['state_root'])/'samples/S1.json').is_file() and json.loads((Path(self.c['state_root'])/'samples/S1.json').read_text())['status']=='success')
            return 0
        with patch.object(cli,'worker',side_effect=worker):self.assertEqual(storage.run(self.c,self.row,cli),0)

    def test_entire_local_compute_publish_cleanup_then_nas_commit(self):
        self.successful_run()
        base=storage.local_paths(self.c,self.row)
        self.assertFalse((base/'input').exists());self.assertFalse((base/'output').exists())
        self.assertTrue(self.target().is_dir())
        batch=nas.prepare(self.c,[self.row],self.base/'nas/final_pileup',batch_size=1)
        item=batch['samples'][0]
        self.assertTrue(item['catalog_snapshot']['training_eligible'])
        dst=Path(item['destination']);dst.parent.mkdir(parents=True);shutil.copytree(self.target(),dst)
        for line in Path(item['inventory_path']).read_text().splitlines():
            entry=json.loads(line);self.assertEqual(digest(dst/entry['path']),entry['sha256'])
        reply=dict(batch_id=batch['batch_id'],token=batch['token'],sample='S1',destination=item['destination'],
            inventory_sha256=item['inventory_sha256'],file_count=item['file_count'],total_bytes=item['total_bytes'],verification='sha256_all_files')
        done=nas.commit(self.c,[self.row],reply,remove_source=True)
        records=self.base/'nas/final_pileup/_transfer_records'/batch['batch_id']
        records.mkdir(parents=True)
        shutil.copy2(item['inventory_path'],records/'S1.files.jsonl')
        save(records/'S1.verified.json',reply)
        self.assertTrue(nas.catalog_snapshot(dst,'P')['training_eligible'])
        self.assertEqual(done['status'],'archived');self.assertFalse((self.target()/'compact').exists())
        self.assertTrue((dst/'compact').is_dir())
        ledger=json.loads(space._path(self.c).read_text())
        self.assertEqual(ledger['entries'][space._entry(self.c,self.row)]['phase'],'archived')
        self.assertTrue(condor_runtime.completed(self.c,self.row,cli))


if __name__=='__main__':unittest.main()
