"""Illumina mapper와 duplicate 복원의 성공 뒤에만 정렬 CPU를 반환함."""
import json
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from integrate_wgs_rna.personal_realign import write_illumina_paired_realign_script
from integrate_wgs_rna.realign.config import PersonalRealignConfig,PreparedPairedInput


@unittest.skipUnless(shutil.which('samtools'),'samtools가 필요함')
class IlluminaStreamTests(unittest.TestCase):
    def run_script(self,root,mapper_code,duplicate_code=None):
        (root/'leases').mkdir();lease=root/'leases/stage.json'
        row={'cpus':16,'memory_bytes':128*1024**3,'realign_phase':'align_restore_sort_qc',
             'hap_resources':{'1':{'cpus':8,'memory_bytes':64*1024**3},'2':{'cpus':8,'memory_bytes':64*1024**3}}}
        lease.write_text(json.dumps(row));sam=root/'mapped.sam'
        sam.write_text('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\nr\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tOD:i:0\tHP:i:1\n')
        mapper=root/'mem';mapper.write_text('cat '+str(sam)+'\ncat >/dev/null\nexit '+str(mapper_code)+'\n')
        config=PersonalRealignConfig(cohort='test',output_root=root,sample_list=None,samples=['S'],chroms=['chr1'],
            sequence_variant_policy='snv_indel',dataset_role='test',platform='illumina',threads=8,sort_threads=1,
            sort_mem='8M',output_format='bam',illumina_aligner='bwa-mem2',
            bwa_mem2_bin=shutil.which('bash'),samtools_bin=shutil.which('samtools'))
        prepared=PreparedPairedInput(root/'source.bam','all_to_both',{},name_collated=True)
        output=root/'out.bam';script=write_illumina_paired_realign_script(config,'S',1,prepared,root/'ref.fa',output,root,root,{'index_prefix':'unused'})
        lines=script.read_text().splitlines();locations=[i for i,v in enumerate(lines) if v.startswith('"$SAMTOOLS" fastq')]
        self.assertEqual(len(locations),1);lines[locations[0]]='printf "" '+chr(92);script.write_text('\n'.join(lines)+'\n')
        if duplicate_code is not None:
            failed=root/'failed_duplicate.py';failed.write_text('import sys\nsys.stdin.read()\nsys.exit('+str(duplicate_code)+')\n')
            lines=[('DUP_FILTER='+str(failed)) if x.startswith('DUP_FILTER=') else x for x in lines]
            script.write_text('\n'.join(lines)+'\n')
        env=dict(os.environ,MFM_CPU_POOL_LEASE_FILE=str(lease),PYTHONPATH=str(Path(__file__).resolve().parents[1]/'src'))
        done=subprocess.run(['bash',str(script)],cwd=root,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        return done,output,json.loads(lease.read_text()),row

    def test_success_releases_cpu_and_preserves_sort_and_sibling_ram(self):
        with tempfile.TemporaryDirectory() as raw:
            done,output,after,before=self.run_script(Path(raw),0)
            self.assertEqual(done.returncode,0,done.stderr.decode());self.assertTrue(output.is_file())
            self.assertEqual(after['hap_resources']['1']['phase'],'sort_output_tail')
            self.assertEqual(after['cpus'],11);self.assertEqual(after['memory_bytes'],before['memory_bytes'])
            self.assertEqual(after['hap_resources']['2'],before['hap_resources']['2'])

    def test_mapper_error_does_not_publish_or_release(self):
        with tempfile.TemporaryDirectory() as raw:
            done,output,after,before=self.run_script(Path(raw),42)
            self.assertNotEqual(done.returncode,0);self.assertFalse(output.exists());self.assertEqual(after,before)
            self.assertIn(b'42',done.stderr)

    def test_duplicate_error_does_not_publish_or_release(self):
        with tempfile.TemporaryDirectory() as raw:
            done,output,after,before=self.run_script(Path(raw),0,43)
            self.assertNotEqual(done.returncode,0);self.assertFalse(output.exists());self.assertEqual(after,before)
            self.assertIn(b'0 43',done.stderr)


if __name__=='__main__':unittest.main()
