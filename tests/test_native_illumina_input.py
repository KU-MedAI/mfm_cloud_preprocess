"""입력 routing/통계의 read·태그·순서·실패·CPU 계약을 기존 경로와 대조함."""
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import pysam
from integrate_wgs_rna import personal_realign
from integrate_wgs_rna.record_stats_parallel import native_tool, NativeUnavailable
from integrate_wgs_rna.realign import native_input
from integrate_wgs_rna.realign.input_metrics import METRIC_KEYS, metric_plan
from integrate_wgs_rna.realign.qc import add_alignment_input_metrics, _add_alignment_input_metrics_serial


def read(name, flag, position, tags=()):
    value = pysam.AlignedSegment()
    value.query_name, value.flag = name, flag
    value.query_sequence = 'ACGT'*25
    value.query_qualities = [30]*100
    value.reference_id, value.reference_start = (0, position) if position >= 0 else (-1, -1)
    value.cigarstring = '100M' if position >= 0 else None
    value.mapping_quality = 60
    for key, item, kind in tags:
        value.set_tag(key, item, value_type=kind)
    return value


class NativeIlluminaInputTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            native_tool('illumina_input')
        except NativeUnavailable as error:
            raise unittest.SkipTest(str(error))

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.path = self.root/'source.bam'
        self.header = {'HD':{'VN':'1.6'},'SQ':[{'SN':'chr1','LN':10000}]}

    def tearDown(self):
        self.temp.cleanup()

    def write(self, rows, *, indexed=False):
        with pysam.AlignmentFile(str(self.path), 'wb', header=self.header) as output:
            for item in rows:output.write(item)
        if indexed:pysam.index(str(self.path))

    def decoded(self, path):
        with pysam.AlignmentFile(str(path), 'rb') as source:
            return str(source.header), [r.to_string() for r in source]

    def test_region_routing_preserves_every_record_tag_and_order(self):
        self.write([
            read('a', 64|1024, 10, [('HP',1,'i'),('OD','old','Z'),('ZZ','keep','Z')]),
            read('b', 128, 20, [('HP',2,'i')]),
            read('c', 64, 30, [('HP',7,'i')]),
            read('d', 128, 40),
            read('placed_unmapped', 4|64, 50),
            read('secondary', 256|64, 60, [('HP','bad','Z')]),
            read('supplementary', 2048|128, 70),
            read('unplaced', 4|64|1024, -1, [('XU','old','Z'),('OD',7,'i')]),
            read('unplaced2', 4|128, -1)], indexed=True)
        for region in ['chr1','*']:
            for include in [False,True]:
                for collect in [False,True]:
                    for policy in ['preserve_source','recompute']:
                        with self.subTest(region=region,include=include,collect=collect,policy=policy):
                            old, new = self.root/'old.bam', self.root/'new.bam'
                            args = (str(self.path),'',region,str(new),include,collect,policy)
                            actual = native_input.route_region(args)
                            self.assertIsNotNone(actual)
                            with patch.object(native_input,'route_region',return_value=None):
                                expected = personal_realign._route_illumina_region((*args[:3],str(old),*args[4:]))
                            self.assertEqual(actual,expected)
                            self.assertEqual(self.decoded(new),self.decoded(old))

    def test_native_qname_metrics_match_first_mates_and_discard_rules(self):
        rows = []
        for i in range(20):
            rows += [read(f'p{i}',64,10,[('HP',1,'i'),('OD',1,'i')]),
                     read(f'p{i}',64,10,[('XU','unused','Z')]),
                     read(f'secondary{i}',256|64,10),
                     read(f'p{i}',128,10,[('XU',1,'i'),('OD',2,'i')]),
                     read(f'p{i}',192,10),read(f'one{i}',128,10,[('OD','unused','Z')]),
                     read(f'other{i}',0,10),read(f'supp{i}',2048|128,10),
                     read(f'u{i}',64,10,[('HP',8,'i')]),read(f'u{i}',128,10)]
        self.write(rows)
        expected = {}
        _add_alignment_input_metrics_serial(self.path, expected, threads=0)
        plan = metric_plan(self.path, 0)
        actual, execution = native_input.input_metrics(self.path,plan)
        self.assertEqual(actual,expected)
        self.assertLessEqual(execution['native_thread_limit'],plan['cpu_budget'])
        self.assertLessEqual(execution['estimated_peak_rss_bytes'],plan['ram_budget_bytes'])
        # threshold만 확장해 자동 호출의 stats 게시도 검사함.
        original = metric_plan
        with patch('integrate_wgs_rna.realign.input_metrics.metric_plan',
                   side_effect=lambda *a,**k:dict(original(*a,**k),input_bytes=64<<20)):
            output = {}
            add_alignment_input_metrics(self.path,output)
        self.assertEqual({k:output[k] for k in METRIC_KEYS},expected)
        self.assertEqual(output['input_metrics_execution']['mode'],'single_pass_qname_bam')

    def test_special_aux_returns_to_python_and_input_errors_remain_errors(self):
        self.write([read('p',64,10,[('HP',1.9,'f'),('OD','1','Z')]),read('p',128,10)])
        self.assertIsNone(native_input.input_metrics(self.path,metric_plan(self.path,0)))
        old = {};_add_alignment_input_metrics_serial(self.path,old,threads=0)
        self.assertEqual(old['alignment_input_hp1'],1)
        self.assertEqual(old['alignment_input_duplicate'],1)
        self.write([read('p',64,10,[('XU','bad','Z')]),read('p',128,10)])
        plan=metric_plan(self.path,0)
        with patch('integrate_wgs_rna.realign.input_metrics.metric_plan',return_value=dict(plan,input_bytes=64<<20)):
            actual={'preserved':17}
            with self.assertRaises(ValueError):add_alignment_input_metrics(self.path,actual)
            self.assertEqual(actual,{'preserved':17})

    def test_fallback_is_limited_to_unavailable_or_compatible_tags(self):
        self.write([read('p',64,10),read('p',128,10)])
        with patch.object(native_input,'native_tool',side_effect=NativeUnavailable('compiler unavailable')):
            self.assertIsNone(native_input.input_metrics(self.path,metric_plan(self.path,0)))
        self.path.write_bytes(self.path.read_bytes()[:-28])
        with self.assertRaisesRegex(RuntimeError,'EOF'):
            native_input.input_metrics(self.path,metric_plan(self.path,0))

    def test_route_compatible_aux_uses_existing_python_rules(self):
        self.write([read('p',64,10,[('HP',1.9,'f')])],indexed=True)
        args=(str(self.path),'','chr1',str(self.root/'result.bam'),True,True,'preserve_source')
        self.assertIsNone(native_input.route_region(args))
        actual=personal_realign._route_illumina_region(args)
        self.assertEqual(actual['routed_hp1'],1)

    def test_cram_reference_routing_matches_python_records(self):
        ref=self.root/'ref.fa'
        ref.write_text('>chr1\n'+'ACGT'*2500+'\n')
        pysam.faidx(str(ref))
        self.write([read('p',64|1024,10,[('HP',1,'i')]),read('p',128,20,[('HP',2,'i')]),
                    read('u',4|64,-1)])
        source=self.root/'source.cram'
        with pysam.AlignmentFile(str(self.path),'rb') as inp:
            with pysam.AlignmentFile(str(source),'wc',header=inp.header,reference_filename=str(ref)) as out:
                for item in inp:out.write(item)
        pysam.index(str(source))
        for region in ['chr1','*']:
            old,new=self.root/'old.bam',self.root/'new.bam'
            task=(str(source),str(ref),region,str(new),True,True,'preserve_source')
            actual=native_input.route_region(task)
            self.assertIsNotNone(actual)
            with patch.object(native_input,'route_region',return_value=None):
                expected=personal_realign._route_illumina_region((*task[:3],str(old),*task[4:]))
            self.assertEqual(actual,expected)
            self.assertEqual(self.decoded(new),self.decoded(old))

    def test_native_source_changes_invalidate_prepared_cache_implementation(self):
        from integrate_wgs_rna.realign import prepared_cache
        base=self.root/'code'
        (base/'realign').mkdir(parents=True)
        (base/'native').mkdir()
        (base/'personal_realign.py').write_text('# source\n')
        (base/'realign/prepared_cache.py').write_text('# cache\n')
        cpp=base/'native/illumina_input.cpp'
        cpp.write_text('// version1\n')
        with patch.object(prepared_cache,'__file__',str(base/'realign/prepared_cache.py')):
            before=prepared_cache.implementation_digest()
            cpp.write_text('// version2\n')
            self.assertNotEqual(before,prepared_cache.implementation_digest())

    @unittest.skipUnless(shutil.which('samtools'),'samtools가 필요함')
    def test_routing_collation_fastq_keeps_mate_selection_and_aux_comments(self):
        rows=[]
        for i in range(40):
            rows.extend([read(f'p{i}',64|1024,10,[('HP',1,'i')]),
                         read(f'p{i}',128,20,[('HP',2,'i')])])
        rows.extend([read('extra',64,30),read('extra',64,40,[('HP',2,'i')]),
                     read('extra',128,50),read('singleton',64,60)])
        self.write(sorted(rows,key=lambda item:item.reference_start),indexed=True)
        outputs=[]
        for mode in ['old','new']:
            path=self.root/(mode+'.bam')
            task=(str(self.path),'','chr1',str(path),True,True,'preserve_source')
            if mode=='old':
                with patch.object(native_input,'route_region',return_value=None):
                    personal_realign._route_illumina_region(task)
            else:self.assertIsNotNone(native_input.route_region(task))
            collated=self.root/(mode+'.collated.bam')
            subprocess.run(['samtools','collate','-@','0','-l','1','-o',str(collated),str(path)],check=True)
            out=subprocess.run(['samtools','fastq','-@','0','-T','HP,PS,XU,OD','-0','/dev/null',
                                '-s','/dev/null','-n','-o','-',str(collated)],capture_output=True,check=True)
            outputs.append(out.stdout)
        self.assertEqual(outputs[0],outputs[1])
        self.assertEqual(outputs[0].count(b'\n'),82*4)


if __name__ == '__main__':unittest.main()
