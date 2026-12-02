"""같은 BAM/CRAM의 모든 출력 QC 통계와 손상·특수 태그 처리를 대조함."""
import itertools
import random
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pysam
from integrate_wgs_rna.realign.output_scan import (
    _measured_partition, _scan_output_partition, _scan_output_partition_native,
)
from integrate_wgs_rna.record_stats_parallel import NativeUnavailable, native_tool


class NativeOutputTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:native_tool('output_stats')
        except NativeUnavailable as error:raise unittest.SkipTest(str(error))

    def fixture(self,root,suffix='bam',tag=None):
        ref=root/'ref.fa';ref.write_text('>chr1\n'+'ACGT'*2500+'\n>chr2\n'+'TGCA'*2500+'\n')
        pysam.faidx(str(ref))
        header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':10000},{'SN':'chr2','LN':10000}]}
        output=root/('reads.'+suffix);rng=random.Random(261130)
        kwargs={'reference_filename':str(ref),'format_options':[b'seqs_per_slice=10',b'slices_per_container=1']} if suffix=='cram' else {}
        with pysam.AlignmentFile(str(output),'wc' if suffix=='cram' else 'wb',header=header,**kwargs) as dest:
            for tid in [0,1,-1]:
                for i in range(80):
                    read=pysam.AlignedSegment(dest.header);read.query_name=f'read_{tid}_{i}'
                    flag=rng.randrange(4096)
                    if tid==-1:flag|=4
                    read.flag=flag;read.reference_id=tid;read.reference_start=i*3 if tid>=0 else -1
                    read.next_reference_id=(i%2) if tid>=0 else -1;read.next_reference_start=i*4 if tid>=0 else -1
                    read.mapping_quality=i%7;read.query_sequence='ACGT'*10
                    read.query_qualities=pysam.qualitystring_to_array('I'*40)
                    if not flag&4:read.cigarstring='40M'
                    read.set_tag('NM',i%4);read.set_tag('HP',i%4);read.set_tag('OD',i%2)
                    if i%3==0:read.set_tag('XU',1)
                    if tag is not None and i==0 and tid==0:
                        read.flag=0;read.cigarstring='40M';read.set_tag(*tag)
                        if tag[0]=='HP':read.set_tag('XU',0)
                    dest.write(read)
        return output,ref

    def test_native_matches_all_bam_and_cram_flags_tags_and_regions(self):
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw)
            for suffix in ['bam','cram']:
                output,ref=self.fixture(root,suffix);pysam.index(str(output))
                index=Path(str(output)+('.crai' if suffix=='cram' else '.bai'));before=index.read_bytes()
                for regions,decode in itertools.product([None,[],['chr1'],['chr2','*'],['chr1','chr2','*']],[0,3]):
                    with self.subTest(suffix=suffix,regions=regions,decode=decode):
                        expected=_scan_output_partition(str(output),str(ref),regions,decode)
                        counts,flags,stats=_scan_output_partition_native(str(output),str(ref),regions,decode)
                        self.assertEqual((counts,flags),expected)
                        if regions!=[]:self.assertEqual(stats['backend'],'native')
                self.assertEqual(index.read_bytes(),before)

    def test_special_numeric_tags_keep_python_conversion_semantics(self):
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw)
            for tag in [('HP',1.5,'f'),('HP','1_0','Z'),('XU','1','Z'),('NM',2.5,'f')]:
                with self.subTest(tag=tag):
                    output,ref=self.fixture(root,tag=tag)
                    counts,flags,stats=_scan_output_partition_native(str(output),str(ref),None,0)
                    self.assertEqual((counts,flags),_scan_output_partition(str(output),str(ref),None,0))
                    self.assertEqual(stats['backend'],'python_tag_compatibility')

    def test_invalid_numeric_tag_still_fails(self):
        with tempfile.TemporaryDirectory() as raw:
            output,ref=self.fixture(Path(raw),tag=('NM','invalid','Z'))
            with self.assertRaises(ValueError):_scan_output_partition_native(str(output),str(ref),None,0)

    def test_truncated_bam_and_cram_fail(self):
        with tempfile.TemporaryDirectory() as raw:
            root=Path(raw)
            for suffix in ['bam','cram']:
                output,ref=self.fixture(root,suffix)
                with output.open('r+b') as stream:stream.truncate(output.stat().st_size-28)
                with self.assertRaises(RuntimeError):_scan_output_partition_native(str(output),str(ref),None,0)

    def test_unavailable_native_preserves_python_fallback(self):
        with tempfile.TemporaryDirectory() as raw:
            output,ref=self.fixture(Path(raw))
            with patch('integrate_wgs_rna.record_stats_parallel.native_tool',side_effect=NativeUnavailable('검사')):
                counts,flags,stats=_measured_partition(str(output),str(ref),None,0)
            self.assertEqual((counts,flags),_scan_output_partition(str(output),str(ref),None,0))
            self.assertEqual(stats['backend'],'python')

    def test_native_execution_unavailable_preserves_python_fallback(self):
        with tempfile.TemporaryDirectory() as raw:
            output,ref=self.fixture(Path(raw))
            with patch('integrate_wgs_rna.record_stats_parallel.native_tool',return_value=Path(raw)/'missing_tool'):
                counts,flags,stats=_measured_partition(str(output),str(ref),None,0)
            self.assertEqual((counts,flags),_scan_output_partition(str(output),str(ref),None,0))
            self.assertEqual(stats['backend'],'python')


if __name__=='__main__':unittest.main()
