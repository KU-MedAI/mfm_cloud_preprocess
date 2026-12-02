"""OD 태그 복원 결과가 기존 pysam 경로와 같음을 확인한다."""
import json
import os
import random
import subprocess
import sys
import unittest
from unittest.mock import patch
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "src/integrate_wgs_rna/restore_duplicate_flags.py"
SAMTOOLS = Path(sys.executable).parent / "samtools"
sys.path.insert(0, str(SCRIPT.parents[1]))
from integrate_wgs_rna.record_stats_parallel import native_tool, NativeUnavailable
SAM = (
    b"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n"
    b"a\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n"
    b"b\t16\tchr1\t11\t60\t4M\t*\t0\t0\tACGT\tIIII\tOD:i:1\tNM:i:1\n"
    b"c\t1024\tchr1\t12\t60\t4M\t*\t0\t0\tACGT\tIIII\tOD:i:0\n"
    b"d\t99\tchr1\t13\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\tOD:i:1\n"
)


class RestoreDuplicateFlagsTests(unittest.TestCase):
    def run_engine(self, mode, engine):
        return subprocess.run(
            [sys.executable, "-B", str(SCRIPT), "--mode", mode], input=SAM,
            capture_output=True, check=True,
            env={**os.environ, "MFM_DUP_RESTORE_ENGINE": engine})

    @staticmethod
    def records(stream):
        result = subprocess.run([str(SAMTOOLS), "view", "-h", "-"], input=stream,
                                capture_output=True, check=True)
        return [line for line in result.stdout.splitlines() if not line.startswith(b"@")]

    def test_두_모드의_레코드와_집계_일치(self):
        for mode in ("preserve_source", "none"):
            with self.subTest(mode=mode):
                old = self.run_engine(mode, "pysam")
                fast = self.run_engine(mode, "sam")
                self.assertEqual(self.records(old.stdout), self.records(fast.stdout))
                self.assertEqual(json.loads(old.stderr), json.loads(fast.stderr))
                self.assertEqual(json.loads(fast.stderr)["od_records"], 2)

    def test_원시_SAM을_samtools_sort가_읽음(self):
        stream = self.run_engine("preserve_source", "sam").stdout
        result = subprocess.run([str(SAMTOOLS), "sort", "-O", "BAM", "-o", "/dev/null", "-"],
                                input=stream, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr.decode())


class NativeDuplicateStreamTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:cls.tool = native_tool('restore_tags')
        except NativeUnavailable as error:raise unittest.SkipTest(str(error))

    def run_engine(self, data, mode, engine):
        return subprocess.run([sys.executable, '-B', str(SCRIPT), '--mode', mode], input=data,
                              capture_output=True, env=dict(os.environ, MFM_DUP_RESTORE_ENGINE=engine))

    def test_native_and_default_preserve_complete_sam_bytes_and_counts(self):
        for mode in ['preserve_source', 'none']:
            old = self.run_engine(SAM, mode, 'sam')
            for engine in ['native', 'auto']:
                with self.subTest(mode=mode, engine=engine):
                    new = self.run_engine(SAM, mode, engine)
                    self.assertEqual(new.returncode, 0, new.stderr)
                    self.assertEqual(new.stdout, old.stdout)
                    self.assertEqual(json.loads(new.stderr), json.loads(old.stderr))

    def test_empty_headers_crlf_missing_final_newline_and_repeated_od(self):
        for value in [b'', b'@HD\tVN:1.6\r\n', SAM.replace(b'\n', b'\r\n'),
                      SAM.rstrip(b'\n'), SAM.replace(b'OD:i:1', b'OD:i:1\tOD:Z:+001')]:
            for mode in ['preserve_source', 'none']:
                old = self.run_engine(value, mode, 'sam'); new = self.run_engine(value, mode, 'native')
                self.assertEqual(new.returncode, old.returncode, new.stderr)
                self.assertEqual(new.stdout, old.stdout)
                self.assertEqual(json.loads(new.stderr), json.loads(old.stderr))

    def test_random_flags_aux_bytes_integer_spelling_and_read_order_match(self):
        rng = random.Random(42)
        data = bytearray(SAM.split(b'a\t0\t', 1)[0])
        values = [b'1', b'01', b'+001', b'-1', b'0', b'2', b'1_0', b' 1 ', b'9'*100]
        for i in range(3000):
            name = f'@read{i}' if i%13 == 3 else f'read{i}'
            fields = [name.encode(), str(rng.randrange(65536)).encode(), b'chr1', b'1', b'60',
                      b'4M', b'*', b'0', b'0', b'ACGT', b'IIII', b'ZZ:Z:raw\xff', b'HP:i:2']
            if i%7 != 0:fields.append(b'OD:i:'+rng.choice(values))
            if i%19 == 0:fields.append(b'OD:Z:+1')
            fields.append(b'NM:i:0')
            data.extend(b'\t'.join(fields)+(b'\r\n' if i%3 == 0 else b'\n'))
        data = bytes(data).rstrip(b'\n')
        for mode in ['preserve_source', 'none']:
            old = self.run_engine(data, mode, 'sam'); new = self.run_engine(data, mode, 'native')
            self.assertEqual(new.returncode, 0, new.stderr)
            self.assertEqual(new.stdout, old.stdout)
            self.assertEqual(json.loads(new.stderr), json.loads(old.stderr))

    def test_invalid_od_and_invalid_flag_remain_failures(self):
        for value in [b'bad', b'1.0', b'', b'1__0', b'+_1']:
            data = SAM.replace(b'OD:i:1', b'OD:i:'+value)
            for engine in ['sam', 'native', 'auto']:
                result = self.run_engine(data, 'preserve_source', engine)
                self.assertNotEqual(result.returncode, 0)
        data = SAM.replace(b'b\t16\t', b'b\tinvalid\t')
        self.assertNotEqual(self.run_engine(data, 'preserve_source', 'native').returncode, 0)

    def test_only_pre_input_native_unavailability_falls_back(self):
        from integrate_wgs_rna import restore_duplicate_flags as module
        expected = dict(records=1, od_records=0, duplicate_flags_restored=0)
        with patch.dict(os.environ, MFM_DUP_RESTORE_ENGINE='auto'):
            with patch.object(module, 'native_tool', side_effect=module.NativeUnavailable('unavailable')), \
                    patch.object(module, 'restore_stream_sam', return_value=expected) as fallback:
                self.assertEqual(module.restore_stream('none'), expected); fallback.assert_called_once()
            with patch.object(module, 'native_tool', return_value=self.tool), \
                    patch.object(module.subprocess, 'Popen', side_effect=OSError('exec failed')), \
                    patch.object(module, 'restore_stream_sam', return_value=expected) as fallback:
                self.assertEqual(module.restore_stream('none'), expected); fallback.assert_called_once()
            with patch.object(module, 'native_tool', return_value=self.tool), \
                    patch.object(module.subprocess, 'Popen') as popen, \
                    patch.object(module, 'restore_stream_sam') as fallback:
                popen.return_value.communicate.return_value = (None, b'invalid input')
                popen.return_value.returncode = 1
                with self.assertRaisesRegex(RuntimeError, 'invalid input'):module.restore_stream('none')
                fallback.assert_not_called()

    def test_broken_output_fails_without_reporting_success(self):
        with open('/dev/full', 'wb') as full:
            result = subprocess.run([str(self.tool), '--sam-stream', 'preserve_source'],
                                    input=SAM*1000, stdout=full, stderr=subprocess.PIPE)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b'write failed', result.stderr)

    def test_cli_unavailable_cache_keeps_input_and_uses_python_before_reading(self):
        import tempfile
        with tempfile.TemporaryDirectory() as temporary:
            blocked = Path(temporary)/'file'; blocked.write_text('not a directory')
            expected = self.run_engine(SAM, 'preserve_source', 'sam')
            for engine in ['auto', 'native']:
                result = subprocess.run([sys.executable, '-B', str(SCRIPT), '--mode', 'preserve_source'],
                    input=SAM, capture_output=True,
                    env=dict(os.environ,MFM_DUP_RESTORE_ENGINE=engine,MFM_NATIVE_CACHE_ROOT=str(blocked)))
                if engine == 'auto':
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertEqual(result.stdout, expected.stdout)
                    self.assertEqual(json.loads(result.stderr), json.loads(expected.stderr))
                else:self.assertNotEqual(result.returncode, 0)

    def test_sam_stream_and_existing_gpu_bam_mode_are_independent(self):
        import tempfile
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary); source = root/'source.bam'; target = root/'target.bam'; header = root/'header.sam'
            subprocess.run([str(SAMTOOLS), 'view', '-b', '-o', str(source), '-'], input=SAM, check=True)
            header.write_bytes(b'@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:new\tSM:S\n')
            subprocess.run([str(self.tool), str(source), str(target), str(header), 'new',
                            'preserve_source', 'wb0', '0'], check=True, capture_output=True)
            records = subprocess.check_output([str(SAMTOOLS), 'view', str(target)])
            self.assertNotIn(b'OD:', records)
            self.assertEqual(records.count(b'RG:Z:new'), 4)
            self.assertIn(b'b\t1040\t', records)


if __name__ == "__main__":
    unittest.main()
