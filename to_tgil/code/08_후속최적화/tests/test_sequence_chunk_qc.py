"""서열 검증이 압축 청크를 반복 해독하지 않고 전체 바이트와 오류를 보존하는지 검사함."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import zarr
from numcodecs import Blosc

from integrate_wgs_rna import sequence_only


class PackedChunkReaderTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.array = zarr.open_array(
            str(Path(self.temp.name) / 'packed.zarr'), mode='w', shape=(50,),
            chunks=(17,), dtype='u1', compressor=Blosc(cname='zstd', clevel=5),
        )
        codes = np.arange(100, dtype=np.uint8) % 6
        self.array[:] = (codes[::2] << 4) | codes[1::2]

    def tearDown(self):
        self.temp.cleanup()

    def test_all_bases_and_odd_windows_match_with_one_decode_per_chunk(self):
        # 짧은 마지막 청크와 경계를 넘는 창, 홀수 염기 길이를 함께 검사함.
        ranges = [(0, 5, 9), (5, 10, 10), (10, 18, 15), (18, 39, 42), (39, 50, 21)]
        expected = [sequence_only._decode(self.array, *span) for span in ranges]
        reader = sequence_only._PackedChunkReader(self.array)
        with patch.object(self.array, '_process_chunk', wraps=self.array._process_chunk) as decode:
            observed = [sequence_only._decode(reader, *span) for span in ranges]
        self.assertEqual(observed, expected)
        self.assertEqual(decode.call_count, 3)
        self.assertLessEqual(reader._cached.nbytes, 17)

    def test_out_of_order_and_empty_slices_preserve_bytes(self):
        reader = sequence_only._PackedChunkReader(self.array)
        for key in [slice(35, 50), slice(2, 18), slice(18, 35), slice(9, 9), slice(-5, None)]:
            np.testing.assert_array_equal(reader[key], self.array[key])
        self.assertLessEqual(reader._cached.nbytes, 17)

    def test_nonstandard_large_chunk_uses_bounded_legacy_path(self):
        with patch.object(sequence_only, 'PACKED_CHUNK', 16):
            reader = sequence_only._PackedChunkReader(self.array)
            self.assertFalse(reader.enabled)
            for span in [(0, 5, 9), (15, 22, 14), (43, 50, 13)]:
                self.assertEqual(sequence_only._decode(reader, *span), sequence_only._decode(self.array, *span))
            self.assertIsNone(reader._cached)


if __name__ == '__main__':
    unittest.main()
