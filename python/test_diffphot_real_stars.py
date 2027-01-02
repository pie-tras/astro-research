"""Offline test of the file editing in diffphot_real_stars.py: python -m unittest discover -s python -p test_diffphot_real_stars.py"""
import struct
import tempfile
import unittest
from pathlib import Path

import lz4.block
import numpy as np

import diffphot_real_stars as dr


def block(raw, packed):
    body = b"".join(struct.pack(">I", len(c)) + c for c in [lz4.block.compress(raw[i : i + 50]) for i in range(0, len(raw), 50)]) if packed else raw
    return b"\xd3BLK" + struct.pack(">HI4sQQQ", 48, 0, b"lz4\0" if packed else bytes(4), len(body), len(body), len(raw)) + bytes(16) + body


class Planes(unittest.TestCase):
    def test_only_the_named_planes_change(self):
        data, dq = np.arange(30, dtype="<f4").reshape(5, 6), np.arange(30, dtype="<u4")
        err = np.full((5, 6), 0.5, "<f2")
        tree = b"#ASDF 1.0.0\n%YAML 1.1\n--- !core/asdf-1.1.0\nroman: !tag\n"
        for i, name in enumerate((b"data", b"dq", b"err")):
            tree += b"  " + name + b": !core/ndarray-1.1.0\n    source: " + str(i).encode() + b"\n    shape: [5, 6]\n"
        with tempfile.TemporaryDirectory() as d:
            old, new = Path(d) / "a.asdf", Path(d) / "b.asdf"
            old.write_bytes(tree + b"...\n" + block(data.tobytes(), True) + block(dq.tobytes(), True) + block(err.tobytes(), False))
            b, blocks, (di, got), (ei, e) = dr.read_planes(old)
            np.testing.assert_array_equal(got, data)
            np.testing.assert_array_equal(e, err)
            dr.write_planes(new, b, blocks, {di: data + 1})
            b2, blocks2, (_, got), (_, e) = dr.read_planes(new)
            np.testing.assert_array_equal(got, data + 1)
            np.testing.assert_array_equal(e, err)
            self.assertEqual(b2[blocks2[1][0] : blocks2[1][5]], b[blocks[1][0] : blocks[1][5]])


if __name__ == "__main__":
    unittest.main()
