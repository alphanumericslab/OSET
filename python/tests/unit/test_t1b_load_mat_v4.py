"""load_mat_v4: little- and big-endian level 4 MAT-files (tracker item 199)."""

import struct

import numpy as np
import pytest

from oset.io.load_mat_v4 import load_mat_v4

pytestmark = pytest.mark.unit


def _write_v4(path, a, name, order, P, fmt):
    """Level 4 MAT-file written by hand: header (MOPT, rows, cols, imagf, namelen), name, data."""
    M = 0 if order == "<" else 1
    a = np.asarray(a)
    hdr = struct.pack(order + "5I", 1000 * M + 10 * P, a.shape[0], a.shape[1], 0, len(name) + 1)
    data = struct.pack(order + f"{a.size}{fmt}", *a.ravel(order="F").tolist())
    path.write_bytes(hdr + name.encode("latin-1") + b"\0" + data)


@pytest.mark.parametrize("P,fmt", [(0, "d"), (1, "f"), (3, "h")])
@pytest.mark.parametrize("order", ["<", ">"])
def test_big_and_little_endian_files(tmp_path, order, P, fmt):
    a = np.array([[1.5, -2.0, 3.0], [4.0, 5.25, -6.0]]) if P < 2 else np.array([[1, -2, 3], [4, 300, -6]])
    f = tmp_path / "m.mat"
    _write_v4(f, a, "ecg", order, P, fmt)
    data, name, T = load_mat_v4(f)
    assert name == "ecg" and T == 0
    np.testing.assert_array_equal(data, a)


def test_invalid_header_in_both_byte_orders_errors(tmp_path):
    f = tmp_path / "bad.mat"
    f.write_bytes(struct.pack("<5I", 9999, 1, 1, 0, 2) + b"a\0" + struct.pack("<d", 1.0))
    with pytest.raises(ValueError, match="byte order"):
        load_mat_v4(f)
