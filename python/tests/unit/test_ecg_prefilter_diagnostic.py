"""Unit tests of ecg_prefilter_diagnostic: a vector of any orientation is one channel and keeps its shape, a mains
frequency that is not notched is reported as such, short records are notched (padding at most N - 1), an empty
record is returned empty, and invalid orders and cutoffs are rejected.
"""

import numpy as np
import pytest

from oset.ecg.denoising.ecg_prefilter_diagnostic import ecg_prefilter_diagnostic

pytestmark = pytest.mark.unit
FS = 500.0  # Hz


def _ecg_with_mains(n, fs=FS):
    t = np.arange(n) / fs
    rng = np.random.default_rng(5)
    return 100.0 * np.sin(2 * np.pi * 1.2 * t) + 5.0 * rng.standard_normal(n) + 80.0 * np.sin(2 * np.pi * 50.0 * t)


@pytest.mark.parametrize("mains", [None, 50, "auto"])
def test_row_column_and_1d_vector_agree(mains):
    v = _ecg_with_mains(3000)
    y1, i1 = ecg_prefilter_diagnostic(v, FS, mains=mains)
    yr, ir = ecg_prefilter_diagnostic(v[None, :], FS, mains=mains)
    yc, ic = ecg_prefilter_diagnostic(v[:, None], FS, mains=mains)
    assert y1.shape == v.shape and yr.shape == (1, 3000) and yc.shape == (3000, 1)
    np.testing.assert_array_equal(yr[0], y1)
    np.testing.assert_array_equal(yc[:, 0], y1)
    assert i1["text"] == ir["text"] == ic["text"] and i1["mains"] == ir["mains"] == ic["mains"]


def test_notched_mains_reported():
    _, info = ecg_prefilter_diagnostic(_ecg_with_mains(3000), FS, mains="auto", harmonics=2)
    assert info["mains"] == 50.0
    assert "zero-phase notch 50 Hz (Q 30, 2 harmonic(s))" in info["text"]


def test_harmonics_zero_not_notched():
    x = _ecg_with_mains(3000)
    for mains, how in ((50, "given"), ("auto", "detected")):
        y, info = ecg_prefilter_diagnostic(x, FS, mains=mains, harmonics=0)
        assert info["mains"] is None
        assert f"mains 50 Hz {how}, not notched (harmonics < 1)" in info["text"]
        np.testing.assert_array_equal(y, ecg_prefilter_diagnostic(x, FS, mains=None)[0])


def test_mains_at_or_above_nyquist_not_notched():
    _, info = ecg_prefilter_diagnostic(_ecg_with_mains(3000), FS, mains=300)
    assert info["mains"] is None
    assert "mains 300 Hz given, not notched (at or above the Nyquist frequency 250 Hz)" in info["text"]


def test_harmonics_beyond_nyquist_counted_as_notched():
    _, info = ecg_prefilter_diagnostic(_ecg_with_mains(3000, 257.3), 257.3, mains=50, harmonics=4)
    assert info["mains"] == 50.0 and "2 harmonic(s)" in info["text"]  # 50 and 100 Hz below 128.65 Hz


@pytest.mark.parametrize("n", [1, 2, 9])
def test_short_records_are_notched(n):
    v = _ecg_with_mains(n)
    # one channel (1-D and a row; an n x 1 matrix would be a column) and, from 2 samples, a 2-channel matrix
    inputs = [v, v[None, :]] + ([np.vstack([v, -v])] if n > 1 else [])
    for x in inputs:
        for mains in (50, "auto"):
            y, _ = ecg_prefilter_diagnostic(x, FS, mains=mains)
            assert y.shape == x.shape and np.all(np.isfinite(y))
        assert ecg_prefilter_diagnostic(x, FS, mains=50)[1]["mains"] == 50.0


@pytest.mark.parametrize("shape", [(0,), (2, 0), (1, 0), (0, 3)])
def test_empty_record_returned_empty(shape):
    y, info = ecg_prefilter_diagnostic(np.zeros(shape), FS)
    assert y.shape == shape
    assert info["mains"] is None and info["hp_cutoff"] is None
    assert info["text"] == "empty record (0 samples): not filtered"


@pytest.mark.parametrize("kwargs", [{"hp_order": 0}, {"hp_order": 2.5}, {"hp_order": True},
                                    {"hp_order": np.nan}, {"hp_order": "2"}, {"hp_cutoff": 0.0}, {"hp_cutoff": -0.5}, {"hp_cutoff": 250.0},
                                    {"hp_cutoff": 300.0}, {"mains": 50, "notch_q": 0.0}, {"mains": 50, "notch_q": -5.0}])
def test_invalid_parameters(kwargs):
    with pytest.raises(ValueError):
        ecg_prefilter_diagnostic(_ecg_with_mains(3000), FS, **kwargs)
    with pytest.raises(ValueError):
        ecg_prefilter_diagnostic(_ecg_with_mains(3000), 0.0)


WHOLE_FLOAT_ORDER = 2.0     # a whole float hp_order: filtered and reported as the int order


def test_whole_float_hp_order_reported_as_integer():
    x = _ecg_with_mains(3000)
    y, info = ecg_prefilter_diagnostic(x, FS, hp_order=WHOLE_FLOAT_ORDER)
    y2, info2 = ecg_prefilter_diagnostic(x, FS, hp_order=int(WHOLE_FLOAT_ORDER))
    np.testing.assert_array_equal(y, y2)
    assert info == info2 and info["hp_order"] == 2 and "forward-backward order 4)" in info["text"]
