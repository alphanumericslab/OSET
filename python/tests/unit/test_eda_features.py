"""Unit tests of eda_features: the rise and recovery segments of responses of known amplitude and duration, the
feature time series, an unfinished segment, a record without response, vectors of any orientation, and input
validation. Mirrored by matlab/tests/unit/test_eda_features.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.eda import eda_features

pytestmark = pytest.mark.unit
FS = 50.0  # Hz
T = np.arange(0, 100, 1 / FS)  # s
KEYS = ("amp", "width", "avg", "median")


def _responses(t, amp=1.0):
    """Tonic level of 5 uS with a response every 10 s: 2 s rise and 8 s recovery."""
    return 5 + amp * np.interp(t % 10, [0, 2, 10], [0, 1, 0])


def test_known_segments():
    f = eda_features(_responses(T), FS, 5.0)
    rise, fall = f["rise_segments"], f["fall_segments"]
    # ten peaks; the troughs at the first sample and after the last peak are not turning points inside the record
    assert f["peak_indexes"].size == 10 and f["nadir_indexes"].size == 9
    assert rise["onset"].size == 9 and fall["onset"].size == 9
    assert np.allclose(rise["width"], 2, atol=0.1) and np.allclose(fall["width"], 8, atol=0.1)
    assert np.allclose(rise["amp"], 1, atol=0.03) and np.allclose(fall["amp"], 1, atol=0.03)
    # a linear segment: mean = median = the level at its middle
    assert np.allclose(rise["avg"], 5.5, atol=0.03) and np.allclose(fall["median"], 5.5, atol=0.03)
    # the segments run from a trough to the next peak, and from a peak to the next trough
    assert np.array_equal(rise["onset"], f["nadir_indexes"]) and np.array_equal(rise["offset"], f["peak_indexes"][1:])
    assert np.array_equal(fall["onset"], f["peak_indexes"][:-1]) and np.array_equal(fall["offset"], f["nadir_indexes"])
    assert np.allclose(f["peak_indexes"] / FS, 2 + 10 * np.arange(10), atol=0.1)


def test_feature_series():
    f = eda_features(_responses(T), FS, 5.0)
    for name in ("rise", "fall"):
        for key in KEYS:
            v = f[f"{name}_{key}"]
            assert v.shape == T.shape and np.isfinite(v).all()
    # inside a segment, away from its ends, the series is the value of the segment
    assert f["rise_width"][int(31 * FS)] == pytest.approx(2, abs=0.1)  # rise from 30 to 32 s
    assert f["fall_width"][int(36 * FS)] == pytest.approx(8, abs=0.1)  # recovery from 32 to 40 s
    assert f["rise_amp"][int(31 * FS)] == pytest.approx(1, abs=0.05)
    # held at the ends of the record
    assert f["fall_width"][0] == pytest.approx(8, abs=0.1) and f["rise_width"][-1] == pytest.approx(2, abs=0.1)


def test_amplitudes_and_unfinished_segment():
    # responses of increasing amplitude; the record ends in the middle of the last rise, which is not measured
    t = np.arange(0, 51, 1 / FS)
    eda = 5 + (1 + t // 10) * np.interp(t % 10, [0, 2, 10], [0, 1, 0])
    f = eda_features(eda, FS, 5.0)
    assert np.allclose(f["rise_segments"]["amp"], [2, 3, 4, 5], atol=0.15)
    assert f["rise_segments"]["offset"].max() < int(43 * FS)


def test_no_response():
    f = eda_features(5 + 0.01 * T, FS, 5.0)  # a drift without a turning point
    assert f["peak_indexes"].size == 0 and f["nadir_indexes"].size == 0
    assert f["rise_segments"]["amp"].size == 0 and f["fall_segments"]["onset"].size == 0
    assert all(np.isnan(f[f"{name}_{key}"]).all() and f[f"{name}_{key}"].shape == T.shape
               for name in ("rise", "fall") for key in KEYS)
    assert np.allclose(f["eda_lp"][500:-500], (5 + 0.01 * T)[500:-500], atol=1e-3)


def test_orientation():
    eda = _responses(T)
    f = eda_features(eda, FS, 5.0)
    for x in (eda[:, None], eda[None, :]):
        g = eda_features(x, FS, 5.0)
        assert g["eda_lp"].shape == T.shape and np.array_equal(g["rise_amp"], f["rise_amp"])


def test_bad_inputs():
    eda = _responses(T)
    with pytest.raises(ValueError, match="eda must be a vector"):
        eda_features(np.ones((2, 100)), FS, 5.0)
    with pytest.raises(ValueError, match="NaN"):
        eda_features(np.where(T == 1, np.nan, eda), FS, 5.0)
    with pytest.raises(ValueError, match="fs must be"):
        eda_features(eda, -1, 5.0)
    with pytest.raises(ValueError, match="f_smooth must be"):
        eda_features(eda, FS, 25.0)
    with pytest.raises(ValueError, match="f_peaks must be"):
        eda_features(eda, FS, 5.0, 0)
