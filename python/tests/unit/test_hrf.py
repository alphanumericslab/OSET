"""Heart rate fragmentation indexes (hrf and its alias heart_rate_fragmentation)."""

import numpy as np
import pytest
from reference import REF

from oset.ecg.features import heart_rate_fragmentation, hrf

pytestmark = pytest.mark.unit

# Hand-worked series (NN intervals, ms; beat 0 at t = 0). Increments dNN (ms) of the NN intervals
# ending at beats 2 ... 17: +10 +10 +20 +20 -10 0 0 -10 +20 -20 +20 -20 -20 -10 -10 +20.
# Inflection points (dNN before * dNN after <= 0, not both zero) at beats 5 (hard), 6 (soft),
# 8 (soft), 9, 10, 11, 12 and 16 (hard). Segments: 5-6 acceleration (L = 1), 6-8 flat (L = 2),
# 8-9, 9-10, 10-11, 11-12 alternating (L = 1 each), 12-16 acceleration (L = 4). The rise before
# beat 5 is before the first inflection point and is not analysed.
HAND_NN = [780, 790, 800, 820, 840, 830, 830, 830, 820, 840, 820, 840, 820, 800, 790, 780, 800]


def _times(nn_ms):
    return np.concatenate([[0.0], np.cumsum(nn_ms)]) / 1000


def test_hand_worked_series():
    pip, ials, pss, pas, info = hrf(_times(HAND_NN), None, None, None, 0.001)
    # 8 inflection points over 8 + (0 + 1 + 0 + 0 + 0 + 0 + 3) = 12 analysed beats
    assert info["ip_index"].tolist() == [5, 6, 8, 9, 10, 11, 12, 16]
    assert info["ip_hard"].tolist() == [True, False, False, True, True, True, True, True]
    assert (info["n_ip"], info["n_ip_hard"], info["n_ip_soft"], info["n_beats_analysed"]) == (8, 6, 2, 12)
    assert info["segment_type"].tolist() == [-1, 0, -1, 1, -1, 1, -1]
    assert info["segment_length"].tolist() == [1, 2, 1, 1, 1, 1, 4]
    assert pip == pytest.approx(100 * 8 / 12)
    # 6 acceleration/deceleration segments with 9 NN intervals; 5 short ones (5 NN); one run of 4
    # alternating one-interval segments (4 NN); 5-6 is not in it (the flat segment follows)
    assert ials == pytest.approx(6 / 9)
    assert pss == pytest.approx(100 * 5 / 9)
    assert pas == pytest.approx(100 * 4 / 9)
    assert info["pls"] == pytest.approx(100 * 4 / 9) and info["pls"] + pss == pytest.approx(100)
    # PhysioNet PNNLS: long NN over all retained NN, the 2 flat ones included
    assert info["pnnls"] == pytest.approx(100 * 4 / 11)
    assert (info["n_nn_flat"], info["n_segments_flat"], info["n_segments_excluded"]) == (2, 1, 0)


def test_exclusion_spans_the_inflection_points_around_the_beat():
    t = _times(HAND_NN)
    # Non-sinus beat 10: beats 9 to 12 cannot be tested, so the segment from the inflection point
    # before it (8) to the one after it (16) is excluded
    sinus = np.ones(t.size, dtype=bool)
    sinus[10] = False
    pip, ials, pss, pas, info = hrf(t, sinus, None, None, 0.001)
    assert info["ip_index"].tolist() == [5, 6, 8, 16]
    assert info["segment_retained"].tolist() == [True, True, False]
    assert pip == pytest.approx(100 * 4 / 5)
    assert (ials, pss, pas, info["pnnls"]) == pytest.approx((1, 100, 0, 0))
    # Outlier: the NN interval ending at beat 10 lasts 2 s; beats 9 to 11 cannot be tested and the
    # excluded segment runs from 8 to 12, the next inflection point
    nn = np.array(HAND_NN, dtype=float)
    nn[9] = 2000
    pip, ials, pss, pas, info = hrf(_times(nn), None, None, None, 0.001)
    assert info["ip_index"].tolist() == [5, 6, 8, 12, 16]
    assert info["segment_retained"].tolist() == [True, True, False, True]
    assert pip == pytest.approx(100 * 5 / 9)
    assert (ials, pss, pas, info["pnnls"]) == pytest.approx((2 / 5, 100 / 5, 0, 100 * 4 / 7))
    # With nn_max = 2.5 s the 2 s interval is kept: no exclusion
    assert hrf(_times(nn), None, None, 2.5, 0.001)[4]["n_segments_excluded"] == 0


def test_alternans_and_smooth_series():
    # Alternans (0.8 / 0.9 s): every tested beat is a hard inflection point
    pip, ials, pss, pas, info = hrf(_times(np.tile([800, 900], 10)), None, None, None, 0.001)
    assert (pip, ials, pss, pas) == pytest.approx((100, 1, 100, 100))
    assert info["n_ip"] == 18 and info["n_ip_soft"] == 0
    # A slow sinusoidal modulation (period 16 beats): two inflection points per period
    nn = np.round(800 + 50 * np.sin(2 * np.pi * np.arange(160) / 16 + 0.3))
    pip, ials, pss, pas, info = hrf(_times(nn), None, None, None, 0.001)
    assert pip < 20 and pas == 0 and pss < 30


def test_amplitude_and_mean_rate_invariance():
    x = np.array([3, -5, 2, 2, 7, -1, -4, 0, 6, -6, 1, 5, 5, -3, -2, 4, -7, 0, 2, 3, -1, -1, 6, -2])
    ref = hrf(_times(800 + x), None, None, None, 0.001)
    for c, m in ((2, 800), (5, 800), (1, 650), (3, 1000)):
        out = hrf(_times(m + c * x), None, None, None, 0.001)
        assert out[:4] == pytest.approx(ref[:4], nan_ok=True)
        assert out[4]["ip_index"].tolist() == ref[4]["ip_index"].tolist()


def test_time_step_and_bounds():
    t = _times(HAND_NN)
    ref = hrf(t, None, None, None, 0.001)
    # Jitter below half a step has no effect with time_step
    jit = 0.00049 * np.sin(np.arange(t.size) * 2.1)
    out = hrf(t + jit, None, None, None, 0.001)
    assert out[:4] == pytest.approx(ref[:4])
    # Equal intervals from times index / fs: tiny nonzero increments without time_step
    fs = 360.0
    idx = np.concatenate([[0], np.cumsum([288, 300, 300, 300, 290, 300, 310, 300, 290, 300])])
    assert hrf(idx / fs, None, None, None, 1 / fs)[4]["n_segments_flat"] >= 1
    # Default bounds of the AWK program of the PhysioNet HRF software, strict: intervals of exactly
    # 1.8 s or 0.3 s are excluded (bounds compared in whole steps), 1.79 s is kept
    for v, n_valid in ((1800, len(HAND_NN) - 1), (300, len(HAND_NN) - 1), (1790, len(HAND_NN))):
        nn = np.array(HAND_NN, dtype=float)
        nn[9] = v
        assert hrf(_times(nn), None, None, None, 0.001)[4]["n_nn_valid"] == n_valid
    # 1.6 s is kept with the defaults and excluded with the README bound nn_max = 1.5 s
    nn = np.array(HAND_NN, dtype=float)
    nn[9] = 1600
    assert hrf(_times(nn), None, None, None, 0.001)[4]["n_nn_valid"] == len(HAND_NN)
    assert hrf(_times(nn), None, 0.3, 1.5, 0.001)[4]["n_nn_valid"] == len(HAND_NN) - 1


def test_degenerate_inputs_and_validation():
    # Fewer than 5 beats: at most one inflection point, no segment
    for t in ([], [0.0], [0, 0.8, 1.7, 2.4]):
        out = hrf(t)
        assert np.all(np.isnan(out[:4])) and out[4]["n_segments"] == 0
    with pytest.raises(ValueError):
        hrf([0, 0.8, 0.8, 1.6])  # not strictly increasing
    with pytest.raises(ValueError):
        hrf([0, 0.8, np.nan])
    with pytest.raises(ValueError):
        hrf([0, 0.8, 1.6], [True, True])
    with pytest.raises(ValueError):
        hrf([0, 0.8, 1.6], [1, 2, 1])  # beat types are not sinus flags
    with pytest.raises(ValueError):
        hrf([0, 0.8, 1.6], None, 1.5, 0.3)
    with pytest.raises(ValueError):
        hrf([0, 0.8, 1.6], None, None, None, -0.004)
    # 0/1 flags are accepted as sinus flags
    t = _times(HAND_NN)
    s = np.ones(t.size)
    s[10] = 0
    assert hrf(t, s, None, None, 0.001)[0] == hrf(t, s == 1, None, None, 0.001)[0]


def test_alias():
    t = _times(HAND_NN)
    a = hrf(t, None, 0.3, 1.5, 0.001)
    b = heart_rate_fragmentation(t, None, 0.3, 1.5, 0.001)
    assert a[:4] == b[:4]
    assert a[4]["ip_index"].tolist() == b[4]["ip_index"].tolist()


PHYSIONET = REF.parents[1] / "datasets" / "test-data" / "physionet-hrf"


@pytest.mark.parametrize("name, pip, pss, pnnls", [
    ("timeseries_1PVC.txt", 33 / 53, 24 / 43, 19 / 51),
    ("timeseries_1PVC_1outlier.txt", 31 / 50, 21 / 40, 19 / 47),
    ("timeseries_1PVC_2outliers.txt", 30 / 46, 21 / 36, 15 / 43),
])
def test_physionet_hrf_series(name, pip, pss, pnnls):
    # Test series of the PhysioNet HRF software (Costa, 2024; not distributed with OSET,
    # see datasets/test-data/README.md): R-peak times (s) on a 4 ms grid and beat types (1 sinus).
    # PIP, PNNSS and PNNLS of its README, as count ratios
    f = PHYSIONET / name
    if not f.exists():
        pytest.skip(f"{f} not found (optional external test data)")
    x = np.loadtxt(f)
    out = hrf(x[:, 0], x[:, 1] == 1, None, None, 0.004)
    assert (out[0], out[2], out[4]["pnnls"]) == pytest.approx((100 * pip, 100 * pss, 100 * pnnls), abs=1e-12)
