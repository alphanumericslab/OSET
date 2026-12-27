"""Unit tests of bp_features: the systolic, diastolic, mean and pulse pressures of a pressure waveform with known
envelopes, a slow trend, the valid range, the beat values and indexes, vectors of any orientation, and input
validation. Mirrored by matlab/tests/unit/test_bp_features.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.bp import bp_features

pytestmark = pytest.mark.unit
FS = 100.0  # Hz
T = np.arange(0, 120, 1 / FS)  # s


def test_constant_envelopes():
    # 100 +- 20 mmHg at 72 beats/min: SBP 120, DBP 80, MAP = 120/3 + 2*80/3, PP 40
    f = bp_features(100 + 20 * np.sin(2 * np.pi * 1.2 * T), FS, 1.2)
    mid = slice(2000, 10000)  # away from the edges of the 0.05 Hz filter
    assert all(f[k].shape == T.shape for k in ("sbp", "dbp", "map", "pp", "avg"))
    assert np.allclose(f["sbp"][mid], 120, atol=0.2) and np.allclose(f["dbp"][mid], 80, atol=0.2)
    assert np.allclose(f["map"][mid], 280 / 3, atol=0.2) and np.allclose(f["pp"][mid], 40, atol=0.3)
    assert np.allclose(f["avg"][mid], 100, atol=0.2)
    assert all(np.isfinite(f[k]).all() for k in ("sbp", "dbp", "map", "pp", "avg"))
    # one peak and one trough per beat, at the extrema of the sinusoid
    assert np.allclose(np.diff(f["sbp_indexes"]) / FS, 1 / 1.2, atol=0.011)
    assert np.allclose(f["sbp_beats"], 120, atol=0.05) and np.allclose(f["dbp_beats"], 80, atol=0.05)
    assert abs(f["sbp_indexes"].size - 144) <= 1 and abs(f["dbp_indexes"].size - 144) <= 1
    assert f["sbp_indexes"].min() > 0 and f["sbp_indexes"].max() < T.size - 1


def test_follows_a_slow_trend_and_a_changing_pulse_pressure():
    # mean pressure 100 + 10 sin(2 pi 0.01 t), pulse amplitude 20 + 5 sin(2 pi 0.008 t) mmHg
    mean = 100 + 10 * np.sin(2 * np.pi * 0.01 * T)
    amp = 20 + 5 * np.sin(2 * np.pi * 0.008 * T)
    f = bp_features(mean + amp * np.sin(2 * np.pi * 1.2 * T), FS, 1.2)
    mid = slice(2500, 9500)
    assert np.max(np.abs(f["sbp"][mid] - (mean + amp)[mid])) < 1.0
    assert np.max(np.abs(f["dbp"][mid] - (mean - amp)[mid])) < 1.0
    assert np.max(np.abs(f["pp"][mid] - 2 * amp[mid])) < 1.0


def test_samples_outside_the_valid_range_are_not_used():
    # a flush (300 mmHg) or a disconnection (0 mmHg), one sample to 20 s long, at several phases of the beat
    for phase in (0.0, 0.8, 1.6, 4.5):
        bp = 100 + 20 * np.sin(2 * np.pi * T + phase)
        clean = bp_features(bp, FS, 1.0)
        for n, value in ((1, 300.0), (500, 300.0), (2000, 0.0)):
            x = bp.copy()
            gap = slice(6000 - n // 2, 6000 - n // 2 + n)
            x[gap] = value
            f = bp_features(x, FS, 1.0, valid_range=(30, 200))
            bad = np.zeros(T.size, dtype=bool)
            bad[gap] = True
            for k in ("sbp", "dbp", "map", "pp", "avg"):
                assert np.array_equal(np.isnan(f[k]), bad)
            assert np.max(np.abs(f["sbp"] - clean["sbp"])[~bad]) < 0.2
            assert np.max(np.abs(f["dbp"] - clean["dbp"])[~bad]) < 0.2
            # the beats are those of the clean waveform (the sampled extrema are nearly flat: within one
            # sample), without those cut by the gap
            for k in ("sbp", "dbp"):
                distance = np.abs(f[k + "_indexes"][:, None] - clean[k + "_indexes"]).min(axis=1)
                assert distance.max() <= 1  # sample
                lost = clean[k + "_indexes"].size - f[k + "_indexes"].size
                assert 0 <= lost <= n / FS + 1
                assert np.array_equal(f[k + "_beats"], bp[f[k + "_indexes"]])


def test_valid_range_at_the_ends_and_without_effect():
    bp = 100 + 20 * np.sin(2 * np.pi * 1.2 * T)
    clean = bp_features(bp, FS, 1.2)
    # a range that contains every sample changes nothing
    f = bp_features(bp, FS, 1.2, valid_range=(0, 200))
    assert all(np.array_equal(f[k], clean[k]) for k in clean)
    # gaps at the two ends of the record
    x = bp.copy()
    x[:500] = 300
    x[-300:] = 0
    f = bp_features(x, FS, 1.2, valid_range=(30, 200))
    assert f["sbp_indexes"].min() > 500 and f["sbp_indexes"].max() < T.size - 301
    assert np.allclose(f["sbp_beats"], 120, atol=0.05) and np.allclose(f["dbp_beats"], 80, atol=0.05)
    assert np.allclose(f["sbp"][2500:9500], 120, atol=0.2)
    # no beat within the range: all the systolic peaks, or all the samples, are outside
    for valid_range in ((0, 110), (200, 300)):
        with pytest.raises(ValueError, match="fewer than two pressure pulses"):
            bp_features(bp, FS, 1.2, valid_range=valid_range)


def test_orientation_and_noninteger_fs():
    bp = 100 + 20 * np.sin(2 * np.pi * 1.2 * T)
    f = bp_features(bp, FS, 1.2)
    for x in (bp[:, None], bp[None, :], bp.tolist()):
        g = bp_features(x, FS, 1.2)
        assert g["sbp"].shape == T.shape and np.array_equal(g["sbp"], f["sbp"])
    fs = 99.7  # Hz
    t = np.arange(12000) / fs
    g = bp_features(100 + 20 * np.sin(2 * np.pi * 1.2 * t), fs, 1.2)
    assert np.allclose(g["sbp"][2000:10000], 120, atol=0.2)


def test_bad_inputs():
    bp = 100 + 20 * np.sin(2 * np.pi * 1.2 * T)
    with pytest.raises(ValueError, match="bp must be a vector"):
        bp_features(np.ones((2, 100)), FS, 1.2)
    with pytest.raises(ValueError, match="NaN"):
        bp_features(np.where(T == 1, np.nan, bp), FS, 1.2)
    with pytest.raises(ValueError, match="fs must be"):
        bp_features(bp, 0, 1.2)
    with pytest.raises(ValueError, match="f_pulse must be"):
        bp_features(bp, FS, 50)
    with pytest.raises(ValueError, match="f_trend must be"):
        bp_features(bp, FS, 1.2, 2.0)
    with pytest.raises(ValueError, match="valid_range must be"):
        bp_features(bp, FS, 1.2, 0.05, (110, 90))
    with pytest.raises(ValueError, match="fewer than two pressure pulses"):
        bp_features(np.full(1000, 90.0), FS, 1.2)
