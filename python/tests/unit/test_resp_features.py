"""Unit tests of resp_features: the respiratory rate and the breaths of a signal with a known rate, a drift and a
spike, a changing rate, a pause, vectors of any orientation, the default smoothing at low sampling rates (the
10 Hz of resp_est_ecg), and input validation. Mirrored by
matlab/tests/unit/test_resp_features.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.resp import resp_est_ecg, resp_features

pytestmark = pytest.mark.unit
FS = 100.0  # Hz
T = np.arange(0, 120, 1 / FS)  # s


def test_known_rate_with_drift_and_spike():
    # 18 breaths/min on a drift of 0.02 units/s, with one spike of 10 units
    x = np.sin(2 * np.pi * 0.3 * T) + 0.02 * T
    x[3000] += 10
    f = resp_features(x, FS, 1.0)
    assert np.allclose(f["rate"][1:-1], 18, atol=0.3) and abs(f["breath_indexes"].size - 36) <= 1
    assert f["period"].size == f["rate"].size == f["breath_indexes"].size
    assert f["period"][0] == f["period"][1] and np.allclose(f["period"] * f["rate"], 60)
    # the breaths are at the maxima of the sinusoid: t = (0.25 + k)/0.3 s
    k = np.round(f["breath_indexes"] / FS * 0.3 - 0.25)
    assert np.max(np.abs(f["breath_indexes"][1:-1] / FS - (0.25 + k[1:-1]) / 0.3)) < 0.1
    # the spike is replaced by its neighbors, the other samples are unchanged
    assert abs(f["refined"][3000] - x[2999]) < 0.1 and np.array_equal(np.delete(f["refined"], 3000), np.delete(x, 3000))
    for key in ("refined", "smoothed", "detrended", "normalized"):
        assert f[key].shape == T.shape
    assert abs(f["normalized"].mean()) < 1e-12 and f["normalized"].std() == pytest.approx(1)
    assert abs(np.polyfit(T, f["detrended"], 1)[0]) < 1e-3  # the drift is removed


def test_changing_rate_is_followed():
    # 12 breaths/min in the first minute and 24 in the second
    phase = 2 * np.pi * np.where(T < 60, 0.2 * T, 12 + 0.4 * (T - 60))
    f = resp_features(np.sin(phase), FS, 1.0, f_resp=0.3)
    t_breath = f["breath_indexes"] / FS
    assert np.median(f["rate"][(t_breath > 10) & (t_breath < 55)]) == pytest.approx(12, abs=0.3)
    assert np.median(f["rate"][(t_breath > 70) & (t_breath < 115)]) == pytest.approx(24, abs=0.5)


def test_pause_has_no_breath():
    # no respiration between 50 and 80 s: only a ripple of 2 % of the breath amplitude
    x = np.where((T >= 50) & (T < 80), 0.02 * np.sin(2 * np.pi * 0.3 * T), np.sin(2 * np.pi * 0.3 * T))
    f = resp_features(x, FS, 1.0, min_height=0.3)
    t_breath = f["breath_indexes"] / FS
    assert not np.any((t_breath > 52) & (t_breath < 78))
    assert np.max(f["period"]) > 25  # the pause is one long interval
    # with the default (maxima above the mean), the ripple of the pause gives breaths
    t_breath = resp_features(x, FS, 1.0)["breath_indexes"] / FS
    assert np.any((t_breath > 52) & (t_breath < 78))


def test_orientation_and_rounds():
    x = np.sin(2 * np.pi * 0.3 * T)
    f = resp_features(x, FS, 1.0)
    for y in (x[:, None], x[None, :]):
        g = resp_features(y, FS, 1.0)
        assert g["normalized"].shape == T.shape and np.array_equal(g["breath_indexes"], f["breath_indexes"])
    for rounds in (1, 3):
        assert np.median(resp_features(x, FS, 1.0, num_rounds=rounds)["rate"]) == pytest.approx(18, abs=0.3)


def test_default_smoothing_follows_the_sampling_rate():
    # the smaller of 5 and 0.4 fs: the default output of resp_est_ecg (10 Hz) needs no other setting
    peaks = np.arange(50, 12000, 100)
    ecg = np.zeros(12000)
    ecg[peaks] = 1 + 0.2 * np.sin(2 * np.pi * 0.25 * peaks / 100)
    resp, _ = resp_est_ecg(ecg, 100.0, peaks)
    f = resp_features(resp, 10.0, 3.0)
    assert np.median(f["rate"]) == pytest.approx(15, abs=0.3)
    assert np.array_equal(f["smoothed"], resp_features(resp, 10.0, 3.0, f_smooth=4.0)["smoothed"])
    x = np.sin(2 * np.pi * 0.3 * T)
    for fs in (12.5, FS):
        assert np.array_equal(resp_features(x, fs, 1.0)["smoothed"], resp_features(x, fs, 1.0, f_smooth=5.0)["smoothed"])
    with pytest.raises(ValueError, match="f_smooth < fs/2"):
        resp_features(resp, 10.0, 3.0, f_smooth=5.0)


def test_bad_inputs():
    x = np.sin(2 * np.pi * 0.3 * T)
    with pytest.raises(ValueError, match="rsp must be a vector"):
        resp_features(np.ones((2, 100)), FS, 1.0)
    with pytest.raises(ValueError, match="NaN"):
        resp_features(np.where(T == 1, np.nan, x), FS, 1.0)
    with pytest.raises(ValueError, match="fs must be"):
        resp_features(x, np.inf, 1.0)
    with pytest.raises(ValueError, match="f_trend < f_resp < f_smooth"):
        resp_features(x, FS, 1.0, 0.25, 0.3)
    with pytest.raises(ValueError, match="num_rounds must be"):
        resp_features(x, FS, 1.0, num_rounds=0)
    with pytest.raises(ValueError, match="rsp is constant"):
        resp_features(np.ones(1000), FS, 1.0)
