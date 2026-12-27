"""Heart rate variability (hrv and its alias heart_rate_variability): values worked out by hand or by an
independent computation from the published definitions, edge cases and input checks."""

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.signal import lombscargle

from oset.ecg.features import heart_rate_variability, hrv

pytestmark = pytest.mark.unit

STEP = 0.001  # s: time resolution of the series below, given in ms


def _times(rr_ms):
    return np.concatenate([[0.0], np.cumsum(rr_ms)]) / 1000


def _same(a, b, rtol=0.0):
    """Two metrics dicts are equal (NaN at the same places)."""
    assert a.keys() == b.keys()
    for k in a:
        np.testing.assert_allclose(a[k], b[k], rtol=rtol, atol=1e-9 if rtol else 0, err_msg=k)


def test_time_domain_hand_worked():
    # Differences (ms): +50 -51 +20
    m, info = hrv(_times([1000, 1050, 999, 1019]), None, None, None, STEP)
    assert (m["n_rr"], m["n_nn"], m["nn_rr"], m["n_pairs"]) == (4, 4, 1, 3)
    assert m["avnn"] == pytest.approx(1017) and m["median_nn"] == pytest.approx(1009.5)
    dev = np.array([-17, 33, -18, 2])
    assert m["sdnn"] == pytest.approx(np.sqrt(np.sum(dev**2) / 3))  # n - 1
    assert m["variance_nn"] == pytest.approx(np.sum(dev**2) / 3)
    assert m["rmssd"] == pytest.approx(np.sqrt((50**2 + 51**2 + 20**2) / 3))
    # A difference of exactly x ms is not larger than x: 50 is not in NN50, 20 is not in NN20
    assert info["thresholds_ms"].tolist() == [20, 50]
    assert m["nnx"].tolist() == [2, 1] and m["pnnx"] == pytest.approx([200 / 3, 100 / 3])
    assert m["nn50"] == 1 and m["pnn50"] == pytest.approx(100 / 3)
    # Heart rate: average of the beat-to-beat rates, and rate of the average interval (bpm)
    assert m["hr_mean"] == pytest.approx(np.mean(60000 / np.array([1000, 1050, 999, 1019])))
    assert m["hr_from_avnn"] == pytest.approx(60000 / 1017)
    assert (m["hr_min"], m["hr_max"]) == pytest.approx((60000 / 1050, 60000 / 999))


def test_poincare_descriptors():
    rr = np.array([800, 830, 790, 860, 845, 800, 815, 870, 820])
    m, _ = hrv(_times(rr), None, None, None, STEP)
    a, b = rr[:-1], rr[1:]
    # Dispersion across and along the identity line; SD1 = SDSD / sqrt(2) (Brennan et al., 2001)
    assert m["sd1"] == pytest.approx(np.std((b - a) / np.sqrt(2), ddof=1))
    assert m["sd1"] == pytest.approx(m["sdsd"] / np.sqrt(2))
    assert m["sd2"] == pytest.approx(np.std((b + a) / np.sqrt(2), ddof=1))
    assert m["sd1_sd2"] == pytest.approx(m["sd1"] / m["sd2"]) and m["sd2_sd1"] == pytest.approx(m["sd2"] / m["sd1"])


def test_no_difference_across_a_rejected_beat():
    rr = [900, 950, 800, 900, 1200, 1300]
    sinus = np.array([1, 1, 1, 0, 1, 1, 1])  # beat 3 ends the interval of 800 and starts that of 900 ms
    m, info = hrv(_times(rr), sinus, None, None, STEP)
    assert info["valid"].tolist() == [True, True, False, False, True, True]
    assert info["pair_valid"].tolist() == [True, False, False, False, True]
    assert info["run_lengths"].tolist() == [2, 2]
    assert (m["n_nn"], m["n_pairs"], m["pnn50"]) == (4, 2, 50)  # differences 50 and 100 ms
    assert m["rmssd"] == pytest.approx(np.sqrt((50**2 + 100**2) / 2))
    # The same intervals rejected by the interval mask, and by a PVC flag (not a sinus beat)
    mask = [1, 1, 0, 0, 1, 1]
    _same(m, hrv(_times(rr), None, None, None, STEP, None, {"interval_mask": mask})[0])
    _same(m, hrv(_times(rr), None, None, None, STEP, 1 - sinus)[0])


def test_nn_bounds_are_strict():
    t = [0, 0.3, 2.1, 4.1]  # intervals of 0.3, 1.8 and 2 s
    assert hrv(t, None, None, None, STEP)[0]["n_nn"] == 0
    assert hrv(t, None, 0.29, 1.81, STEP)[0]["n_nn"] == 2
    _same(hrv(t, None, 0.29, 1.81, STEP)[0], hrv(t, {"nn_min": 0.29, "nn_max": 1.81, "fs": 1000})[0])
    with pytest.raises(ValueError):
        hrv(t, None, 0.2, None, STEP, None, {"nn_min": 0.3})  # two different bounds


@pytest.mark.parametrize("fs", [250.0, 360.0, 257.3])
def test_sample_indexes_and_seconds(fs):
    # Beats on the sampling grid of an ECG; fs is not necessarily an integer
    idx = np.concatenate([[0], np.cumsum(200 + (7 * np.arange(120)) % 23)])
    m, info = hrv(idx, {"time_unit": "samples", "fs": fs})
    assert info["rr_ms"] == pytest.approx(1000 * np.diff(idx) / fs)
    _same(m, hrv(idx + 1, {"time_unit": "samples", "fs": fs})[0])  # 1-based indexes
    _same(m, hrv(idx / fs, None, None, None, 1 / fs)[0], 1e-9)
    _same(m, hrv(idx / fs, {"fs": fs})[0], 1e-9)
    # A jitter below half a sample has no effect with the time step
    jitter = 0.4 / fs * np.sin(2.1 * np.arange(idx.size))
    _same(m, hrv(idx / fs + jitter, None, None, None, 1 / fs)[0], 1e-9)


def test_segments_sdann_and_sdnn_index():
    # 5 minutes at 1 s, then 5 minutes at 0.8 s: segment means 1000 and 800 ms, no spread inside
    m, info = hrv(_times([1000] * 300 + [800] * 375), None, None, None, STEP)
    assert info["segment_means"] == pytest.approx([1000, 800])
    assert m["sdann"] == pytest.approx(200 / np.sqrt(2)) and m["sdnni"] == 0
    # Alternating +/-10 ms inside each segment: the SDNN index is the spread inside the segments
    rr = np.r_[np.tile([990, 1010], 150), np.tile([790, 810], 188)]
    m, info = hrv(_times(rr), None, None, None, STEP)
    assert m["sdnni"] == pytest.approx(np.mean(info["segment_sd"])) and 9.9 < m["sdnni"] < 10.1
    # One segment only: no SDANN
    assert np.isnan(hrv(_times([1000] * 400), None, None, None, STEP)[0]["sdann"])


def _modulated(n, a_lf, a_hf):
    """NN series (s) with sinusoids of amplitudes a_lf at 0.1 Hz and a_hf at 0.25 Hz (ms)."""
    t = [0.0]
    for _ in range(n):
        mid = t[-1] + 0.4  # s: close to the midpoint of the interval
        t.append(t[-1] + 0.8 + 1e-3 * (a_lf * np.sin(2 * np.pi * 0.1 * mid) + a_hf * np.sin(2 * np.pi * 0.25 * mid)))
    return np.array(t)


@pytest.mark.parametrize("method", ["lomb", "fft", "welch", "burg"])
def test_spectral_powers_of_sinusoids(method):
    # A sinusoid of amplitude A has the power A^2 / 2 (ms^2). The linear interpolation between samples T
    # apart, of 'fft', 'welch' and 'burg', multiplies the power at f by sinc(f T)^4.
    # The record of 10 minutes holds 10 periods of the lower edges of LF and HF (Task Force, 1996), and so do
    # the default Welch blocks of 300 s
    gain = (lambda f: 1.0) if method == "lomb" else (lambda f: np.sinc(0.8 * f) ** 4)
    p = {"method": method}
    m, info = hrv(_modulated(750, 20, 10), p)
    assert m["lf"] == pytest.approx(200 * gain(0.1), rel=0.03)
    assert m["hf"] == pytest.approx(50 * gain(0.25), rel=0.03)
    assert m["lf_hf"] == pytest.approx(m["lf"] / m["hf"])
    assert m["lf_nu"] + m["hf_nu"] == pytest.approx(100)
    assert np.all(np.diff(info["frequency_hz"]) > 0) and info["frequency_hz"][-1] == pytest.approx(0.4)
    # 10 minutes are too short for ULF and VLF; the total power is the power below 0.4 Hz, these bands included
    assert info["band_resolved"].tolist() == [False, False, True, True]
    assert np.isnan(m["ulf"]) and np.isnan(m["vlf"])
    f, psd = info["frequency_hz"], info["psd"]
    if method != "burg":  # the powers of 'burg' are integrals of the model, not of the sampled density
        assert m["total_power"] == pytest.approx(np.sum(np.diff(f) * (psd[:-1] + psd[1:]) / 2))
    assert m["total_power"] >= m["lf"] + m["hf"]
    # One period of the upper edge (the weaker condition): every band of the record is reported and they add up
    # to the total power; the ULF band needs 303 s, more than a Welch block
    q, q_info = hrv(_modulated(750, 20, 10), dict(p, min_band_cycles=1, band_cycles_edge="upper"))
    assert (q["lf"], q["hf"], q["total_power"]) == (m["lf"], m["hf"], m["total_power"])
    if method != "welch":
        assert q["ulf"] + q["vlf"] + q["lf"] + q["hf"] == pytest.approx(q["total_power"])
    else:
        assert q_info["band_resolved"].tolist() == [False, True, True, True]
    # Welch: the default block is 300 s (the 5 min of the Task Force), given or not; blocks of 120 s hold 10
    # periods of 0.15 Hz only: no LF, hence no ratio
    if method == "welch":
        assert info["params"]["welch_seconds"] == 300
        _same(m, hrv(_modulated(750, 20, 10), {"method": "welch", "welch_seconds": 300})[0])
        w, w_info = hrv(_modulated(750, 20, 10), {"method": "welch", "welch_seconds": 120})
        assert w_info["band_resolved"].tolist() == [False, False, False, True]
        assert np.isnan(w["lf"]) and np.isnan(w["lf_hf"]) and np.isnan(w["lf_nu"]) and np.isnan(w["hf_nu"])
        assert np.isfinite(w["hf"]) and np.isfinite(w["total_power"])


def test_time_origin_with_a_time_step():
    # Times that start one day after zero: the time resolution, or sample indexes, keep a constant series constant
    ref, _ = hrv(0.8 * np.arange(301), None, None, None, STEP)
    for m, info in (hrv(86400 + 0.8 * np.arange(301), None, None, None, STEP),
                    hrv(86400 * 250 + 200 * np.arange(301), {"time_unit": "samples", "fs": 250})):
        _same(m, ref)
        assert (info["n_ac"], info["n_dc"], m["sampen"]) == (0, 0, 0) and np.isnan(m["alpha1"])


def _burg_model(rr, order=16, fs=4):
    """AR polynomial and prediction error variance of the interpolated NN series (ms), by Burg's recursion."""
    t = np.concatenate([[0.0], np.cumsum(rr)])
    mid = (t[1:] + t[:-1]) / 2 - t[1] / 2
    v = np.interp(np.arange(int(np.floor(mid[-1] * fs)) + 1) / fs, mid, 1000 * rr)
    v = v - v.mean()
    a, e, fw, bw = np.ones(1), np.mean(v**2), v[1:], v[:-1]
    for _ in range(order):
        k = -2 * np.dot(fw, bw) / (np.dot(fw, fw) + np.dot(bw, bw))
        a = np.append(a, 0) + k * np.append(0, a[::-1])
        e *= 1 - k**2
        fw, bw = fw[1:] + k * bw[1:], bw[:-1] + k * fw[:-1]
    return a, e


def _model_power(a, e, lo, hi, fs=4):
    """Adaptive quadrature of the one-sided density of the AR model from lo to hi (Hz), split around its narrowest peak."""
    pole = max(np.roots(a), key=abs)
    peak, width = abs(np.angle(pole)) * fs / (2 * np.pi), (1 - abs(pole)) * fs / (2 * np.pi)
    cuts = np.concatenate([[lo, hi, peak], *(peak + s * width * 10.0 ** np.arange(6) for s in (-1, 1))])
    cuts = np.unique(cuts[(cuts >= lo) & (cuts <= hi)])
    return sum(quad(lambda f: 2 * e / fs / abs(np.polyval(a[::-1], np.exp(-2j * np.pi * f / fs)))**2, u, v,
                    epsabs=0, epsrel=1e-8, limit=200)[0] for u, v in zip(cuts, cuts[1:]))


# Peaks on a bin of the frequency grid (0.25 Hz), between bins, and on both sides of the edges of LF and HF
@pytest.mark.parametrize("f0", [0.25, 0.2503, 0.1503, 0.1497, 0.0403])
def test_burg_powers_are_the_integrals_of_the_model(f0):
    rng = np.random.default_rng(0)
    rr, t = np.empty(500), 0.0
    for k in range(rr.size):
        rr[k] = 0.8 + 0.04 * np.sin(2 * np.pi * f0 * (t + 0.4)) + 0.001 * rng.standard_normal()
        t += rr[k]
    a, e = _burg_model(rr)
    p = {"method": "burg", "min_band_cycles": 1, "band_cycles_edge": "upper"}
    m, info = hrv(np.concatenate([[0.0], np.cumsum(rr)]), p)
    edges = info["params"]["bands"]
    ref = [_model_power(a, e, lo, hi) for lo, hi in zip(edges, edges[1:])]
    assert [m[k] for k in ("ulf", "vlf", "lf", "hf")] == pytest.approx(ref, rel=1e-5)
    assert m["total_power"] == pytest.approx(sum(ref), rel=1e-5)
    assert m["lf_hf"] == pytest.approx(ref[2] / ref[3], rel=1e-5)
    # The frequency grid of info["psd"] does not enter the powers
    q, _ = hrv(np.concatenate([[0.0], np.cumsum(rr)]), dict(p, fft_padding=1))
    assert (q["hf"], q["total_power"]) == (m["hf"], m["total_power"])


def test_burg_power_of_a_narrow_peak():
    # One oscillation per 5 beats of 0.8 s (0.25 Hz), with 1 ms of jitter
    rng = np.random.default_rng(0)
    rr = 0.8 + 0.04 * np.sin(2 * np.pi * 0.2 * np.arange(500)) + rng.normal(0, 0.001, 500)
    m, _ = hrv(np.concatenate([[0.0], np.cumsum(rr)]), {"method": "burg"})
    assert m["hf"] == pytest.approx(611.387, rel=1e-5)  # ms^2: adaptive quadrature of the model
    # Without jitter the peak is a line; the power below 0.4 Hz stays that of the interpolated series
    m, _ = hrv(np.arange(501) * 0.8 + 0.01 * np.sin(2 * np.pi * 0.2 * np.arange(501)), {"method": "burg"})
    amplitude = 20 * np.sin(np.pi * 0.2)  # ms, of the NN intervals
    assert m["hf"] == pytest.approx(amplitude**2 / 2 * np.sinc(0.2)**4, rel=0.03)
    # A constant series has no power
    m, _ = hrv(np.arange(401) * 0.8, None, None, None, STEP, None, {"method": "burg"})
    assert (m["lf"], m["hf"], m["total_power"]) == (0, 0, 0)


@pytest.mark.parametrize("n", [400, 2400])  # direct sums, and FFT of the gridded series (long records)
def test_lomb_density_is_that_of_scipy(n):
    rng = np.random.default_rng(5)
    rr = rng.integers(700, 900, n)
    sinus = np.ones(n + 1)
    sinus[60:75] = 0
    _, info = hrv(_times(rr), sinus, None, None, STEP)
    mid = (np.cumsum(rr) - rr / 2)[info["valid"]] / 1000
    y = rr[info["valid"]].astype(float)
    span = mid[-1] - mid[0] + (y[0] + y[-1]) / 2000
    f = info["frequency_hz"]
    keep = (f > 0) & ~np.isin(f, info["params"]["bands"])  # the band edges are interpolated
    ref = lombscargle(mid, y - y.mean(), 2 * np.pi * f[keep]) * 2 * span / y.size
    np.testing.assert_allclose(info["psd"][keep], ref, rtol=1e-7, atol=1e-6)


def test_uniform_resampling_needs_an_uninterrupted_series():
    mask = np.arange(100) != 50
    for method, finite in (("fft", False), ("welch", False), ("burg", False), ("lomb", True)):
        t = _times(1000 + 20 * np.sin(np.arange(100)))
        m, _ = hrv(t, {"interval_mask": mask, "method": method})
        assert np.isfinite(m["hf"]) == finite and m["n_pairs"] == 97
    m, info = hrv(_times([1000, 1010, 990, 1000, 1020]), {"method": "none"})
    assert np.isnan(m["total_power"]) and info["psd"].size == 0


def _alternating(seconds):
    """Beat times of a record of exactly `seconds` s (an even number): NN of 990 and 1010 ms in turn."""
    return _times(np.tile([990, 1010], seconds // 2))


def test_bands_reported_follow_the_task_force_rule():
    # "The recording should last for at least 10 times the wavelength of the lower frequency bound of the
    # investigated component" (Task Force, 1996): HF 10 / 0.15 = 66.7 s, LF 10 / 0.04 = 250 s, VLF
    # 10 / 0.0033 = 3030.3 s; ULF (lower edge 0 Hz) as VLF, from its upper edge. Bands: ULF, VLF, LF, HF
    for seconds, bands in ((60, [0, 0, 0, 0]), (300, [0, 0, 1, 1]), (3600, [1, 1, 1, 1]),
                           (66, [0, 0, 0, 0]), (68, [0, 0, 0, 1]), (248, [0, 0, 0, 1]), (250, [0, 0, 1, 1]),
                           (3030, [0, 0, 1, 1]), (3032, [1, 1, 1, 1])):
        m, info = hrv(_alternating(seconds), None, None, None, STEP)
        assert info["band_resolved"].tolist() == [bool(b) for b in bands], seconds
        assert [np.isfinite(m[k]) for k in ("ulf", "vlf", "lf", "hf")] == [bool(b) for b in bands], seconds
        # The total power needs HF; the ratio and the normalized units need LF and HF
        assert np.isfinite(m["total_power"]) == bool(bands[3]), seconds
        assert np.isfinite(m["lf_nu"]) == np.isfinite(m["hf_nu"]) == bool(bands[2] and bands[3]), seconds
    # The total power of a short record is the power below 0.4 Hz, not the sum of the reported bands
    t = _times(1000 + 30 * np.sin(2 * np.pi * 0.02 * np.arange(300)) + 10 * np.sin(2 * np.pi * 0.2 * np.arange(300)))
    m, info = hrv(t)
    assert np.isnan(m["vlf"]) and m["total_power"] > m["lf"] + m["hf"] + 300  # 30^2 / 2 = 450 ms^2 at 0.02 Hz
    f, psd = info["frequency_hz"], info["psd"]
    assert m["total_power"] == pytest.approx(np.sum(np.diff(f) * (psd[:-1] + psd[1:]) / 2))
    assert m["lf_nu"] == pytest.approx(100 * m["lf"] / (m["lf"] + m["hf"])) and m["lf_nu"] + m["hf_nu"] == pytest.approx(100)


def test_band_rule_settings():
    # Fewer periods, and the periods of the upper edge instead of the lower one (ULF always its upper edge)
    t = _alternating(60)
    assert hrv(t, {"min_band_cycles": 5})[1]["band_resolved"].tolist() == [False, False, False, True]  # 33.3 s
    assert hrv(t, {"min_band_cycles": 2})[1]["band_resolved"].tolist() == [False, False, True, True]  # 50 s
    p = {"min_band_cycles": 1, "band_cycles_edge": "upper"}  # 303 s, 25 s, 6.7 s and 2.5 s
    assert hrv(t, p)[1]["band_resolved"].tolist() == [False, True, True, True]
    assert hrv(_alternating(304), p)[1]["band_resolved"].tolist() == [True, True, True, True]
    assert hrv(_alternating(304), {"min_band_cycles": 1})[1]["band_resolved"].tolist() == [True, True, True, True]
    assert hrv(_alternating(302), {"min_band_cycles": 1})[1]["band_resolved"].tolist() == [False, False, True, True]
    info = hrv(t)[1]
    assert (info["params"]["min_band_cycles"], info["params"]["band_cycles_edge"]) == (10, "lower")
    # The second condition is unchanged: the upper edge is at most half the mean heart rate (here 0.5 / 1.5 s)
    assert hrv(_times([1500] * 400))[1]["band_resolved"].tolist() == [False, False, True, False]
    for bad in ({"band_cycles_edge": "middle"}, {"band_cycles_edge": 1}, {"min_band_cycles": 0}):
        with pytest.raises(ValueError):
            hrv(t, bad)


def test_acceleration_and_deceleration_capacities():
    # One anchor: the first 1040. DC = (1040 + 1040 - 1000 - 1000) / 4 (Bauer et al., 2006)
    m, info = hrv(_times([1000, 1000, 1040, 1040]), {"min_anchors": 1})
    assert m["dc"] == pytest.approx(20) and np.isnan(m["ac"]) and (info["n_dc"], info["n_ac"]) == (1, 0)
    m, info = hrv(_times([1040, 1040, 1000, 1000]), {"min_anchors": 1})
    assert m["ac"] == pytest.approx(-20) and np.isnan(m["dc"])
    # A change of more than prsa_max_change (5 %, Bauer et al., 2006) is not an anchor; one of exactly 5 % is
    assert info["params"]["prsa_max_change"] == 0.05
    assert hrv(_times([1000, 1000, 1050, 1050]), {"min_anchors": 1})[0]["dc"] == pytest.approx(25)
    assert hrv(_times([1000, 1000, 1051, 1051]), {"min_anchors": 1})[1]["n_dc"] == 0
    assert hrv(_times([1000, 1000, 1100, 1100]), {"min_anchors": 1})[1]["n_dc"] == 0
    # The limit of 20 % (Vest et al., 2018) as a setting
    wide = {"min_anchors": 1, "prsa_max_change": 0.2}
    assert hrv(_times([1000, 1000, 1100, 1100]), wide)[0]["dc"] == pytest.approx(50)
    assert hrv(_times([1100, 1100, 1000, 1000]), wide)[0]["ac"] == pytest.approx(-50)
    assert hrv(_times([1000, 1000, 1210, 1210]), wide)[1]["n_dc"] == 0
    # Fewer than min_anchors anchors give NaN
    assert np.isnan(hrv(_times([1000, 1000, 1040, 1040]))[0]["dc"])
    m, _ = hrv(_times([1000] * 3 + [1040] * 3), {"prsa_scale": 3, "min_anchors": 1})
    assert m["dc"] == pytest.approx(20)


def test_capacities_under_both_anchor_limits():
    # 30 periods of 1000 1000 1040 1040 1000 1000 1100 1100 ms. Rises: 30 of 4 % (value 20 ms) and 30 of 10 %
    # (50 ms). Falls: 30 from 1040 (3.8 %, -20 ms) and 29 from 1100 (9.1 %, -50 ms; the last 1100 ends the series)
    t = _times(np.tile([1000, 1000, 1040, 1040, 1000, 1000, 1100, 1100], 30))
    m, info = hrv(t)  # 5 %: the changes of 4 % only
    assert (info["n_dc"], info["n_ac"]) == (30, 30)
    assert (m["dc"], m["ac"]) == pytest.approx((20, -20))
    m, info = hrv(t, {"prsa_max_change": 0.2})  # 20 %: all the changes
    assert (info["n_dc"], info["n_ac"]) == (60, 59)
    assert (m["dc"], m["ac"]) == pytest.approx((35, -(30 * 20 + 29 * 50) / 59))


def _brute_matches(y, m, starts, r):
    """Numbers of templates within r (largest difference) of each template of m values, itself included."""
    x = np.array([y[i:i + m] for i in range(starts)])
    return np.array([np.sum(np.max(np.abs(x - row), axis=1) <= r) for row in x])


def test_entropies_against_their_definitions():
    y = np.random.default_rng(2).integers(780, 830, 150).astype(float)
    m, info = hrv(_times(y), None, None, None, STEP)
    r = 0.15 * np.std(y, ddof=1)
    assert info["tolerance_ms"] == pytest.approx(r)
    n = y.size
    # Sample entropy (Richman and Moorman, 2000): the same n - 2 starts at both lengths, no self-match
    num = np.sum(_brute_matches(y, 3, n - 2, r) - 1)
    den = np.sum(_brute_matches(y, 2, n - 2, r) - 1)
    assert m["sampen"] == pytest.approx(np.log(den / num)) and m["mse"][0] == m["sampen"]
    # Approximate entropy (Pincus, 1991): self-matches included, n - m + 1 starts
    phi = [np.mean(np.log(_brute_matches(y, k, n - k + 1, r) / (n - k + 1))) for k in (2, 3)]
    assert m["apen"] == pytest.approx(phi[0] - phi[1])
    # Multiscale entropy (Costa et al., 2002): averages of 2 intervals, the tolerance of the series
    c = y.reshape(-1, 2).mean(axis=1)
    num = np.sum(_brute_matches(c, 3, c.size - 2, r) - 1)
    den = np.sum(_brute_matches(c, 2, c.size - 2, r) - 1)
    assert m["mse"][1] == pytest.approx(np.log(den / num) if num else np.inf)
    # A constant series is perfectly regular
    m, _ = hrv(np.arange(300))
    assert m["sampen"] == m["apen"] == 0


def test_dfa():
    rng = np.random.default_rng(113)
    noise = rng.normal(0, 20, 5000)
    m, info = hrv(np.cumsum(np.r_[0, 800 + noise]) / 1000, {"method": "none", "scales": 1})
    assert m["alpha1"] == pytest.approx(0.55, abs=0.08) and m["alpha2"] == pytest.approx(0.5, abs=0.06)
    walk = np.cumsum(rng.normal(0, 1, 5000))
    walk = 800 + 100 * (walk - walk.mean()) / np.ptp(walk)
    m, info = hrv(np.cumsum(np.r_[0, walk]) / 1000, {"method": "none", "scales": 1})
    assert m["alpha2"] == pytest.approx(1.5, abs=0.1)
    # Fluctuation of one box size, with polynomial fits (100 intervals: whole boxes of 5)
    rr = 800 + rng.integers(-20, 20, 100)
    _, info = hrv(_times(rr), None, None, None, STEP)
    profile = np.cumsum(rr - rr.mean())
    k = np.flatnonzero(info["dfa_sizes"] == 5)[0]
    res = [b - np.polyval(np.polyfit(np.arange(5), b, 1), np.arange(5)) for b in profile.reshape(-1, 5)]
    assert info["dfa_fluctuation"][k] == pytest.approx(np.sqrt(np.mean(np.square(res))))


def _with_pvcs(n):
    """n PVCs (coupling 700 ms, pause 1300 ms) in a rhythm of 1000 ms, each followed by a rise of 10 ms per
    beat from 930 ms; and the PVC flags."""
    rr = np.tile([1000] * 5 + [700, 1300] + list(range(930, 1080, 10)), n)
    pvc = np.zeros(rr.size + 1)
    pvc[6::22] = 1
    return _times(rr), pvc


def test_heart_rate_turbulence():
    t, pvc = _with_pvcs(5)
    m, info = hrv(t, None, None, None, STEP, pvc)
    # Onset: 100 ((930 + 940) - (1000 + 1000)) / (1000 + 1000) = -6.5 %; slope: 10 ms per interval
    assert (info["n_pvcs"], info["n_hrt"]) == (5, 5)
    assert (m["to"], m["ts"]) == pytest.approx((-6.5, 10))
    # Fewer than min_pvcs PVCs: not estimated, unless asked
    t, pvc = _with_pvcs(4)
    assert np.isnan(hrv(t, None, None, None, STEP, pvc)[0]["to"])
    assert hrv(t, None, None, None, STEP, pvc, {"min_pvcs": 4})[0]["to"] == pytest.approx(-6.5)
    # A PVC that is not premature enough, or without enough intervals after it, is not used
    assert hrv(t, None, None, None, STEP, pvc, {"hrt_prematurity": 0.35})[1]["n_hrt"] == 0
    assert hrv(t[:-1], None, None, None, STEP, pvc[:-1])[1]["n_hrt"] == 3
    # Without PVC flags there is no turbulence
    m, info = hrv(t, None, None, None, STEP)
    assert np.isnan(m["to"]) and np.isnan(m["ts"]) and info["n_pvcs"] == 0


def test_windows():
    rr = np.r_[[1000] * 300, [750] * 400]  # 5 minutes at 60 bpm, 5 minutes at 80 bpm
    sinus = np.ones(rr.size + 1)
    sinus[320:480] = 0
    m, info = hrv(_times(rr), sinus, None, None, STEP, None, {"window": 100, "increment": 100})
    assert info["window_start"].tolist() == [0, 100, 200, 300, 400, 500]
    assert [w is None for w in info["windows"]] == [False, False, False, True, True, False]
    assert info["window_coverage"][:3] == pytest.approx([1, 1, 1])
    assert info["windows"][0]["hr_median"] == pytest.approx(60)
    assert info["windows"][5]["hr_median"] == pytest.approx(80)
    assert m["n_rr"] == 700  # the first output is the whole record
    assert hrv(_times(rr))[1]["windows"] == []


def test_too_few_beats():
    for t in ([], [1.0]):
        with pytest.raises(ValueError):
            hrv(t)
    m, _ = hrv([0, 1])  # one interval: a mean, no dispersion
    assert m["avnn"] == pytest.approx(1000) and m["n_pairs"] == 0
    for k in ("sdnn", "rmssd", "pnn50", "sd1", "lf", "sampen", "alpha1", "dc", "to"):
        assert np.isnan(m[k]), k
    m, _ = hrv([0, 1, 2], [0, 0, 0])  # no sinus beat
    assert m["n_nn"] == 0 and m["nn_rr"] == 0 and np.isnan(m["avnn"])


def test_input_checks():
    t = [0, 0.8, 1.7, 2.4]
    for args in (([0, 0.8, 0.8, 1.6],), ([0, 0.8, np.nan],), (t, [1, 1]), (t, [1, 2, 1, 1]),
                 (t, [1, 1, 1, 1], None, None, None, [0, 1, 0, 0]),  # a PVC is not a sinus beat
                 (t, None, 1.5, 0.3), (t, None, None, None, -0.004),
                 ([0, 0.0001], None, None, None, 0.001),  # two beats in one time step
                 (t, None, None, None, 0.004, None, {"fs": 500}), (t, {"unknown": 1}),
                 (t, {"interval_mask": [1, 1]}), (t, {"time_unit": "ms"}), (t, {"fs": 0}),
                 (t, {"time_unit": "samples"}), (t, {"time_unit": "samples", "fs": 250}),
                 (t, {"method": "ar"}), (t, {"bands": [0, 0.04, 0.15]}), (t, {"welch_overlap": 1}),
                 (t, {"dfa_min_box": 2}), (t, {"prsa_scale": 1.5}), (t, {"hrt_pre": 1}),
                 (t, {"window": 1}, None, None, None, None, {"window": 2})):
        with pytest.raises(ValueError):
            hrv(*args)


def test_orientation_alias_and_replayed_params():
    t = _times(800 + 5 * ((7 * np.arange(60)) % 11))
    m, info = hrv(t, None, None, None, STEP)
    _same(m, hrv(t[:, None], None, None, None, STEP)[0])
    _same(m, hrv(t.tolist(), None, None, None, STEP)[0])
    a, a_info = heart_rate_variability(t, None, None, None, STEP)
    _same(m, a)
    assert a_info.keys() == info.keys()
    _same(m, hrv(t, info["params"])[0])
    assert info["params"]["fs"] == pytest.approx(1000) and info["params"]["order"] == 16
    assert hrv(t, {"resample": 8})[1]["params"]["order"] == 32  # the 4 s span at 8 Hz


def test_flag_length_messages_name_the_input_and_its_unit():
    # v5.1.0: the message names the input and says whether it holds one flag per beat or per RR interval
    t = _times([800, 810, 790, 805])  # 5 beats, 4 RR intervals
    with pytest.raises(ValueError, match=r"is_sinus: expected one binary flag per beat: 5 values of 0 or 1; got 4"):
        hrv(t, [1, 1, 1, 1], None, None, STEP)
    with pytest.raises(ValueError, match=r"is_pvc: expected one binary flag per beat: 5 values of 0 or 1; got 6"):
        hrv(t, None, None, None, STEP, [0, 0, 0, 0, 0, 0])
    with pytest.raises(ValueError, match=r"interval_mask: expected one binary flag per RR interval \(number of beats "
                                         r"minus one\): 4 values of 0 or 1; got 5 values$"):
        hrv(t, None, None, None, STEP, None, {"interval_mask": [1, 1, 1, 1, 1]})  # one flag per beat: one too many
    with pytest.raises(ValueError, match=r"interval_mask: .*got 4 values that are not all 0 or 1"):
        hrv(t, None, None, None, STEP, None, {"interval_mask": [1, 2, 1, 1]})
    assert hrv(t, None, None, None, STEP, None, {"interval_mask": [1, 1, 0, 1]})[0]["n_nn"] == 3
