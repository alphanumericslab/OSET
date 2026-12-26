"""Small utilities."""

import numpy as np
import pytest

from oset._compat import rng as oset_rng
from oset.generic.filters import adaptive_filter_lms_multi_lag
from oset.generic.machine_learning import amp_seq_to_stm, markov_model_next_state_gen
from oset.generic.quantization import approximate_quantizer, double_to_binary
from oset.generic.resampling import linear_warp, warping_transform
from oset.generic.statistics import mean_percentile
from oset.generic.time_frequency import (
    ifm_correlator,
    instantaneous_signal_params,
    relative_spectral_power,
)

pytestmark = pytest.mark.unit


def test_amp_seq_to_stm():
    np.testing.assert_array_equal(amp_seq_to_stm(np.arange(10) % 2), [[0, 4], [4, 0]])
    with pytest.raises(ValueError):
        amp_seq_to_stm([1, 2])
    with pytest.raises(ValueError):
        amp_seq_to_stm(np.ones((3, 3)))


def test_markov_chain_frequencies():
    oset_rng(0)
    stm = np.array([[0.9, 0.1], [0.5, 0.5]])
    s, visits = 0, np.zeros(2)
    for _ in range(20000):
        s = markov_model_next_state_gen(stm, s)
        visits[s] += 1
    np.testing.assert_allclose(visits / visits.sum(), [5 / 6, 1 / 6], atol=0.02)


def test_markov_chain_rounding_gap(monkeypatch):
    # 2026: cumsum(0.1 * ones(10)) ends below 1; a draw in that gap gives the last state
    import sys

    mod = sys.modules["oset.generic.machine_learning.markov_model_next_state_gen"]
    stm = 0.1 * np.ones((10, 10))
    assert np.cumsum(stm[0])[-1] < 1
    monkeypatch.setattr(mod, "rand", lambda: np.nextafter(1.0, 0.0))
    assert markov_model_next_state_gen(stm, 0) == 9
    with pytest.raises(ValueError, match="sum to 1"):
        markov_model_next_state_gen(np.zeros((2, 2)), 0)


def test_quantizer_and_binary():
    q, g, b = approximate_quantizer(np.array([1.0, 3.0, 5.0]), "max", "mean")
    np.testing.assert_allclose(q, [-1, 0, 1])
    assert (g, b) == (2.0, 3.0)
    s, e, m = double_to_binary([-6.0, 0.75], "double")
    np.testing.assert_array_equal(s, [-1, 1])
    np.testing.assert_array_equal(e, [2, -1])
    np.testing.assert_array_equal(m, [0.5, 0.5])
    s, e, m = double_to_binary(-6.0, "single")
    assert (s[0], e[0], m[0]) == (-1, 2, 0.5)
    with pytest.raises(ValueError):
        double_to_binary(1.0, "half")
    # the MATLAB help example 2 (a double x with 'single') and the cross-class cases
    s, e, m = double_to_binary(2.71828, "single")
    assert (s[0], e[0]) == (1, 1) and abs(m[0] - 0.35914) < 1e-6
    s, e, m = double_to_binary(np.array([-6, 0.75], dtype=np.float32), "double")
    np.testing.assert_array_equal(np.c_[s, e, m], [[-1, 2, 0.5], [1, -1, 0.5]])


def test_warping():
    np.testing.assert_allclose(warping_transform(20, 20, 3), np.eye(20), atol=1e-9)
    M = warping_transform([0, 4, 9], [0, 6, 13], 1)
    x = np.arange(10.0) ** 2
    y = M @ x
    np.testing.assert_allclose(y[[0, 6, 13]], x[[0, 4, 9]], atol=1e-12)  # knots map exactly
    np.testing.assert_allclose(M.sum(axis=1), 1)
    with pytest.raises(ValueError):
        warping_transform([0, 4], [0, 6, 13], 1)
    v = linear_warp(np.array([0.0, 1, 2, 3]), 7)
    np.testing.assert_allclose(v, np.linspace(0, 3, 7))
    assert linear_warp(np.ones((4, 5)), [8, 3]).shape == (8, 3)


def test_warping_transform_local_coordinates():
    # the weights are computed in local coordinates; with absolute indexes
    # the rows summed to 1 only within 1.4e-7 (order 4), 1.6e-6 (order 6), 1.3e-5 (order 8). The
    # last row is excluded (accumulated round-off of t, documented)
    for order, tol in ((2, 1e-14), (4, 1e-13), (6, 1e-12), (8, 1e-11)):
        M = warping_transform(1000, 1371, order)
        assert np.max(np.abs(M.sum(axis=1)[:-1] - 1)) < tol
    # the weights still interpolate a polynomial of degree order exactly (away from the borders,
    # where linear interpolation is used)
    M = warping_transform(200, 333, 4)
    x = (np.arange(1, 201) / 200.0) ** 3
    t = 1 + np.arange(333) * (199 / 332)
    np.testing.assert_allclose((M @ x)[5:-5], (t[5:-5] / 200.0) ** 3, atol=1e-12)


def test_spectral_tools():
    fs = 500
    t = np.arange(2000) / fs
    x = np.sin(2 * np.pi * 50 * t) + 0.01 * np.random.default_rng(0).standard_normal(2000)
    r = relative_spectral_power(x, fs, [50, 120], 30)
    assert r[0, 0] > 0.9 and r[0, 1] < 0.05
    # all eight square-law terms; mean and range over the interior (no 2|f - f0| bias)
    n = np.arange(20000)
    for f_true, mean_ref in ((50.3, -0.2981), (51, -0.9981), (55, -4.9970)):
        d = ifm_correlator(np.sin(2 * np.pi * f_true / 1000 * n), 50 / 1000, 5 / 1000, 3)
        d = d[2000:-2000] * 1000  # deviation f0 - f in Hz
        assert abs(d.mean() - mean_ref) < 1e-3
        assert np.all(np.abs(d - mean_ref) < 0.005)  # range about mean_ref +- 0.004
    A, f0, *_ = instantaneous_signal_params(x, fs, 101, np.ones(101), 0)
    assert abs(np.median(f0[200:]) - 50) < 10 and A.shape == x.shape
    # real cube root of the frequency skewness in both modes (negative third moment)
    x2 = np.sin(2 * np.pi * 200 * t) + 0.3 * np.sin(2 * np.pi * 25 * t)
    c = instantaneous_signal_params(x2, fs, 101, np.ones(101), 0, 0)[3]
    nc = instantaneous_signal_params(x2, fs, 101, np.ones(101), 0, 1)[3]
    assert np.isrealobj(nc) and np.all(nc[50:-50] < 0)
    np.testing.assert_allclose(nc[50:-50], c[100:], rtol=1e-12)  # same windows, shifted by wlen // 2


def test_instantaneous_signal_params_odd_window_and_flag():
    # DFT bin frequencies k*fs/wlen, right for odd window lengths too: a sine on bin 10
    # gives f0 = 10*fs/wlen (for wlen = 101 it gave 10*(fs/2)/51 = 98.04 Hz instead of 99.01 Hz)
    fs = 1000.5
    for wlen in (100, 101):
        f_bin = 10 * fs / wlen
        x = np.sin(2 * np.pi * f_bin * np.arange(1000) / fs)
        for flag in (0, 1):
            f0 = instantaneous_signal_params(x, fs, wlen, np.ones(wlen), 0, flag)[1]
            np.testing.assert_allclose(f0[f0 > 0], f_bin, rtol=1e-9)
    # a flag other than 0 or 1 is an error (it returned zeros)
    with pytest.raises(ValueError, match="flag must be 0"):
        instantaneous_signal_params(x, fs, 101, np.ones(101), 0, 2)


def test_misc_numeric():
    np.testing.assert_allclose(mean_percentile(np.arange(1.0, 101).reshape(100, 1), 0, 100), 50.5)
    np.testing.assert_array_equal(mean_percentile([3.0, 1, 2, 100], 10, 90), [3, 1, 2, 100])  # item 108
    assert np.isnan(linear_warp(np.arange(4.0), 1)).all()  # L = 1 has no endpoint mapping
    with pytest.raises(ValueError):
        linear_warp(np.array([5.0]), 3)  # a single sample cannot be interpolated, as MATLAB
    with pytest.raises(ValueError):
        mean_percentile(np.ones(3), 50, 10)
    e, n = adaptive_filter_lms_multi_lag(np.random.default_rng(2).standard_normal(200) * 0.1, 2, 4, 5,
                                     0.01)
    assert e.shape == n.shape == (200, 3)


def test_spatio_temp_innovs_flt_designer_shapes_white_noise():
    from scipy.signal import lfilter

    from oset.generic.modeling import spatio_temp_innovs_flt_designer

    rng = np.random.default_rng(3)
    x = lfilter([1.0], [1.0, -0.9], rng.standard_normal((2, 8000)), axis=1)  # AR(1) channels
    params = {"spatial_filter_type": "BY_PASS", "normalize_records": True, "keep_mean": True,
              "spectral_len": 128, "filter_len": 128, "smooth_spectrum": False,
              "spectral_averaging_method": "MEDIAN", "innovation_filter_type": "LINEAR_PHASE",
              "plot_results": False, "fs": 1.0}
    h, A, S_mean, S_median, S_max, S_min, _ = spatio_temp_innovs_flt_designer(
        [x[:, :4000], x[:, 4000:]], params)
    assert len(h) == 2 and h[0].shape == (128,)
    np.testing.assert_array_equal(A, np.eye(2))
    assert np.all(S_min <= S_median) and np.all(S_median <= S_max)
    assert S_mean[0, 0] > 10 * S_mean[0, 64]  # low-pass (AR(1)) spectrum
    with pytest.warns(UserWarning, match="odd"):  # MIN_PHASE (firminphase): an odd filter length
        h_min = spatio_temp_innovs_flt_designer(x, {**params, "innovation_filter_type": "MIN_PHASE"})[0]
    assert len(h_min[0]) == 129 and np.all(np.abs(np.roots(h_min[0])) <= 1 + 1e-6)  # minimum phase
    with pytest.raises(ValueError):
        spatio_temp_innovs_flt_designer([x, x[:1]], params)


def test_spatio_temp_innovs_flt_designer_central_taps():
    # the central filter_len taps of the spectral_len-point impulse response,
    # symmetric; for an even filter_len the unpaired first tap is zero (no cos(w/2) factor)
    from scipy.signal import lfilter

    from oset.generic.modeling import spatio_temp_innovs_flt_designer

    x = lfilter([1.0], [1.0, -0.5], np.random.default_rng(4).standard_normal(6000))
    params = {"spatial_filter_type": "BY_PASS", "normalize_records": True, "keep_mean": True,
              "spectral_len": 129, "smooth_spectrum": False, "spectral_averaging_method": "MEDIAN",
              "innovation_filter_type": "LINEAR_PHASE", "plot_results": False, "fs": 1.0}
    for filter_len in (129, 65, 64, 200, 201):
        h, _A, _Sm, S_median, *_ = spatio_temp_innovs_flt_designer(x, {**params, "filter_len": filter_len})
        h_full = np.fft.fftshift(np.real(np.fft.ifft(np.sqrt(2 * np.pi * S_median[0]))))  # lags -64..64
        h_full = (h_full + h_full[::-1]) / 2
        K = (filter_len - 1) // 2
        pad = np.zeros(max(K - 64, 0))
        expected = np.concatenate([pad, h_full[64 - min(K, 64):65 + min(K, 64)], pad])
        if filter_len % 2 == 0:
            expected = np.concatenate([[0.0], expected])
        assert h[0].shape == (filter_len,)
        np.testing.assert_allclose(h[0], expected, atol=1e-14)
    # even filter_len: no null at fs/2 (the flip-average of lags l and -l - 1 gave cos(w/2))
    h = spatio_temp_innovs_flt_designer(x, {**params, "filter_len": 64})[0]
    assert abs(np.sum(h[0] * (-1.0) ** np.arange(64))) > 0.1


def test_spatio_temp_innovs_flt_designer_no_plot_by_default():
    # plot_results defaults to False (no figure unless requested)
    import matplotlib.pyplot as plt
    from scipy.signal import lfilter

    from oset.generic.modeling import spatio_temp_innovs_flt_designer

    x = lfilter([1.0], [1.0, -0.5], np.random.default_rng(5).standard_normal(4000))
    params = {"spatial_filter_type": "BY_PASS", "normalize_records": True, "keep_mean": True,
              "spectral_len": 64, "filter_len": 65, "smooth_spectrum": False,
              "spectral_averaging_method": "MEDIAN", "innovation_filter_type": "LINEAR_PHASE",
              "fs": 1.0}
    figs_before = len(plt.get_fignums())
    h = spatio_temp_innovs_flt_designer(x, params)[0]
    assert len(plt.get_fignums()) == figs_before
    h_explicit = spatio_temp_innovs_flt_designer(x, {**params, "plot_results": False})[0]
    np.testing.assert_array_equal(h[0], h_explicit[0])
    # fs has no default: required with plot_results (the plots are its only use)
    no_fs = {k: v for k, v in params.items() if k != "fs"}
    with pytest.raises(ValueError, match="fs"):
        spatio_temp_innovs_flt_designer(x, {**no_fs, "plot_results": True})
    np.testing.assert_array_equal(spatio_temp_innovs_flt_designer(x, no_fs)[0][0], h[0])


def test_relative_spectral_power_reads_a_vector_in_any_orientation():
    # v5.1.0: a column (N, 1) is one channel, as (N,) and (1, N); it was read as N channels of one sample
    fs = 500
    t = np.arange(2000) / fs
    x = np.sin(2 * np.pi * 50 * t) + 0.1 * np.sin(2 * np.pi * 7 * t)
    ref = relative_spectral_power(x, fs, [50, 120], 30)
    assert ref.shape == (1, 2)
    for shaped in (x[None, :], x[:, None]):
        np.testing.assert_array_equal(relative_spectral_power(shaped, fs, [50, 120], 30), ref)
    two = relative_spectral_power(np.vstack([x, 2 * x]), fs, [50, 120], 30)  # channels x samples is unchanged
    assert two.shape == (2, 2)
    np.testing.assert_allclose(two[1], ref[0], rtol=1e-12)
