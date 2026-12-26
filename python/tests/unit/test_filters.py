"""Bandpass, lowpass, baseline, median and outlier filters."""

import numpy as np
import pytest

from oset.generic.filters import (
    baseline_filter,
    baseline_sliding_window,
    baseline_sliding_window_twice,
    bp_filter_complex_equiripple,
    bp_filter_complex_ma,
    bp_filter_complex_ma_alt,
    bp_filter_complex_ma_fixed_tap,
    bp_filter_dft,
    bp_filter_dft_varlen,
    bp_filter_dft_windowed,
    freq_domain_equalizer,
    lp_filter_kalman,
    lp_filter_zero_phase,
    lp_filter_zero_phase_2nd,
    notch_filter_cls,
    outlier_filter,
    outlier_filter_median,
    saturation_tanh,
)

pytestmark = pytest.mark.unit
N = 1000
n = np.arange(N)
IN_BAND = np.sin(2 * np.pi * 0.1 * n)
OUT_BAND = np.sin(2 * np.pi * 0.35 * n)


def _gain(y, ref):
    return np.std(y[100:-100]) / np.std(ref[100:-100])


@pytest.mark.parametrize("f", [
    lambda x: bp_filter_dft(x, 0.05, 0.15),
    lambda x: bp_filter_dft_varlen(x, 0.05, 0.15, 2048),
    lambda x: bp_filter_dft_windowed(x, 0.1, 0.1, "rectwin"),
    lambda x: bp_filter_complex_ma(x, 0.1, 0.05, 2),
    lambda x: bp_filter_complex_ma_alt(x, 0.1, 0.05, 2),
    lambda x: np.real(bp_filter_complex_ma_fixed_tap(x, 0.1, 20)) * 2,
    lambda x: bp_filter_complex_equiripple(x, 0.1, 0.06, 0.8),
])
def test_bandpass_passes_in_band_rejects_out_of_band(f):
    assert _gain(f(IN_BAND), IN_BAND) > 0.7
    assert _gain(f(OUT_BAND), OUT_BAND) < 0.1


def test_bandpass_shapes_and_validation():
    x = np.random.default_rng(0).standard_normal((3, 256))
    assert bp_filter_dft(x, 0.1, 0.2).shape == x.shape
    assert bp_filter_dft(x[0], 0.1, 0.2).shape == (256,)
    assert np.iscomplexobj(bp_filter_complex_ma_fixed_tap(x, 0.1, 5))
    for fl, fu in ((0.6, 0.6), (0.2, 0.1)):
        with pytest.raises(ValueError):
            bp_filter_dft(x, fl, fu)
    with pytest.raises(ValueError):
        bp_filter_dft_windowed(x, 0.1, 0.05, "no_such_window")


def test_lowpass_filters():
    assert _gain(lp_filter_zero_phase_2nd(IN_BAND, 0.2), IN_BAND) > 0.95
    assert _gain(lp_filter_zero_phase_2nd(OUT_BAND, 0.05), OUT_BAND) < 0.01
    for fc in (0, 0.5):
        with pytest.raises(ValueError):
            lp_filter_zero_phase_2nd(IN_BAND, fc)
    # zero-phase gain 1/sqrt(2) (-3 dB) at fc, as lp_filter_zero_phase
    from oset.generic.filters import lp_filter_zero_phase
    imp = np.zeros(4001)
    imp[2000] = 1
    for fc in (0.02, 0.1, 0.3):
        e = np.exp(-2j * np.pi * fc * np.arange(4001))
        assert abs(np.sum(lp_filter_zero_phase_2nd(imp, fc) * e)) == pytest.approx(1 / np.sqrt(2), abs=1e-6)
        assert abs(np.sum(lp_filter_zero_phase(imp, fc) * e)) == pytest.approx(1 / np.sqrt(2), abs=1e-6)
    y, a, yh, yb = lp_filter_kalman(IN_BAND + 0.3, 0.2, 100, 100)  # no sampling rate: windows of 1/10 of the signal
    assert y.shape == a.shape == yh.shape == yb.shape == IN_BAND.shape
    assert abs(np.mean(y) - 0.3) < 0.05  # the mean is restored


def test_baseline_estimators():
    x = np.full((2, 300), 4.0)
    b, b1 = baseline_sliding_window_twice(x, 21, 31, "md")
    np.testing.assert_allclose(b, x)
    np.testing.assert_allclose(b1, x)
    for m, p in (("BYPASS", {}), ("LP", {"fc": 1, "fs": 100}), ("MNMN", {"wlen1": 5, "wlen2": 7}),
                 ("TIKHONOV", {"DiffOrder": 2, "lambda": 10})):
        base = baseline_filter(x, m, p)[0]
        np.testing.assert_allclose(base, 0 * x if m == "BYPASS" else x, atol=1e-8)
    with pytest.raises(ValueError):
        baseline_filter(x, "BOGUS", {})


def test_conditional_median_and_outlier_filters():
    x = np.sin(np.linspace(0, 6, 200))
    spiky = x.copy()
    spiky[[20, 120]] = [10, -10]
    spiky[60] = np.nan
    out, smooth = outlier_filter_median(spiky, 5, 0.5, 0.2)
    assert not np.isnan(out[60]) and abs(out[20]) < 1.5 and abs(out[120]) < 1.5
    assert smooth.shape == x.shape
    with pytest.warns(UserWarning):
        outlier_filter_median(x, 4, 0.5, 0.2)
    y = outlier_filter(np.vstack([np.where(np.isnan(spiky), 0, spiky)]), "MEDIAN", 3, 95)
    assert abs(y[0, 20]) < 1.5
    with pytest.raises(ValueError):
        outlier_filter(x, "MODE", 3, 95)


def test_freq_domain_equalizer_preserves_smooth_spectra():
    x = np.random.default_rng(1).standard_normal((2, 256))
    y = freq_domain_equalizer(x, "MED_MSE", {"half_wlen": 3, "filtering_perctile": 5,
                                             "outlier_rel_deviation": 1e6})
    np.testing.assert_allclose(y, x, atol=1e-10)  # no bin exceeds the outlier threshold
    with pytest.warns(DeprecationWarning):  # the former name
        y_old = freq_domain_equalizer(x, "MED_MSE", {"half_wlen": 3, "filtering_perctile": 5,
                                                     "outlier_mse_percentage": 1e6})
    np.testing.assert_array_equal(y_old, y)
    with pytest.raises(ValueError):
        freq_domain_equalizer(x, "MED_MSE", {"half_wlen": 3})
    with pytest.raises(ValueError):
        freq_domain_equalizer(x, "BOGUS", {})


def test_dft_windowed_band_bins():
    # bin k (frequency k/N) at index k (MATLAB k + 1); a band reaching DC works
    x = np.zeros(1000)
    x[0] = 1
    S = np.abs(np.fft.fft(bp_filter_dft_windowed(x, 0.1, 0.02, "hamming")))
    nz = np.flatnonzero(S[:501] > 1e-12)
    assert (nz[0], nz[-1], int(np.argmax(S[:501]))) == (90, 110, 100)
    y = bp_filter_dft_windowed(np.random.default_rng(1).standard_normal((2, 1001)), 0.01, 0.02, "hamming")
    assert np.all(np.isfinite(y))


def test_lp_filter_kalman_estimates_keep_the_mean():
    # the channel mean is added back to y_hat and y_bar, as to y_smoothed
    x = 5 + 0.1 * np.sin(2 * np.pi * 0.005 * n) + 0.05 * np.sin(2 * np.pi * 0.3 * n)
    y, _a, yh, yb = lp_filter_kalman(x, 0.02, 100, 100)
    for v in (y, yh, yb):
        assert np.mean(v) == pytest.approx(5, abs=0.02)


def test_bp_filter_dft_varlen_pads_and_crops():
    # zero-padded to N, filtered, cropped to the signal length; N < T is an error
    x = np.random.default_rng(5).standard_normal((2, 1000))
    for nfft in (1000, 1001, 2048):
        y = bp_filter_dft_varlen(x, 0.05, 0.25, nfft)
        y_ref = bp_filter_dft(np.hstack([x, np.zeros((2, nfft - 1000))]), 0.05, 0.25)
        assert y.shape == x.shape
        np.testing.assert_allclose(y, y_ref[:, :1000], atol=1e-12)
    # all-pass band: only the Nyquist bin of the padded signal is removed (relative error was 1.19)
    y = bp_filter_dft_varlen(x[0], 0, 0.5, 2048)
    assert np.linalg.norm(y - x[0]) / np.linalg.norm(x[0]) < 0.1
    with pytest.raises(ValueError, match="at least the signal length"):
        bp_filter_dft_varlen(x, 0.05, 0.25, 512)


_T = np.arange(600)
_X = np.cos(2 * np.pi * 0.04 * _T) + 0.1 * np.random.default_rng(1).standard_normal(600) + 0.002 * _T
_COLUMN_CASES = {
    "baseline_sliding_window_md": lambda v: baseline_sliding_window(v, 11, "md"),
    "baseline_sliding_window_mn": lambda v: baseline_sliding_window(v, 11, "mn"),
    "baseline_sliding_window_twice": lambda v: baseline_sliding_window_twice(v, 11, 31, "md"),
    "baseline_filter_MDMN": lambda v: baseline_filter(v, "MDMN", {"wlen1": 11, "wlen2": 31})[:2],
    "baseline_filter_MNMN": lambda v: baseline_filter(v, "MNMN", {"wlen1": 11, "wlen2": 31})[0],
    "baseline_filter_LP": lambda v: baseline_filter(v, "LP", {"fc": 1, "fs": 100})[0],
    "baseline_filter_TIKHONOV": lambda v: baseline_filter(v, "TIKHONOV", {"DiffOrder": 2, "lambda": 50})[0],
    "bp_filter_complex_equiripple": lambda v: bp_filter_complex_equiripple(v, 0.04, 0.016, 0.8),
    "bp_filter_complex_ma": lambda v: bp_filter_complex_ma(v, 0.04, 0.016, 2),
    "bp_filter_complex_ma_alt": lambda v: bp_filter_complex_ma_alt(v, 0.04, 0.016, 2),
    "bp_filter_complex_ma_fixed_tap": lambda v: bp_filter_complex_ma_fixed_tap(v, 0.04, 25),
    "bp_filter_dft": lambda v: bp_filter_dft(v, 0.03, 0.05),
    "bp_filter_dft_varlen": lambda v: bp_filter_dft_varlen(v, 0.03, 0.05, 1024),
    "bp_filter_dft_windowed": lambda v: bp_filter_dft_windowed(v, 0.04, 0.016, "hann"),
    "freq_domain_equalizer": lambda v: freq_domain_equalizer(
        v, "MED_MSE", {"half_wlen": 5, "filtering_perctile": 5, "outlier_rel_deviation": 10}),
    "lp_filter_kalman": lambda v: lp_filter_kalman(v, 0.01, 50, 50),
    "lp_filter_zero_phase": lambda v: lp_filter_zero_phase(v, 0.01),
    "lp_filter_zero_phase_2nd": lambda v: lp_filter_zero_phase_2nd(v, 0.01),
    "notch_filter_cls": lambda v: notch_filter_cls(v, 0.04, 1e3),
    "outlier_filter": lambda v: outlier_filter(v, "MEDIAN", 5, 5),
    "outlier_filter_median": lambda v: outlier_filter_median(v, 5, 0.05, 0.1),
    "saturation_tanh": lambda v: saturation_tanh(v, 1.0),
}


@pytest.mark.parametrize("name", sorted(_COLUMN_CASES))
def test_a_vector_in_any_orientation_is_one_channel(name):
    # audit 07-04 and 07-05 (v5.1.0): an (N, 1) column is one channel, filtered along its length and
    # returned as a column (it was returned unfiltered, wrongly filtered or raised an obscure error)
    f = _COLUMN_CASES[name]
    as_tuple = lambda out: out if isinstance(out, tuple) else (out,)
    ref = as_tuple(f(_X))
    assert any(np.max(np.abs(r - _X)) > 1e-3 for r in ref)  # the filter does something on this record
    for shaped, shape in ((_X[:, None], (600, 1)), (_X[None, :], (1, 600))):
        out = as_tuple(f(shaped))
        for o, r in zip(out, ref):
            assert o.shape == shape
            np.testing.assert_allclose(o.ravel(), r.ravel(), rtol=1e-12, atol=1e-12)


def test_bp_filter_complex_equiripple_deviations_are_inputs():
    # audit 07-08 (v5.1.0): the gain at fc is 1 within the stopband deviation of the prototype (the
    # mirror path leaks): 0.99 to 1.06 with the default 0.1, within 1 % with 0.001
    t = np.arange(8000)
    m = slice(3000, 5000)
    gains = {}
    for dev in (None, 0.001):
        for fc in (0.02, 0.04, 0.1, 0.25):
            x = np.cos(2 * np.pi * fc * t)
            y = bp_filter_complex_equiripple(x, fc, 0.016, 0.8, None, dev)
            gains[dev, fc] = np.sqrt(np.mean(y[m] ** 2) / np.mean(x[m] ** 2))
            assert abs(gains[dev, fc] - 1) < (0.07 if dev is None else 0.01)
    assert abs(gains[None, 0.25] - 1) > 0.03  # the default is not a unit gain
    # the defaults are the former fixed values
    x = _X
    np.testing.assert_array_equal(bp_filter_complex_equiripple(x, 0.04, 0.016, 0.8),
                                  bp_filter_complex_equiripple(x, 0.04, 0.016, 0.8, 0.001, 0.1))
    for bad in ((0, 0.1), (0.001, -1), ([0.1, 0.2], 0.1)):
        with pytest.raises(ValueError, match="positive scalars"):
            bp_filter_complex_equiripple(x, 0.04, 0.016, 0.8, *bad)
