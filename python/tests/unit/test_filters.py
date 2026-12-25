"""Bandpass, lowpass, baseline, median and outlier filters."""

import numpy as np
import pytest

from oset.generic.filters import (
    baseline_filter,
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
    lp_filter_zero_phase_2nd,
    outlier_filter,
    outlier_filter_median,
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
    # item 96: zero-phase gain 1/sqrt(2) (-3 dB) at fc, as lp_filter_zero_phase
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
    with pytest.warns(DeprecationWarning):  # the former name (item 101)
        y_old = freq_domain_equalizer(x, "MED_MSE", {"half_wlen": 3, "filtering_perctile": 5,
                                                     "outlier_mse_percentage": 1e6})
    np.testing.assert_array_equal(y_old, y)
    with pytest.raises(ValueError):
        freq_domain_equalizer(x, "MED_MSE", {"half_wlen": 3})
    with pytest.raises(ValueError):
        freq_domain_equalizer(x, "BOGUS", {})


def test_dft_windowed_band_bins():
    # item 98: bin k (frequency k/N) at index k (MATLAB k + 1); a band reaching DC works
    x = np.zeros(1000)
    x[0] = 1
    S = np.abs(np.fft.fft(bp_filter_dft_windowed(x, 0.1, 0.02, "hamming")))
    nz = np.flatnonzero(S[:501] > 1e-12)
    assert (nz[0], nz[-1], int(np.argmax(S[:501]))) == (90, 110, 100)
    y = bp_filter_dft_windowed(np.random.default_rng(1).standard_normal((2, 1001)), 0.01, 0.02, "hamming")
    assert np.all(np.isfinite(y))


def test_lp_filter_kalman_estimates_keep_the_mean():
    # item 94: the channel mean is added back to y_hat and y_bar, as to y_smoothed
    x = 5 + 0.1 * np.sin(2 * np.pi * 0.005 * n) + 0.05 * np.sin(2 * np.pi * 0.3 * n)
    y, _a, yh, yb = lp_filter_kalman(x, 0.02, 100, 100)
    for v in (y, yh, yb):
        assert np.mean(v) == pytest.approx(5, abs=0.02)


def test_bp_filter_dft_varlen_pads_and_crops():
    # item 97: zero-padded to N, filtered, cropped to the signal length; N < T is an error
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
