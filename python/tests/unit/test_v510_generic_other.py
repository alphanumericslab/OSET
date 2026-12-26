"""Regression tests of the v5.1.0 fixes in oset.generic other than the filters: the scale of the innovations filters
(spatio_temp_innovs_flt_designer) and its spectra plot, a single channel in dimension_estimation, 1-D vectors in the
subspace functions, the weights of robust_weighted_average for zero-variance ensembles, the lag tolerance of
masked_lag_correlation, and boundary inputs (warping_transform, bp_filter_dft, instantaneous_signal_params,
fuzzy_c_means, markov_model_next_state_gen, load_and_preprocess_ecg); the documented limits of the frozen
gmm_pdf_fast. Mirrored by matlab/tests/unit/test_v510_generic_other.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np
import pytest
from scipy.signal import lfilter

from oset.ecg.features import load_and_preprocess_ecg
from oset.generic.events import robust_weighted_average
from oset.generic.filters import bp_filter_dft, bp_filter_dft_varlen
from oset.generic.linear_algebra import (
    column_subspace_angle,
    dimension_estimation,
    generalized_svd,
    subspace_mapping,
    subspace_principal_angles,
)
from oset.generic.machine_learning import fuzzy_c_means, gmm_pdf_fast, markov_model_next_state_gen
from oset.generic.modeling import spatio_temp_innovs_flt_designer
from oset.generic.random import rng
from oset.generic.resampling import warping_transform
from oset.generic.statistics import masked_lag_correlation
from oset.generic.time_frequency import instantaneous_signal_params

pytestmark = pytest.mark.unit

_DESIGN = {"spatial_filter_type": "BY_PASS", "keep_mean": True, "spectral_len": 512, "filter_len": 512,
           "smooth_spectrum": False, "spectral_averaging_method": "MEAN", "innovation_filter_type": "LINEAR_PHASE",
           "plot_results": False}


# spatio_temp_innovs_flt_designer: unit-variance white noise through h has the variance of the records

@pytest.mark.parametrize("normalize", [True, False])
@pytest.mark.parametrize("pole", [0.0, 0.9])  # white and AR(1) records
def test_innovations_filter_reproduces_the_record_variance(normalize, pole):
    g = np.random.default_rng(1)
    # eight records of standard deviation 3 (the units of the records are kept when they are not normalized)
    recs = [lfilter([1.0], [1.0, -pole], g.standard_normal(20000)) for _ in range(8)]
    recs = [3.0 * r / np.std(r) for r in recs]
    h, _A, S_mean = spatio_temp_innovs_flt_designer(recs, {**_DESIGN, "normalize_records": normalize})[:3]
    target = 1.0 if normalize else 9.0
    # the spectra stay densities per rad/sample: their mean over the bins is the variance / (2 pi)
    assert 2 * np.pi * S_mean[0].mean() == pytest.approx(target, rel=0.1)
    # filter_len = spectral_len: the energy of the taps is the variance (it was the variance / (2 pi))
    assert np.sum(h[0] ** 2) == pytest.approx(target, rel=0.1)
    assert np.sum(h[0] ** 2) == pytest.approx(2 * np.pi * S_mean[0].mean(), rel=0.05)
    y = lfilter(h[0], 1.0, g.standard_normal(200000))
    assert np.var(y) == pytest.approx(target, rel=0.1)  # it was target / (2 pi) = 0.16 target


def test_innovations_min_phase_filter_has_the_same_scale():
    g = np.random.default_rng(2)
    x = lfilter([1.0], [1.0, -0.5], g.standard_normal(20000))
    p = {**_DESIGN, "normalize_records": True, "spectral_len": 129, "filter_len": 129}
    h, _A, S_mean = spatio_temp_innovs_flt_designer(x, p)[:3]
    h_lin = h[0]
    h_min = spatio_temp_innovs_flt_designer(x, {**p, "innovation_filter_type": "MIN_PHASE"})[0][0]
    assert np.sum(h_min ** 2) == pytest.approx(np.sum(h_lin ** 2), rel=1e-3)
    assert np.sum(h_lin ** 2) == pytest.approx(2 * np.pi * S_mean[0].mean(), rel=1e-9)  # odd length: all the lags


def test_innovations_spectra_plot_has_one_legend_entry_per_statistic():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    g = np.random.default_rng(3)
    x = lfilter([1.0], [1.0, -0.5], g.standard_normal((2, 4000)), axis=1)
    before = set(plt.get_fignums())
    spatio_temp_innovs_flt_designer(x, {**_DESIGN, "normalize_records": True, "spectral_len": 64, "filter_len": 65,
                                        "plot_results": True, "fs": 100.0})
    new = sorted(set(plt.get_fignums()) - before)
    try:
        ax = plt.figure(new[0]).axes[0]
        labels = [t.get_text() for t in ax.get_legend().get_texts()]
        assert labels == ["Max", "Min", "Mean", "Median", "Min-Max Avg.", "Smoothed MEAN"]
        lines = ax.get_lines()
        assert len(lines) == 12  # two channels x six statistics
        # the two channel lines of a statistic share its color; the statistics differ
        colours = [ln.get_color() for ln in lines]
        assert all(colours[2 * m] == colours[2 * m + 1] for m in range(6))
        assert len(set(colours)) == 6
    finally:
        for n in new:
            plt.close(n)


def test_innovations_unknown_filter_types_raise():
    x = np.sin(np.arange(2000.0))
    with pytest.raises(ValueError, match="Undefined spatial filter type"):
        spatio_temp_innovs_flt_designer(x, {**_DESIGN, "normalize_records": True, "spatial_filter_type": "XYZ"})
    with pytest.raises(ValueError, match="Undefined innovations filter type"):
        spatio_temp_innovs_flt_designer(x, {**_DESIGN, "normalize_records": True, "innovation_filter_type": "XYZ"})


# dimension_estimation: a single channel

@pytest.mark.parametrize("shape", [(1000,), (1, 1000)])
def test_dimension_estimation_single_channel(shape):
    x = np.cos(0.37 * np.arange(1000.0) ** 1.1).reshape(shape)
    lam, AIC, MDL, _NEW, ENSTh, ENS, _ = dimension_estimation(x, 0.1)
    np.testing.assert_allclose(lam, [np.var(x)], rtol=1e-12)  # normalized by N (it raised LinAlgError)
    np.testing.assert_array_equal(AIC, [0.0])
    np.testing.assert_array_equal(MDL, [0.0])
    assert ENSTh == pytest.approx(1 + np.sqrt(1 / 1000))
    assert ENS == 1


# subspace functions: a 1-D array is one column vector

def test_one_dimensional_vectors_are_columns_in_the_subspace_functions():
    a, b = np.array([1.0, 0.0, 0.0]), np.array([1.0, 1.0, 0.0])  # 45 degrees apart
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # the old reading gave NaN angles with a RuntimeWarning
        ang, th_min, th_max, th_mean, th_med = column_subspace_angle(a, b)
    np.testing.assert_allclose(ang, [[45.0]], atol=1e-12)
    np.testing.assert_allclose([th_min, th_max, th_mean, th_med], 45.0, atol=1e-12)
    np.testing.assert_array_equal(ang, column_subspace_angle(a[:, None], b[:, None])[0])
    # one vector against the columns of a matrix
    np.testing.assert_allclose(column_subspace_angle(a, np.eye(3))[0], [[0.0, 90.0, 90.0]], atol=1e-12)

    c, U, V = subspace_principal_angles(a, b)
    np.testing.assert_allclose(c, [np.sqrt(0.5)], atol=1e-12)  # it was 1 (angle 0)
    assert U.shape == (3, 1) and V.shape == (3, 1)
    np.testing.assert_allclose(c, subspace_principal_angles(a[:, None], b[:, None])[0], atol=1e-15)

    # subspace_mapping: one basis vector; A = B s r with s = 2 and r = 1
    S, R, e = subspace_mapping(2 * b, b)
    assert S.shape == (1, 1) and R.shape == (1, 1)
    assert S[0, 0] * R[0, 0] == pytest.approx(2.0) and e == pytest.approx(0.0, abs=1e-12)

    # generalized_svd: a 1-D A is an m x 1 column, with an m x m row metric and a 1 x 1 column metric
    U, Sg, V = generalized_svd(b, np.eye(3), [[1.0]])
    assert U.shape == (3, 3) and Sg.shape == (3, 1) and V.shape == (1, 1)
    np.testing.assert_allclose(U @ Sg @ V.T, b[:, None], atol=1e-12)


# robust_weighted_average: ensembles with a zero (floored) residual variance

@pytest.mark.parametrize("flag", ["includenan", "omitnan"])
@pytest.mark.parametrize("n", [3, 4, 100])
def test_robust_weighted_average_of_zero_ensembles_is_zero(flag, n):
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # no overflow warning from the weights
        out = robust_weighted_average(np.zeros((n, 5)), flag)
    for v in out[:6]:
        np.testing.assert_array_equal(v, np.zeros(5))  # 'omitnan' gave NaN from four ensembles on


@pytest.mark.parametrize("flag", ["includenan", "omitnan"])
def test_robust_weighted_average_of_identical_tiny_ensembles(flag):
    # identical ensembles of a tiny amplitude: every residual variance is at the floor (the smallest normal
    # float), and their inverses overflowed when summed
    row = 1e-160 * np.array([1.0, -2.0, 3.0, 0.5])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        mn, _v, md = robust_weighted_average(np.tile(row, (6, 1)), flag)[:3]
    np.testing.assert_allclose(mn, row, rtol=1e-12)
    np.testing.assert_allclose(md, row, rtol=1e-12)


def test_robust_weighted_average_omitnan_keeps_nan_only_without_support():
    x = np.zeros((6, 4))
    x[:, 3] = np.nan  # no ensemble has the last sample
    x[0, 0] = np.nan
    mn, _v, md = robust_weighted_average(x, "omitnan")[:3]
    np.testing.assert_array_equal(mn, [0.0, 0.0, 0.0, np.nan])
    np.testing.assert_array_equal(md, [0.0, 0.0, 0.0, np.nan])


def test_robust_weighted_average_weights_are_the_normalised_inverse_variances():
    # deterministic ensembles with different noise levels: the estimate equals the explicit weighted sum
    t = np.arange(40.0)
    s = np.sin(2 * np.pi * t / 40)
    x = np.vstack([s + a * np.cos(1.7 * t + k) for k, a in enumerate([0.01, 0.1, 0.5, 2.0])])
    for flag in ("includenan", "omitnan"):
        mn = robust_weighted_average(x, flag)[0]
        vr = np.var(x - x.mean(axis=0), axis=1, ddof=1)
        np.testing.assert_allclose(mn, (1 / vr) @ x / np.sum(1 / vr), rtol=1e-12, atol=1e-14)


# masked_lag_correlation: only the integer lags inside the tolerance are searched

def test_masked_lag_correlation_keeps_the_lag_within_the_tolerance():
    x = np.tile([1.0, -1.0, 2.0, 5.0], 20)  # period 4: correlation 1 at lag 4
    c, lag = masked_lag_correlation(x, 100, [3], band_hz=None)
    assert lag[0] == 3  # within 8 % of 3 (lag 4 was returned, with correlation 1)
    assert c[0] < 0.5
    c4, lag4 = masked_lag_correlation(x, 100, [4], band_hz=None)
    assert lag4[0] == 4 and c4[0] == pytest.approx(1.0)
    # a wider tolerance (40 %: 1.8 to 4.2) reaches lag 4
    assert masked_lag_correlation(x, 100, [3], band_hz=None, tol_pct=40.0)[1][0] == 4


def test_masked_lag_correlation_candidate_lags():
    x = np.cos(0.3 * np.arange(400.0) ** 1.2)

    def best(L, **kw):
        return masked_lag_correlation(x, 100, [L], band_hz=None, min_samples_ms=0, **kw)

    def at(lags_):
        return max((best(l, tol_pct=0.0) for l in lags_), key=lambda r: r[0][0])

    # 25 at 8 %: 23.0 to 27.000000000000004, the integers 23..27 (the bounds are kept)
    c, lag = best(25)
    cr, lr = at(range(23, 28))
    assert lag[0] == lr[0] and c[0] == cr[0]
    # 30 at 8 %: 27.6 to 32.4, the integers 28..32 (27 and 33 were searched too)
    c, lag = best(30)
    cr, lr = at(range(28, 33))
    assert lag[0] == lr[0] and c[0] == cr[0]
    # no integer inside the tolerance: the integer nearest to the lag (half up)
    for L, nearest in ((3.5, 4), (1.4, 1), (2.5, 3), (6.4, 6)):
        c, lag = best(L)
        assert lag[0] == nearest
        assert c[0] == best(nearest, tol_pct=0.0)[0][0]


# boundary inputs

def test_warping_transform_of_one_sample_is_the_identity():
    np.testing.assert_array_equal(warping_transform(1, 1, 1), [[1.0]])  # it was [[0]]
    np.testing.assert_array_equal(warping_transform([0], [0], 3), [[1.0]])
    np.testing.assert_array_equal(warping_transform(1, 1, "2"), [[1.0]])
    with pytest.raises(ValueError, match="monotonically increasing"):
        warping_transform(1, 5, 1)  # one sample cannot be stretched


def test_bp_filter_dft_negative_lower_edge_is_dc():
    x = 1.0 + np.cos(2 * np.pi * 0.2 * np.arange(10))  # DC and the bin 2 of 10
    np.testing.assert_allclose(bp_filter_dft(np.ones(10), -0.1, 0.3), np.ones(10), atol=1e-12)  # it was zeros
    np.testing.assert_allclose(bp_filter_dft(x, -0.1, 0.3), bp_filter_dft(x, 0.0, 0.3), atol=1e-12)
    np.testing.assert_allclose(bp_filter_dft(x, -0.1, 0.3), x, atol=1e-12)
    np.testing.assert_allclose(bp_filter_dft(x, -0.2, 0.1), np.ones(10), atol=1e-12)  # DC only
    np.testing.assert_array_equal(bp_filter_dft(x, -0.2, -0.1), np.zeros(10))  # empty band
    # up to the Nyquist frequency: everything but the Nyquist bin itself (half-open band)
    alt = (-1.0) ** np.arange(10)
    np.testing.assert_allclose(bp_filter_dft(x + alt, -0.1, 0.5), x, atol=1e-12)
    # zero-padded variant, N = 20: bins 0..5 of 20 (the component at 0.2 is bin 4)
    np.testing.assert_allclose(bp_filter_dft_varlen(x, -0.1, 0.3, 20), bp_filter_dft_varlen(x, 0.0, 0.3, 20),
                               atol=1e-12)
    assert np.max(np.abs(bp_filter_dft_varlen(x, -0.1, 0.3, 20))) > 0.5  # it was zeros


def test_instantaneous_signal_params_of_one_sample():
    out = instantaneous_signal_params([2.0], 100.0, 1, [1.0], 0.0)
    assert [len(v) for v in out] == [1] * 8  # f_hilbert was empty
    assert np.isnan(out[6][0])  # no phase derivative
    assert out[0][0] == 2.0 and out[7][0] == 2.0
    out2 = instantaneous_signal_params([1.0, -1.0], 100.0, 1, [1.0], 0.0)
    assert [len(v) for v in out2] == [2] * 8 and np.all(np.isfinite(out2[6]))


def test_fuzzy_c_means_needs_one_iteration():
    data = np.array([0.0, 0.1, 0.2, 5.0, 5.1, 5.2])
    for bad in (0, -1):
        with pytest.raises(ValueError, match="max_iter must be at least 1"):
            fuzzy_c_means(data, 2, None, bad)
    rng(0)
    centers, U, obj = fuzzy_c_means(data, 2, None, 1)
    assert centers.shape == (2, 1) and U.shape == (2, 6) and obj.shape == (1,)


def test_markov_model_next_state_gen_checks_state_and_row():
    stm = np.array([[0.0, 1.0], [1.0, 0.0]])
    for bad in (-1, 2, 0.5, np.nan):
        with pytest.raises(ValueError, match="current_state must be an integer in 0..1"):
            markov_model_next_state_gen(stm, bad)  # -1 returned 0 (the row of the last state)
    with pytest.raises(ValueError, match="STM rows must sum to 1"):
        markov_model_next_state_gen([[0.5, 0.7], [1.0, 0.0]], 0)  # it was accepted
    with pytest.raises(ValueError, match="STM rows must sum to 1"):
        markov_model_next_state_gen([[0.5, 0.2], [1.0, 0.0]], 0)  # whatever the draw
    with pytest.raises(ValueError, match="finite and non-negative"):
        markov_model_next_state_gen([[1.5, -0.5], [1.0, 0.0]], 0)
    with pytest.raises(ValueError, match="finite and non-negative"):
        markov_model_next_state_gen([[np.nan, 1.0], [1.0, 0.0]], 0)
    # only the row of the current state is checked; integer-valued floats are states
    assert markov_model_next_state_gen([[0.0, 1.0], [3.0, 4.0]], 0.0) == 1
    # a refused call leaves the random stream unchanged
    rng(5)
    seq = [markov_model_next_state_gen(np.full((3, 3), 1 / 3), 0) for _ in range(5)]
    rng(5)
    with pytest.raises(ValueError):
        markov_model_next_state_gen(stm, 7)
    assert [markov_model_next_state_gen(np.full((3, 3), 1 / 3), 0) for _ in range(5)] == seq


def _record(tmp_path, names):
    from scipy.io import savemat

    data = np.arange(1.0, 1 + 4 * len(names)).reshape(len(names), 4)
    path = tmp_path / "rec.mat"
    savemat(path, {"data": data, "fs": 500.0, "channel_names": ",".join(names), "units": "uV"})
    return str(path), data


def test_load_and_preprocess_ecg_refuses_ambiguous_and_repeated_leads(tmp_path):
    path, data = _record(tmp_path, ["I", "AVR", "aVR"])
    with pytest.raises(ValueError, match="More than one channel is named avr"):
        load_and_preprocess_ecg(path, ["I", "aVR"])  # the first of the two was taken
    with pytest.raises(ValueError, match="A lead is given twice in lead_list \\(avr\\)"):
        load_and_preprocess_ecg(path, ["I", "AVR", "aVR"])  # the channel names themselves, as a lead list
    np.testing.assert_array_equal(load_and_preprocess_ecg(path, ["i"])[0], data[:1])  # the ambiguous lead not asked
    path, data = _record(tmp_path, ["I", "II", "V1"])
    with pytest.raises(ValueError, match="A lead is given twice in lead_list \\(ii\\)"):
        load_and_preprocess_ecg(path, ["II", "I", "ii"])  # one channel was copied twice
    np.testing.assert_array_equal(load_and_preprocess_ecg(path, ["v1", "I"])[0], data[[2, 0]])


# frozen LSIM family: the documented behavior is unchanged (help and TODO notes only)

def test_gmm_pdf_fast_documented_padding_and_limits():
    def two_channels(v):  # channel 1: two dimensions (first observation v); channel 2: one dimension at its mean
        return gmm_pdf_fast(np.ones((2, 1, 1)), np.zeros((3, 1, 1)), np.ones((3, 1, 1)),
                            np.array([[v], [0.0], [0.0]]), [1, 1], [0, 2, 3], [1, 1])[0].ravel()

    np.testing.assert_allclose(two_channels(0.0), [1 / (2 * np.pi), 1 / np.sqrt(2 * np.pi)], rtol=1e-12)
    # TODO note (kept): a huge residual in channel 1 cancels the terms of channel 2 in the cumulative sum
    assert two_channels(1e9)[1] == pytest.approx(1.0)
    # unused component slots (K = [2, 1]) are padded with variance 1; a zero variance there gives NaN
    P = np.zeros((2, 1, 2))
    P[0, 0, :] = 0.5
    P[1, 0, 0] = 1.0
    sig = np.ones((2, 1, 2))
    ok = gmm_pdf_fast(P, np.zeros((2, 1, 2)), sig, np.zeros((2, 1)), [1, 1], [0, 1, 2], [2, 1])[0].ravel()
    np.testing.assert_allclose(ok, 1 / np.sqrt(2 * np.pi), rtol=1e-12)
    sig[1, 0, 1] = 0.0
    with np.errstate(all="ignore"):
        bad = gmm_pdf_fast(P, np.zeros((2, 1, 2)), sig, np.zeros((2, 1)), [1, 1], [0, 1, 2], [2, 1])[0].ravel()
    assert np.isnan(bad[1]) and bad[0] == pytest.approx(1 / np.sqrt(2 * np.pi))
