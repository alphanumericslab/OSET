"""Regression tests of the trivial fixes of the review round in oset.ecg (2026, batch ecg-a): empty operands of the
LSIM MATLAB-semantics helpers, the guard clipping of ecg_den_seg_wise_smoother and the sample count of
ecg_den_wavelet with more channels than samples, single-lead orientation in ecg_polarity, unknown dist in findknots,
3 x K parameter matrices in gaus_fit and gaus_grad, column kernel parameters in the stochastic ECG/VCG generators,
missing points in the morphology level_at, a flat extent in pace_spike_remove and short records in
find_in_phase_samples and synchronous_phase_samples. Mirrored by matlab/tests/unit/test_review_fixes_ecg_a.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset._compat import rng as oset_rng
from oset.ecg.delineation._matlab_semantics import mn, mx, rng
from oset.ecg.denoising.ecg_den_seg_wise_smoother import ecg_den_seg_wise_smoother
from oset.ecg.denoising.ecg_den_wavelet import ecg_den_wavelet
from oset.ecg.features.ecg_polarity import ecg_polarity
from oset.ecg.modeling.ecg_gen_inv_t_wave import ecg_gen_inv_t_wave
from oset.ecg.modeling.ecg_gen_stochastic import ecg_gen_stochastic
from oset.ecg.modeling.ecg_gen_twa import ecg_gen_twa
from oset.ecg.modeling.ecg_gen_warping import ecg_gen_warping
from oset.ecg.modeling.findknots import findknots
from oset.ecg.modeling.gaus_fit import gaus_fit
from oset.ecg.modeling.gaus_grad import gaus_grad
from oset.ecg.modeling.gaus_val import gaus_val
from oset.ecg.modeling.vcg_gen_stochastic import vcg_gen_stochastic
from oset.ecg.morphology._morphology_common import level_at
from oset.ecg.pacing.pace_spike_remove import pace_spike_remove
from oset.ecg.phase.find_in_phase_samples import find_in_phase_samples
from oset.ecg.phase.phase_calculator import phase_calculator
from oset.ecg.phase.synchronous_phase_samples import synchronous_phase_samples

pytestmark = pytest.mark.unit

# Kernel parameters of the generator tests (P, Q, R, S, T)
ALPHA = np.array([1.2, -5.0, 30.0, -7.5, 0.75])
B = np.array([0.25, 0.1, 0.1, 0.1, 0.4])
THETA = np.array([-np.pi / 3, -np.pi / 12, 0.0, np.pi / 12, np.pi / 2])


def test_matlab_semantics_empty_operands():
    # MATLAB []:5 and max([], 3) are empty
    assert rng(np.zeros(0), 5).size == 0
    assert rng(1, np.zeros(0)).size == 0
    assert np.isnan(rng(np.nan, 5)).all() and rng(np.nan, 5).size == 1
    assert np.size(mx(np.zeros(0), 3)) == 0
    assert np.size(mn(3, np.zeros(0))) == 0
    assert mx(2, np.nan, 5) == 5


def test_seg_wise_smoother_more_channels_than_samples():
    x = np.random.default_rng(0).standard_normal((40, 30))
    y, y1 = ecg_den_seg_wise_smoother(x, 2, 10, 1.0)
    assert y.shape == (40, 30) and y1.shape == (40, 30)
    # each channel is smoothed independently: the first channel alone gives the same result
    y_one = ecg_den_seg_wise_smoother(x[:1], 2, 10, 1.0)[0]
    assert np.allclose(y[:1], y_one)


def test_wavelet_more_channels_than_samples():
    x = np.random.default_rng(0).standard_normal((40, 30))
    params = {"WLEVELS": [2], "WNAME": ["db2"]}
    y_med, y_mean = ecg_den_wavelet(x, params)
    assert y_med.shape == (40, 30) and y_mean.shape == (40, 30)


def _spiky(fs=500.0, n=5000, sign=1.0):
    k = np.arange(n)
    x = np.zeros(n)
    x[k % 400 == 100] = 1.0
    x = np.convolve(x, np.ones(10) / 10)[:n]
    return sign * x + 0.01 * np.cos(2 * np.pi * 0.3 * k / fs)


def test_polarity_single_lead_one_value():
    fs = 500.0
    for sign in (1.0, -1.0):
        x = _spiky(fs, sign=sign)
        p = ecg_polarity(x, fs)
        assert np.ndim(p) == 0
        assert bool(p) == (sign > 0)
        assert bool(p) == bool(ecg_polarity(x[None, :], fs)[0])


def test_findknots_unknown_dist_raises():
    x = np.sin(np.linspace(0, 6, 100))
    with pytest.raises(ValueError):
        findknots(x, 5, "euclidean")
    assert np.array_equal(findknots(x, 5), findknots(x, 5, "Value"))
    findknots(x, 5, "Euclidean")


def test_findknots_default_is_unit_independent():
    # the default value distance gives the same knots in mV, V and uV (and with an added line); on
    # a beat in mV it equals the Euclidean distance, which in uV picks other knots
    from oset.ecg.modeling.gaus_val import gaus_val

    t = np.arange(400) / 500
    x = np.ravel(gaus_val(t, [0.1, 0.02, 0.2, 1, 0.01, 0.35, 0.3, 0.04, 0.6]))
    for n in (5, 7, 9):
        k = findknots(x, n)
        for y in (1e-3 * x, 1e3 * x, x + 0.5 + 2 * t):
            np.testing.assert_array_equal(findknots(y, n), k)
        np.testing.assert_array_equal(findknots(x, n, "Euclidean"), k)
    np.testing.assert_array_equal(findknots(x, 9), [0, 160, 166, 175, 185, 191, 255, 300, 399])
    assert not np.array_equal(findknots(1e3 * x, 9, "Euclidean"), findknots(x, 9, "Euclidean"))


def test_gaus_grad_matrix_parameters_column_wise():
    t = np.arange(400) / 500
    P = np.array([[0.1, 1.0], [0.02, 0.01], [0.2, 0.35]])
    assert np.allclose(gaus_grad(t, P), gaus_grad(t, P.T.ravel()))


def test_gaus_fit_matrix_prior_mean_column_wise():
    t = np.arange(400) / 500
    P = np.array([[0.1, 1.0], [0.02, 0.01], [0.2, 0.35]])
    x = gaus_val(t, P)
    cov = np.eye(6) * 1e-4
    p_mat = gaus_fit(t, x, P * 1.1, None, None, P, cov, 0.01)[0]
    p_vec = gaus_fit(t, x, P * 1.1, None, None, P.T.ravel(), cov, 0.01)[0]
    assert np.allclose(np.ravel(p_mat), np.ravel(p_vec))


def test_ecg_generators_column_parameters():
    # Python already accepted any orientation; MATLAB now does too (same check there)
    oset_rng(1)
    e_row = ecg_gen_stochastic(2000, 500.0, 1.2, 0.1, ALPHA, 0.1, B, 0.1, THETA, 0.1, -np.pi)[0]
    oset_rng(1)
    e_col = ecg_gen_stochastic(2000, 500.0, 1.2, 0.1, ALPHA[:, None], 0.1, B[:, None], 0.1, THETA[:, None], 0.1,
                               -np.pi)[0]
    assert np.allclose(np.ravel(e_row), np.ravel(e_col))
    q = {"f": 1.2, "f_deviations": 0.1, "alpha": ALPHA, "delta_alpha": 0.1, "b": B, "delta_b": 0.1,
         "theta": THETA, "delta_theta": 0.1, "randomize_start": False}
    qc = {**q, "alpha": ALPHA[:, None], "b": B[:, None], "theta": THETA[:, None]}
    t_wave = {"T_onset": 0.1, "T_offset": 0.4}
    twa = {**t_wave, "STM": np.array([[0.1, 0.9], [0.9, 0.1]]), "TWA_fluct_factor": 0.2, "state0": 0}
    for gen in (lambda p: ecg_gen_warping(2000, 500.0, p, 200, 2),
                lambda p: ecg_gen_inv_t_wave(2000, 500.0, {**p, **t_wave}, 200, 2, 1),
                lambda p: ecg_gen_twa(2000, 500.0, {**p, **twa}, 200, 2, 1)):
        oset_rng(1)
        e_row = gen(q)[0]
        oset_rng(1)
        e_col = gen(qc)[0]
        assert np.allclose(np.ravel(e_row), np.ravel(e_col))


def test_vcg_stochastic_column_parameters():
    row = {c: ALPHA for c in "xyz"}, {c: B for c in "xyz"}, {c: THETA for c in "xyz"}
    col = tuple({c: v[c][:, None] for c in "xyz"} for v in row)
    oset_rng(1)
    v_row = vcg_gen_stochastic(2000, 500.0, 1.2, 0.1, row[0], 0.1, row[1], 0.1, row[2], 0.1, -np.pi)[0]
    oset_rng(1)
    v_col = vcg_gen_stochastic(2000, 500.0, 1.2, 0.1, col[0], 0.1, col[1], 0.1, col[2], 0.1, -np.pi)[0]
    for c in "xyz":
        assert np.allclose(np.ravel(v_row[c]), np.ravel(v_col[c]))


def test_level_at_missing_point_is_nan():
    x = np.arange(10.0)
    assert np.isnan(level_at(x, None, 500.0, 10.0))
    assert np.isnan(level_at(x, np.nan, 500.0, 10.0))
    assert level_at(x, 4, 500.0, 2.0) == pytest.approx(4.0)


def test_pace_spike_remove_flat_extent():
    x = np.arange(50.0) ** 2
    assert np.array_equal(pace_spike_remove(x, [20], 500.0, extent=[20, 21]),
                          pace_spike_remove(x, [20], 500.0, extent=[[20], [21]]))
    # several spikes: [first1, last1, first2, last2] read column-wise, as MATLAB reshape(extent, 2, [])
    assert np.array_equal(pace_spike_remove(x, [], 500.0, extent=[10, 11, 30, 32]),
                          pace_spike_remove(x, [], 500.0, extent=[[10, 30], [11, 32]]))


def test_phase_samples_short_record_empty():
    peaks = np.zeros(120)
    peaks[[5, 95, 100]] = 1
    phase = phase_calculator(peaks)[0]
    for f in (find_in_phase_samples, synchronous_phase_samples):
        T0, T1 = f(peaks, phase)
        assert np.size(T0) == 0 and np.size(T1) == 0
