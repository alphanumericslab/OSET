"""Tier-2 review items 180, 186, 190 and 194 (2026-12-22), mirrored in
matlab/tests/unit/test_t2_twa_canceller_notch_noise.m.

- 180 ecg_gen_twa: the Markov state is drawn on every beat also with twa_off, so twa_off gives the
  same beats as with alternans for the same seed, without the T-wave scaling.
- 186 event_canceller: cumulative subtraction; overlapping events are all cancelled.
- 190 notch_filter_kalman_adaptive: optional observation variance R; R = var(x) makes the filter
  scale-invariant (the default since item 175 (4), with Qbar = 1e-6*var(x); defaults='legacy' keeps
  the former R = 1).
- 194 colored_noise_gen: the complex DFT is divided by f^(beta/2): a stationary 1/f^beta process.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np
import pytest

from oset._compat import rng as oset_rng
from oset.ecg.modeling.ecg_gen_twa import ecg_gen_twa
from oset.generic.events.event_canceller import event_canceller
from oset.generic.filters.notch_filter_kalman_adaptive import notch_filter_kalman_adaptive
from oset.generic.noise.colored_noise_gen import colored_noise_gen

pytestmark = pytest.mark.unit

TWA_PARAMS = {"f": 1.2, "f_deviations": 0.1, "alpha": [1.2, -5.0, 30.0, -7.5, 0.75], "delta_alpha": 0.1,
              "b": [0.25, 0.1, 0.1, 0.1, 0.4], "delta_b": 0.1,
              "theta": [-np.pi / 3, -np.pi / 12, 0.0, np.pi / 12, np.pi / 2], "delta_theta": 0.1,
              "STM": np.array([[0.0, 1.0], [1.0, 0.0]]), "state0": 0, "T_onset": 0.12, "T_offset": 0.35}


# ---------------------------------------------------------------- 180 ecg_gen_twa
def test_twa_off_gives_the_same_beats_as_twa_on():
    fs, N, seed = 500.0, 5000, 1
    p = {**TWA_PARAMS, "TWA_fluct_factor": 0.2}  # randomize_start: default (True, a random draw too)
    ecg_on, phi_on = ecg_gen_twa(N, fs, p, 200, 2, seed, False)
    ecg_off, phi_off = ecg_gen_twa(N, fs, p, 200, 2, seed, True)
    # same beat lengths and random start: the warped phase is identical
    np.testing.assert_array_equal(phi_off, phi_on)
    # without fluctuation the alternans gain is exactly 1: twa_off equals twa_on bitwise
    ecg_flat, _ = ecg_gen_twa(N, fs, {**p, "TWA_fluct_factor": 0.0}, 200, 2, seed, False)
    np.testing.assert_array_equal(ecg_off, ecg_flat)
    # the difference is confined to the T-wave: zero before the R-peak of every beat ...
    d = ecg_on - ecg_off
    pre_r = phi_on < -0.2
    assert np.max(np.abs(d[pre_r])) <= 1e-12 * np.max(np.abs(ecg_off))
    # ... and of the order of the alternans scaling (0.2) of the T-wave (kernel at phase pi/2) after it
    t_amp = np.max(np.abs(ecg_off[phi_on > 1.0]))
    assert 0.5 * 0.2 * t_amp < np.max(np.abs(d)) <= 1.05 * 0.2 * np.max(np.abs(ecg_off[phi_on > 0.3]))


# ---------------------------------------------------------------- 186 event_canceller
def _sum_of_templates(n, template, idx):
    # signal made of the template repeated at the (0-based) event indexes, cropped at the ends
    h = len(template) // 2
    x = np.zeros(n)
    for k in idx:
        for j in range(-h, h + 1):
            if 0 <= k + j < n:
                x[k + j] += template[j + h]
    return x


def test_event_canceller_overlapping_events_cancelled_exactly():
    template = np.sin(np.linspace(0, 3 * np.pi, 101)) * np.hanning(101) + 0.3  # 101 samples
    idx = np.array([20, 80, 140, 200, 230, 290, 390])  # spacings 60, 30, 100 < 101: overlaps; ends cropped
    x = _sum_of_templates(400, template, idx)
    assert np.max(np.abs(event_canceller(x, template, idx))) <= 1e-12 * np.max(np.abs(x))
    # any orientation: column signal and template, row indexes
    y = event_canceller(x[:, None], template[:, None], idx[None, :])
    assert y.shape == (400, 1) and np.max(np.abs(y)) <= 1e-12 * np.max(np.abs(x))


def test_event_canceller_non_overlapping_unchanged():
    # the former (non-cumulative) result, bitwise, when the events do not overlap
    x = np.random.default_rng(2).standard_normal(1000)
    template = np.random.default_rng(3).standard_normal(51)
    idx = np.array([10, 100, 200, 351, 500, 990])  # spacings >= 51; both ends cropped
    legacy = x.copy()
    for k in idx:
        start, stop = max(k - 25, 0), min(k + 25, 999)
        legacy[start:stop + 1] = x[start:stop + 1] - template[25 - (k - start):25 + (stop - k) + 1]
    np.testing.assert_array_equal(event_canceller(x, template, idx), legacy)


# ---------------------------------------------------------------- 190 notch_filter_kalman_adaptive
def _mains(scale):
    fs = 500.0
    t = np.arange(3000) / fs
    ecg = np.exp(-((t % 0.8) - 0.4) ** 2 / (2 * 0.01 ** 2))
    return scale * (ecg + 0.3 * np.sin(2 * np.pi * 50 * t + 0.4) * (1 + 0.5 * (t > 3))), fs


def test_notch_adaptive_default_r_is_var_x_legacy_one():
    # default R = var(x) and Qbar = 1e-6*var(x) (item 175, 4); defaults='legacy': R = 1 and
    # Qbar = 1e-4*max(abs(x))**2, the former defaults
    x, fs = _mains(1.0)
    v = np.var(x, ddof=1)
    a = notch_filter_kalman_adaptive(x, 50.0, fs, 0.2)
    b = notch_filter_kalman_adaptive(x, 50.0, fs, 0.2, 1e-6 * v, None, None, v)
    for u, w in zip(a, b):
        np.testing.assert_array_equal(u, w)
    a = notch_filter_kalman_adaptive(x, 50.0, fs, 0.2, defaults="legacy")
    b = notch_filter_kalman_adaptive(x, 50.0, fs, 0.2, 1e-4 * np.max(np.abs(x)) ** 2, None, None, 1.0)
    for u, w in zip(a, b):
        np.testing.assert_array_equal(u, w)
    # a given Qbar or R wins with either defaults
    for d in ("scale-invariant", "legacy"):
        a = notch_filter_kalman_adaptive(x, 50.0, fs, 0.2, 1e-3, None, None, 0.5, d)
        b = notch_filter_kalman_adaptive(x, 50.0, fs, 0.2, 1e-3, None, None, 0.5)
        for u, w in zip(a, b):
            np.testing.assert_array_equal(u, w)
    with pytest.raises(ValueError, match="defaults"):
        notch_filter_kalman_adaptive(x, 50.0, fs, 0.2, defaults="unit")


def test_notch_adaptive_r_var_x_is_scale_invariant():
    x, fs = _mains(1.0)  # mV
    c = 1000.0  # mV -> uV
    y_mv = notch_filter_kalman_adaptive(x, 50.0, fs, 0.2, None, None, None, np.var(x, ddof=1))[1]
    y_uv = notch_filter_kalman_adaptive(c * x, 50.0, fs, 0.2, None, None, None, np.var(c * x, ddof=1))[1]
    np.testing.assert_allclose(y_uv, c * y_mv, rtol=1e-9, atol=1e-9 * c * np.max(np.abs(y_mv)))
    # the default pair is scale-invariant (outputs scale with x)
    d_mv = notch_filter_kalman_adaptive(x, 50.0, fs, 0.2)[:2]
    d_uv = notch_filter_kalman_adaptive(c * x, 50.0, fs, 0.2)[:2]
    for u, w in zip(d_mv, d_uv):
        np.testing.assert_allclose(w, c * u, rtol=1e-9, atol=1e-9 * c * np.max(np.abs(u)))
    # with the legacy defaults (R = 1) the filter depends on the units (documented)
    d_mv = notch_filter_kalman_adaptive(x, 50.0, fs, 0.2, defaults="legacy")[1]
    d_uv = notch_filter_kalman_adaptive(c * x, 50.0, fs, 0.2, defaults="legacy")[1]
    assert np.max(np.abs(d_uv - c * d_mv)) > 1e-3 * c * np.max(np.abs(d_mv))


def test_notch_adaptive_zero_r_warns():
    x, fs = _mains(1.0)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:  # R = 0 is legal but may make the smoother covariances singular
            notch_filter_kalman_adaptive(x, 50.0, fs, 0.2, None, None, None, 0.0)
        except np.linalg.LinAlgError:
            pass
    assert any(issubclass(w.category, UserWarning)
               and "R (observation noise) is zero" in str(w.message) for w in caught)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        notch_filter_kalman_adaptive(x, 50.0, fs, 0.2)  # the default R does not warn


# ---------------------------------------------------------------- 194 colored_noise_gen
@pytest.mark.parametrize("beta", [0.0, 1.0, 2.0])
def test_colored_noise_stationary_with_power_law_spectrum(beta):
    M, L = 1000, 1000
    oset_rng(5)
    X = np.array([colored_noise_gen(1.0, L, 1.0, beta) for _ in range(M)])
    m, v = X.mean(axis=0), X.var(axis=0)
    # ensemble mean ~0 at both ends and at the centre (was about 0.4 (beta 1) and 1 (beta 2) at the ends)
    for seg in (slice(0, 20), slice(L // 2 - 10, L // 2 + 10), slice(L - 20, L)):
        assert np.mean(np.abs(m[seg])) < 0.1
    # variance without dips (was about 0.56 or less at one sample)
    assert np.min(v) > 0.75
    # mean periodogram (Hann window) falls as 1/f^beta
    P = np.mean(np.abs(np.fft.rfft(X * np.hanning(L), axis=1)) ** 2, axis=0)
    k = np.arange(5, 200)
    slope = np.polyfit(np.log(k), np.log(P[k]), 1)[0]
    assert slope == pytest.approx(-beta, abs=0.1)
