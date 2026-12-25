"""Unit tests of oset.ecg.delineation.half_gaussian_bounds on synthetic waves, ported from the ecg-diagnosis
project (tests/delineate/test_half_gaussian_r97.py).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.delineation.half_gaussian_bounds import envelope_poly_peak, half_gaussian_bounds

FS = 500.0


N = 600


PEAK = 300


LEFT_LEVEL_UV = 30


LEFT_AMP_UV = 200


LEFT_SD = 15


RIGHT_LEVEL_UV = 10


RIGHT_AMP_UV = 220


RIGHT_SD = 30


WIN_FROM = 150


WIN_TO = 500


ONSET = 255


OFFSET = 390


def _gauss(t, at, sd, amp):
    """A Gaussian: peak `at` and SD `sd` (samples), amplitude `amp` (µV)."""
    return amp * np.exp(-0.5 * ((t - at) / sd) ** 2)


def _asym(noise=3.0, seed=0):
    """The asymmetric wave with white noise of SD `noise` (µV), generator `seed`."""
    t = np.arange(N, dtype=float)
    x = np.where(t < PEAK, LEFT_LEVEL_UV + _gauss(t, PEAK, LEFT_SD, LEFT_AMP_UV),
                 RIGHT_LEVEL_UV + _gauss(t, PEAK, RIGHT_SD, RIGHT_AMP_UV))
    return x + np.random.default_rng(seed).normal(0, noise, N)


def test_each_side_has_its_own_width_and_level():
    on_tol, off_tol = 2, 3          # samples, accepted bound errors
    level_tol_uv = 3                # µV, accepted level error
    r = half_gaussian_bounds(_asym(), FS, PEAK, WIN_FROM, WIN_TO)
    assert abs(r["onset"] - ONSET) <= on_tol and abs(r["offset"] - OFFSET) <= off_tol   # 300 -/+ 3 x 15, 3 x 30
    assert abs(r["level_left"] - LEFT_LEVEL_UV) < level_tol_uv and abs(r["level_right"] - RIGHT_LEVEL_UV) < level_tol_uv


def test_a_negative_wave_with_its_polarity():
    on_tol = 2                      # samples, accepted onset error
    x = -_asym()
    r = half_gaussian_bounds(x, FS, PEAK, WIN_FROM, WIN_TO, pol=-1)
    assert abs(r["onset"] - ONSET) <= on_tol and r["amp_left"] < 0


def test_residual_multiplier_falls_with_noise():
    clean_uv, noisy_uv = 1.0, 20.0  # µV, SD of the noise of the two fits
    k_clean = half_gaussian_bounds(_asym(clean_uv), FS, PEAK, WIN_FROM, WIN_TO, k="noise")["k_right"]
    k_noisy = half_gaussian_bounds(_asym(noisy_uv), FS, PEAK, WIN_FROM, WIN_TO, k="noise")["k_right"]
    assert k_clean > k_noisy > 1.0


def test_envelope_polynomial_bridges_the_lobes_of_a_biphasic_wave():
    n = 400                         # samples, signal length
    from_, to = 120, 290            # samples, the fit window
    between = (185, 225)            # samples, between the two lobes
    t = np.arange(n, dtype=float)
    wave = _gauss(t, at=180, sd=18, amp=150) - _gauss(t, at=230, sd=18, amp=160)
    env = np.abs(wave)
    c = envelope_poly_peak(env, from_, to)
    assert between[0] <= c <= between[1]


def test_tangent_meets_the_fitted_baseline_two_widths_out():
    """R98: the tangent at the steepest descent of a Gaussian meets its baseline two widths from the centre
    (aha4:5's tangent method, on the level fitted on that side)."""
    from oset.ecg.delineation.half_gaussian_bounds import tangent_baseline_bound
    win_to = 550                    # sample, end of the search window
    right_end, left_end = 360, 240  # samples, 300 +/- 2 x 30
    tol = 1.0                       # samples, accepted error
    t = np.arange(N, dtype=float)
    x = RIGHT_LEVEL_UV + _gauss(t, PEAK, RIGHT_SD, RIGHT_AMP_UV)
    hg = half_gaussian_bounds(x, FS, PEAK, WIN_FROM, win_to)
    assert abs(tangent_baseline_bound(x, FS, PEAK, WIN_FROM, win_to, +1, "right", hg["level_right"]) - right_end) < tol
    assert abs(tangent_baseline_bound(x, FS, PEAK, WIN_FROM, win_to, +1, "left", hg["level_left"]) - left_end) < tol
