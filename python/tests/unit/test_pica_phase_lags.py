"""Regression tests of the phase-matched lags of periodic component analysis (matlab_issues item
143): find_in_phase_samples is the lag search shared by calculate_time_lags, pica_matrices,
pica_matrices_double_peaks and the phase mode of synchronous_phase_samples. Its window
t + min(RR) ... t + max(RR) always holds the sample of equal phase of the next beat and never t
itself: a missed or false R-peak (RR range >= mean RR) no longer gives zero lags (T1 = t, the
lagged covariance equal to the covariance), every lag is within one beat, and the pairs of
regular rhythms are those of the former window t + prd - w ... t + prd + w. Mirrored by
matlab/tests/unit/test_pica_phase_lags.m.
"""

import numpy as np
import pytest

from oset._compat import mround
from oset.bss.periodic import calculate_time_lags, pica_matrices, pica_matrices_double_peaks
from oset.ecg.phase import find_in_phase_samples, phase_calculator, synchronous_phase_samples

pytestmark = pytest.mark.unit


def _peaks(rr, first=50, n=None):
    """R-peak impulse train with the given RR intervals (samples), first R-peak at index first."""
    r = first + np.r_[0, np.cumsum(rr)]
    peaks = np.zeros(n if n is not None else r[-1] + 60)
    peaks[r] = 1
    return peaks


def _signals(peaks):
    """Three mixed channels: a pseudo-periodic ECG-like source locked to the phase and two noises."""
    phase = phase_calculator(peaks)[0]
    rng = np.random.default_rng(0)
    s = np.vstack([np.exp(-phase ** 2 / 0.02), rng.standard_normal(len(peaks)), rng.standard_normal(len(peaks))])
    return np.array([[1.0, 0.5, 0.2], [0.3, 1.0, 0.4], [0.6, 0.2, 1.0]]) @ s


def _old_window_lags(peaks, phase):
    """Former window t + prd - w ... t + prd + w (circular distance), 0-based, for comparison."""
    rr = np.diff(np.flatnonzero(peaks))
    prd, w = mround(np.mean(rr)), int(rr.max() - rr.min())
    nn = len(peaks) - prd - w
    T1 = np.zeros(nn, dtype=int)
    for t in range(nn):
        lo, hi = max(t + prd - w, 0), t + prd + w
        d = np.mod(np.abs(phase[t] - phase[lo:hi + 1]), 2 * np.pi)
        T1[t] = lo + np.argmin(np.minimum(d, 2 * np.pi - d))
    return np.arange(nn), T1


# One missed beat: RR of 100 samples with one 220-sample interval (prd 104, w 120 >= prd)
MISSED = _peaks(np.r_[np.full(10, 100), 220, np.full(17, 100)])
# Regular rhythm with RR variability (w = 8 < prd = 100)
REGULAR = _peaks(np.tile([100, 103, 97, 101, 99, 104, 96, 102, 98, 100], 3))


def _lag_functions(peaks):
    phase = phase_calculator(peaks)[0]
    return {
        "find_in_phase_samples": find_in_phase_samples(peaks, phase),
        "calculate_time_lags": calculate_time_lags(peaks, phase),
        "synchronous_phase_samples": synchronous_phase_samples(peaks, phase),
    }


@pytest.mark.parametrize("name", ["find_in_phase_samples", "calculate_time_lags", "synchronous_phase_samples"])
def test_missed_beat_lags_are_in_the_next_beat(name):
    # the former window contained t itself: 100 % zero lags (calculate_time_lags raised); now every
    # lag is between the shortest and the longest RR and T1 lies in the beat after that of T0
    T0, T1 = _lag_functions(MISSED)[name]
    assert len(T0) == len(MISSED) - 104 - 120
    lag = T1 - T0
    assert lag.min() >= 100 and lag.max() <= 220
    R = np.flatnonzero(MISSED)
    beat = lambda n: np.searchsorted(R, n, side="right")  # beat index: number of R-peaks <= n
    # T1 in the next beat, or at its closing R-peak when the equal-phase instant falls between the
    # last sample of the next beat and that R-peak (rounding to the nearest sample)
    assert np.all((beat(T1) == beat(T0) + 1) | (beat(T1 - 1) == beat(T0) + 1))
    # the former window gives T1 = t, which the new search excludes
    _, T1_old = _old_window_lags(MISSED, phase_calculator(MISSED)[0])
    assert np.all(T1_old == T0)


def test_regular_rhythm_pairs_unchanged():
    # when the former window did not contain t, the pairs are the same
    phase = phase_calculator(REGULAR)[0]
    T0_old, T1_old = _old_window_lags(REGULAR, phase)
    for T0, T1 in _lag_functions(REGULAR).values():
        np.testing.assert_array_equal(T0, T0_old)
        np.testing.assert_array_equal(T1, T1_old)
    assert (T1_old - T0_old).min() >= 96 and (T1_old - T0_old).max() <= 104


def test_pica_matrices_lagged_covariance_with_a_missed_beat():
    # the lagged covariance used to equal the covariance (zero lags); it is now the one-beat-lagged
    # covariance on the pairs of find_in_phase_samples
    x = _signals(MISSED)
    A, B = pica_matrices(x, MISSED)
    T0, T1 = find_in_phase_samples(MISSED, phase_calculator(MISSED)[0])
    # sample averages over the reference samples (matlab_issues item 212)
    np.testing.assert_allclose(A, (x[:, T0] @ x[:, T1].T + x[:, T1] @ x[:, T0].T) / 2 / len(T0), rtol=1e-12)
    np.testing.assert_allclose(B, x[:, T0] @ x[:, T0].T / len(T0), rtol=1e-12)
    assert np.linalg.norm(A - B) > 0.1 * np.linalg.norm(B)
    # same matrices from the double-peak version; AA with the missed-beat train as second sequence
    reg = np.r_[REGULAR, np.zeros(max(len(MISSED) - len(REGULAR), 0))]
    A2, AA, B2 = pica_matrices_double_peaks(x, reg[:len(MISSED)], MISSED)
    np.testing.assert_allclose(AA, A, rtol=1e-12)
    assert A2.shape == B2.shape == (3, 3)


def test_pica_matrices_regular_rhythm_unchanged():
    # regular rhythm: A from the pairs of the former window
    x = _signals(REGULAR)
    A, B = pica_matrices(x, REGULAR)
    T0, T1 = _old_window_lags(REGULAR, phase_calculator(REGULAR)[0])
    # sample averages over the reference samples (matlab_issues item 212)
    np.testing.assert_allclose(A, (x[:, T0] @ x[:, T1].T + x[:, T1] @ x[:, T0].T) / 2 / len(T0), rtol=1e-12)
    np.testing.assert_allclose(B, x[:, T0] @ x[:, T0].T / len(T0), rtol=1e-12)


def test_nan_phases_and_fewer_than_two_peaks():
    # NaN phases are skipped by the search (the closest non-NaN phase is kept), and fewer than two
    # R-peaks give empty outputs (same behaviour in MATLAB and Python)
    phase = phase_calculator(REGULAR)[0]
    _, T1 = find_in_phase_samples(REGULAR, phase)
    ph = phase.copy()
    k = np.arange(0, 50, 10)  # isolated samples (their windows hold a single NaN)
    ph[T1[k]] = np.nan  # hide their best matches
    _, T1n = find_in_phase_samples(REGULAR, ph)
    assert not np.any(np.isnan(ph[T1n[k]]))
    assert np.all(np.abs(T1n[k] - T1[k]) == 1)  # the neighbouring sample
    p1 = np.zeros(300)
    p1[99] = 1
    T0, T1 = find_in_phase_samples(p1, np.zeros(300))
    assert T0.size == 0 and T1.size == 0


# Two missed beats in a variable rhythm: RR of 96 to 104 samples with intervals of 210 and 205
# (max(RR) >= 2*min(RR): the window t + 96 ... t + 210 also holds the beat after next)
_BASE = [100, 103, 97, 101, 99, 104, 96, 102, 98, 100]
TWO_MISSED = _peaks(np.r_[_BASE, 210, _BASE, 205, _BASE])


@pytest.mark.parametrize("name", ["find_in_phase_samples", "calculate_time_lags", "synchronous_phase_samples"])
def test_two_missed_beats_lags_stay_in_the_next_beat(name):
    # the search is restricted to the next phase cycle: the sample of the beat after next was kept
    # whenever its phase was closer (1153 of the 3304 pairs); now every T1 is in the next beat
    T0, T1 = _lag_functions(TWO_MISSED)[name]
    assert len(T0) == len(TWO_MISSED) - 107 - 114
    R = np.flatnonzero(TWO_MISSED)
    beat = lambda n: np.searchsorted(R, n, side="right")  # beat index: number of R-peaks <= n
    assert np.all((beat(T1) == beat(T0) + 1) | (beat(T1 - 1) == beat(T0) + 1))
    assert (T1 - T0).min() >= 96 and (T1 - T0).max() <= 210


def test_two_missed_beats_pica_matrices():
    # pica_matrices and pica_matrices_double_peaks: lagged covariance on the next-beat pairs
    x = _signals(TWO_MISSED)
    T0, T1 = find_in_phase_samples(TWO_MISSED, phase_calculator(TWO_MISSED)[0])
    R = np.flatnonzero(TWO_MISSED)
    beat = lambda n: np.searchsorted(R, n, side="right")
    assert np.all((beat(T1) == beat(T0) + 1) | (beat(T1 - 1) == beat(T0) + 1))
    A, B = pica_matrices(x, TWO_MISSED)
    # sample averages over the reference samples (matlab_issues item 212)
    np.testing.assert_allclose(A, (x[:, T0] @ x[:, T1].T + x[:, T1] @ x[:, T0].T) / 2 / len(T0), rtol=1e-12)
    np.testing.assert_allclose(B, x[:, T0] @ x[:, T0].T / len(T0), rtol=1e-12)
    A2, AA, B2 = pica_matrices_double_peaks(x, TWO_MISSED, TWO_MISSED)
    for M, ref in ((A2, A), (AA, A), (B2, B)):
        np.testing.assert_allclose(M, ref, rtol=1e-12)


def test_single_channel_any_orientation():
    # a single-channel x may be a 1-D array, a row or a column vector (a column raised IndexError)
    x = _signals(REGULAR)[0]
    A, B = pica_matrices(x, REGULAR)
    for xx in (x[None, :], x[:, None]):
        Ac, Bc = pica_matrices(xx, REGULAR)
        np.testing.assert_array_equal(Ac, A)
        np.testing.assert_array_equal(Bc, B)
    assert A.shape == (1, 1)
    A2, AA, B2 = pica_matrices_double_peaks(x[:, None], REGULAR, REGULAR)
    for M, ref in ((A2, A), (AA, A), (B2, B)):
        np.testing.assert_array_equal(M, ref)
