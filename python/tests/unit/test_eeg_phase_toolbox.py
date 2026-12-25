"""EEG phase analysis (Cerebral Signal Phase Analysis toolbox): phase estimators, features, PLV, AR synthesis."""

import numpy as np
import pytest

from oset._compat import rng
from oset.eeg.connectivity import plv_raw_sig
from oset.eeg.modeling import eeg_gen_ar
from oset.eeg.phase import (
    phase_est_tfp,
    phase_est_trad,
    phase_est_zppp,
    phase_features,
    phase_features_multi_ch,
    phase_features_single_ch,
)

pytestmark = pytest.mark.unit

FS = 128.0
T = np.arange(1024) / FS


def test_trad_phase_of_a_sinusoid():
    # each row keeps k +/- WS/2 Hz (open issue 18): with WS = 4 Hz a 6 Hz tone is in the rows of
    # 5-7 Hz with its amplitude, frequency and phase (no lag), and not in the rows of 1-2 Hz (stop band)
    x = np.cos(2 * np.pi * 6 * T + 0.4)
    phase, f, amp = phase_est_trad(x, FS, 4, 8, 64)
    assert phase.shape == (8, len(x))
    m = slice(200, -200)
    a = np.median(amp[:, m], axis=1)
    np.testing.assert_allclose(a[[4, 5, 6]], 1, atol=0.01)
    assert np.all(a[:2] < 0.01)
    np.testing.assert_allclose(np.median(f[[4, 5, 6], m], axis=1), 6, atol=0.01)
    err = np.angle(np.exp(1j * (phase[5, m] - (2 * np.pi * 6 * T[m] + 0.4))))
    assert np.max(np.abs(err)) < 0.01
    with pytest.raises(ValueError):  # max_f + WS must be below fs/2
        phase_est_trad(x, FS, 4, 61, None)


def test_zppp_and_tfp_track_the_frequency():
    x = np.cos(2 * np.pi * 10 * T)
    rng(1)
    _, f, _ = phase_est_zppp(x, FS, 4, 12, 64, 2)
    assert np.median(f[9, 200:-200]) == pytest.approx(10, abs=0.1)
    rng(1)  # pert_size = 0: every filter is the designed one (open issue 19)
    p0 = phase_est_zppp(x, FS, 4, 12, 64, 2, 0)[0]
    np.testing.assert_allclose(p0, phase_est_zppp(x, FS, 4, 12, 64, 0)[0], atol=1e-9)
    with pytest.raises(ValueError):
        phase_est_zppp(x, FS, 4, 12, 64, 2, 1)
    rng(2)
    _, f, _amp = phase_est_tfp(x, FS, 10, 4, None, None, None, 3)
    assert np.median(f[200:-200]) == pytest.approx(10, abs=0.1)


def test_zppp_rows_at_exact_frequencies():
    # matlab_issues item 56: row k is the band at exactly k Hz with its amplitude (an 8 Hz tone at
    # fs = 1000 Hz was read from the 10 Hz bin of ndft = 100, with half its amplitude)
    fs = 1000.0
    t = np.arange(4000) / fs
    x = 2 * np.cos(2 * np.pi * 8 * t + 0.4)
    rng(1)
    phase, f, amp = phase_est_zppp(x, fs, 4, 10, None, 2)
    m = slice(1000, -1000)
    a = np.median(amp[:, m], axis=1)
    assert a[7] == pytest.approx(2, abs=0.1)
    assert np.all(a[:4] < 0.2)  # outside the band 8 +/- 4 Hz
    assert np.median(f[7, m]) == pytest.approx(8, abs=0.01)
    err = np.angle(np.exp(1j * (phase[7, m] - (2 * np.pi * 8 * t[m] + 0.4))))
    assert np.max(np.abs(err)) < 0.15
    with pytest.raises(ValueError):  # max_f + WS must be below fs/2
        phase_est_zppp(x, 128, 4, 61, None, 0)


def test_phase_features_events():
    ph = np.concatenate([np.linspace(0, 10, 300), 10.5 + np.linspace(0, 10, 300)])  # one phase jump
    _IF, PR, PS, _PL = phase_features(ph, FS, 0.2)
    assert np.count_nonzero(PS) == 2 and np.all(np.isin(np.abs(PR), [1.002]))
    PR, PS, _PL, _PDV, PD = phase_features(np.vstack([ph, np.linspace(0, 20, 600)]), FS, 0.2)
    assert PD.shape == (600,) and np.count_nonzero(PS) >= 1
    two = phase_features(ph, FS, 0.2, np.linspace(0, 20, 600))  # the 2 x N form equals two sequences
    for a, b in zip((PR, PS, _PL, _PDV, PD), two):
        np.testing.assert_array_equal(a, b)


def test_single_and_two_channel_features_and_plv():
    x = np.cos(2 * np.pi * 6 * T)
    y = np.cos(2 * np.pi * 6 * T + 0.7)
    IF, *_ = phase_features_single_ch("Trad", x, FS, 6, 4, 64, None)
    assert np.median(IF[200:-200]) == pytest.approx(6, abs=0.05)
    _PR, _PS, _PL, _PDV, PD = phase_features_multi_ch("Trad", x, y, FS, 6, 4, 64, None)
    assert np.median(PD[200:-200]) == pytest.approx(-0.7, abs=0.05)
    assert plv_raw_sig("Trad", x, FS, 6, 4, 64, None, y) > 0.95
    P = plv_raw_sig("Trad", np.vstack([x, y, np.random.default_rng(0).standard_normal(len(x))]), FS, 6, 4, 64, None)
    assert P.shape == (3, 3) and P[0, 1] > P[0, 2]


def test_phase_features_last_difference():
    # matlab_issues item 122: the first difference is padded with its last value (a 0 pad gave a
    # spurious phase shift event at sample N-1 whenever 2*pi*f/fs >= Th, and IF[N-1] = 0)
    IF, _PR, PS, _PL = phase_features(0.5 * np.arange(600), FS, 0.2)  # 0.5 rad per sample, no shift
    assert np.count_nonzero(PS) == 0 and IF[-1] == IF[-2]
    x = np.cos(2 * np.pi * 6 * T)  # 2*pi*6/128 = 0.29 rad per sample >= 0.2 (the Trad threshold)
    _IF, _PR, PS, _PL = phase_features_single_ch("Trad", x, FS, 6, 4, 64, None)
    assert PS[-2] == 0


def test_phase_features_threshold_input():
    # matlab_issues item 181: the event threshold Th (rad per sample) is an optional input after
    # pertnum; None keeps the method default (0.2 rad for 'Trad')
    x = np.cos(2 * np.pi * 6 * T + np.pi * (T >= 4))  # a phase jump of pi rad at 4 s
    y = np.cos(2 * np.pi * 6 * T)
    dflt = phase_features_single_ch("Trad", x, FS, 6, 4, 64, None)
    same = phase_features_single_ch("Trad", x, FS, 6, 4, 64, None, 0.2)
    for a, b in zip(dflt, same):
        np.testing.assert_array_equal(a, b)
    assert np.count_nonzero(dflt[2]) >= 1
    # Th = 10 rad per sample is above any phase variation: no events
    _IF, PR, PS, PL = phase_features_single_ch("Trad", x, FS, 6, 4, 64, None, 10.0)
    assert np.count_nonzero(PS) == 0 and np.all(PR == 1.1) and np.all(PL == 1.1)
    dflt2 = phase_features_multi_ch("Trad", x, y, FS, 6, 4, 64, None)
    same2 = phase_features_multi_ch("Trad", x, y, FS, 6, 4, 64, None, None)
    for a, b in zip(dflt2, same2):
        np.testing.assert_array_equal(a, b)
    assert np.count_nonzero(dflt2[1]) >= 1
    PR, PS, PL, _PDV, _PD = phase_features_multi_ch("Trad", x, y, FS, 6, 4, 64, None, 10.0)
    assert np.count_nonzero(PS) == 0 and np.all(PR == 1.1) and np.all(PL == 1.1)


def test_ar_synthesis_matches_the_spectrum():
    rs = np.random.default_rng(3)
    from scipy.signal import lfilter
    x = lfilter([1.0], [1, -1.5, 0.7], rs.standard_normal(1600))
    rng(4)
    y = eeg_gen_ar(x, 100, 16, 4, 2)
    assert y.shape == (1600,)
    with pytest.raises(ValueError):
        eeg_gen_ar(x, 100, 11, None, 2)  # no divisor of 11 s among 3 to 9 s
    assert eeg_gen_ar(x, 100, 4.5, 1.5, 2).shape == (450,)  # win*fs is an integer number of samples
    # fs need not be an integer: round(win*fs) = 302 samples per window, 2 windows
    assert eeg_gen_ar(x, 100.5, 6, 3, 2).shape == (604,)


def test_ar_synthesis_power_modes():
    """eeg_gen_ar power modes: 'track-power' follows the window power of the input,
    'stationary-power' (default) keeps the overall input level in every window, and both carry
    the filter state across the windows (no zero-state restart at the joins); 'unit-variance' is
    the legacy Synth_EEG."""
    from scipy.signal import lfilter
    fs, wl = 100, 400
    g = np.array([1, 4, 0.5, 2, 1, 4, 0.5, 2])  # 8 windows of 4 s, window gains of the input
    rs = np.random.default_rng(3)
    x = lfilter([1.0], [1, -1.5, 0.7], rs.standard_normal(8 * wl)) * np.repeat(g, wl)
    P = np.mean(x.reshape(8, wl) ** 2, axis=1)  # window powers of the input
    starts = np.arange(wl, 8 * wl, wl)  # first samples of windows 2..8
    r_track, r_stat, j_stat, j_unit = [], [], [], []
    for s in range(1, 11):
        rng(10 + s)
        y = eeg_gen_ar(x, fs, 32, 4, 2, "track-power")
        r_track.append(np.mean(y.reshape(8, wl) ** 2, axis=1))
        rng(10 + s)
        y = eeg_gen_ar(x, fs, 32, 4, 2)  # default 'stationary-power'
        r_stat.append(np.mean(y.reshape(8, wl) ** 2, axis=1))
        j_stat.append(np.abs(y[starts]) / np.sqrt(np.mean(P)))
        rng(10 + s)
        y = eeg_gen_ar(x, fs, 32, 4, 2, "unit-variance")
        j_unit.append(np.abs(y[starts]) / np.sqrt(np.mean(y ** 2)))
    # tracks the input power (the carried state smooths the level steps)
    assert np.allclose(np.sqrt(np.mean(r_track, axis=0) / P), 1, atol=0.35)
    assert np.allclose(np.sqrt(np.mean(r_stat, axis=0) / np.mean(P)), 1, atol=0.25)  # stationary
    # joins: the first sample of a window has the window's level (mean |N(0,1)| = 0.8) when the
    # state is carried; the zero-state restart of 'unit-variance' gives the innovation only
    assert np.mean(j_stat) > 0.6
    assert np.mean(j_unit) < 0.5
    with pytest.raises(ValueError):
        eeg_gen_ar(x, fs, 32, 4, 2, "unknown")
    assert eeg_gen_ar(x[:, None], fs, 32, 4, 2, None).shape == (8 * wl,)  # column input, default mode
