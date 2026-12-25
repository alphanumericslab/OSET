"""Unit tests of peak_det_pan_tompkins (Pan and Tompkins 1985); mirror of matlab/tests/unit/test_peak_det_pan_tompkins.m.

The synthetic ECG is deterministic (no random noise), so both languages test the same signals.
"""

import numpy as np
import pytest
from scipy.signal import lfilter

from oset._compat import mround
from oset.ecg.peak_detection import peak_det_pan_tompkins

pytestmark = pytest.mark.unit
RATES = [200.0, 360.0, 257.3, 1000.0]
R_TIMES = 0.5 + 0.8 * np.arange(15)  # s: 75 bpm


NORMAL_T = (0.3, 0.25, 0.04)  # T wave: amplitude (of R), delay after R (s), SD (s)
TALL_T = (1.5, 0.30, 0.05)  # a tall slow T wave: above the thresholds, under half the QRS slope


def synth(fs, r_times=R_TIMES, r_amp=None, t_wave=NORMAL_T, extra=()):
    """ECG-like signal: P, Q, R, S Gaussians and a T wave after each R, a 0.3 Hz baseline wander and a small 7.3 Hz
    ripple; `extra` adds QRS complexes without T wave (not counted as beats). Returns the signal and the R samples."""
    r_times = np.asarray(r_times, float)
    r_amp = np.ones(r_times.size) if r_amp is None else np.asarray(r_amp, float)
    t = np.arange(mround((r_times[-1] + 1.0) * fs)) / fs
    x = 0.2 * np.sin(2 * np.pi * 0.3 * t) + 0.02 * np.sin(2 * np.pi * 7.3 * t)
    beats = [(c, a, t_wave[0]) for c, a in zip(r_times, r_amp)] + [(c, 1.0, 0.0) for c in extra]
    for c, a, ta in beats:
        for dt, amp, sd in ((-0.16, 0.1, 0.02), (-0.025, -0.1, 0.008), (0.0, 1.0, 0.01), (0.025, -0.25, 0.008)):
            x = x + a * amp * np.exp(-0.5 * ((t - c - dt) / sd) ** 2)
        x = x + ta * np.exp(-0.5 * ((t - c - t_wave[1]) / t_wave[2]) ** 2)
    return x, np.array([mround(c * fs) for c in r_times])


@pytest.mark.parametrize("fs", RATES)
def test_regular_rhythm(fs):
    x, r = synth(fs)
    peaks, idx = peak_det_pan_tompkins(x, fs)
    assert peaks.shape == x.shape and np.array_equal(np.flatnonzero(peaks), idx)
    assert len(idx) == len(r) and np.max(np.abs(idx - r)) <= 1  # every beat, on its R peak
    # Any orientation; a column gives the same detections
    np.testing.assert_array_equal(peak_det_pan_tompkins(x[:, None], fs)[1], idx)
    np.testing.assert_array_equal(peak_det_pan_tompkins(x[None, :], fs)[1], idx)


@pytest.mark.parametrize("fs", RATES)
def test_t_wave_rejection(fs):
    # Tall slow T waves (1.5 x R, SD 50 ms, 300 ms after R): above the thresholds, but under half the QRS slope
    x, r = synth(fs, t_wave=TALL_T)
    _, idx = peak_det_pan_tompkins(x, fs)
    assert len(idx) == len(r) and np.max(np.abs(idx - r)) <= 1
    assert len(peak_det_pan_tompkins(x, fs, t_wave_slope_ratio=1e-6)[1]) > len(r)  # rule off: T waves detected


@pytest.mark.parametrize("fs, amp", [(200.0, 0.38), (360.0, 0.4), (257.3, 0.4), (1000.0, 0.38)])
def test_searchback_recovers_missed_beat(fs, amp):
    # Beat 10 is small: under THRESHOLD I1, above I2; found when no QRS follows within RR MISSED LIMIT
    a = np.ones(R_TIMES.size)
    a[9] = amp
    x, r = synth(fs, r_amp=a)
    _, idx, info = peak_det_pan_tompkins(x, fs, return_info=True)
    assert len(idx) == len(r) and np.max(np.abs(idx - r)) <= 1
    np.testing.assert_array_equal(np.flatnonzero(info["searchback"]), [9])
    assert info["thresholds"].shape == (len(r), 2)
    np.testing.assert_array_equal(peak_det_pan_tompkins(x, fs, rr_missed=100.0)[1], np.delete(idx, 9))  # no searchback: the beat is missed


@pytest.mark.parametrize("fs", [200.0, 257.3])
def test_refractory_period(fs):
    # An extra QRS 190 ms after the 6th R: inside the 200 ms refractory period, so it is not a beat
    x, r = synth(fs, extra=(R_TIMES[5] + 0.19,))
    _, idx = peak_det_pan_tompkins(x, fs)
    assert len(idx) == len(r) and np.max(np.abs(idx - r)) <= 1
    _, idx2 = peak_det_pan_tompkins(x, fs, refractory=0.15)
    assert len(idx2) == len(r) + 1 and np.min(np.abs(idx2 - mround((R_TIMES[5] + 0.19) * fs))) <= 1


@pytest.mark.parametrize("fs", [200.0, 360.0])
def test_learning_phase(fs):
    x, r = synth(fs)
    _, idx, info = peak_det_pan_tompkins(x, fs, return_info=True)
    n = mround(2.0 * fs)
    i, f = info["integrated"][:n], info["polarity"] * info["bandpass"][:n]
    assert info["learning"] == {"spki": np.max(i), "npki": np.mean(i), "spkf": np.max(f), "npkf": np.mean(f)}
    assert abs(idx[0] - r[0]) <= 1  # the beats of the learning period are detected
    # A record shorter than the learning period is an error; a shorter learning period accepts it
    short = x[:mround(1.9 * fs)]
    with pytest.raises(ValueError, match="learning period"):
        peak_det_pan_tompkins(short, fs)
    _, idx_short = peak_det_pan_tompkins(short, fs, learning_period=1.0)
    np.testing.assert_array_equal(idx_short, r[r < short.size - 0.1 * fs])


def test_filters_match_the_paper_at_200hz():
    """At 200 Hz the stages are the difference equations of Pan and Tompkins (1985) (high-pass: the corrected form
    of Hamilton and Tompkins 1986), with the gains 36 and 32 normalized."""
    fs = 200.0
    x, _ = synth(fs)
    _, _, info = peak_det_pan_tompkins(x, fs, return_info=True)
    imp = np.zeros(64)
    imp[0] = 1.0
    # y(n) = 2y(n-1) - y(n-2) + x(n) - 2x(n-6) + x(n-12)
    h_lp = lfilter(np.r_[1, np.zeros(5), -2, np.zeros(5), 1], [1, -2, 1], imp)
    np.testing.assert_array_equal(36 * info["b_lowpass"], h_lp[:11])
    assert np.all(h_lp[11:] == 0)
    # y(n) = y(n-1) - x(n)/32 + x(n-16) - x(n-17) + x(n-32)/32, times its gain 32
    h_hp = lfilter(np.r_[-1, np.zeros(15), 32, -32, np.zeros(14), 1], [1, -1], imp)
    np.testing.assert_allclose(32 * info["b_highpass"], h_hp[:32], rtol=0, atol=1e-13)
    assert np.all(h_hp[32:] == 0)
    # y(nT) = (1/8T)[-x(nT-2T) - 2x(nT-T) + 2x(nT+T) + x(nT+2T)], delayed by 2 samples
    np.testing.assert_array_equal(info["b_derivative"], np.array([1, 2, 0, -2, -1]) * fs / 8)
    assert info["mwi_length"] == 30
    assert info["delays"] == {"lowpass": 5, "highpass": 16, "derivative": 2, "integrator": 15}
    # The stage signals are the cascade of these filters, delay-compensated
    x0 = x - x[0]
    f = lfilter(info["b_highpass"], 1, lfilter(info["b_lowpass"], 1, x0))
    np.testing.assert_allclose(info["bandpass"][:-21], f[21:], rtol=0, atol=1e-12)
    d = lfilter(info["b_derivative"], 1, f)
    np.testing.assert_allclose(info["derivative"][:-23], d[23:], rtol=0, atol=1e-10)
    np.testing.assert_allclose(info["squared"], info["derivative"] ** 2, rtol=1e-12)
    i = lfilter(np.ones(30) / 30, 1, d ** 2)
    np.testing.assert_allclose(info["integrated"][:-38], i[38:], rtol=1e-12, atol=1e-9)


@pytest.mark.parametrize("fs", [360.0, 257.3])
def test_scaled_filters(fs):
    _, _, info = peak_det_pan_tompkins(synth(fs)[0], fs, return_info=True)
    m, d, s = mround(6 * fs / 200), mround(16 * fs / 200), mround(fs / 200)
    assert info["b_lowpass"].size == 2 * m - 1 and info["b_highpass"].size == 2 * d
    assert info["b_derivative"].size == 4 * s + 1 and info["mwi_length"] == mround(0.15 * fs)
    # Normalized gains: unit pass-band of the low-pass and zero DC gain of the high-pass; derivative of a ramp
    assert abs(info["b_lowpass"].sum() - 1) < 1e-14 and abs(info["b_highpass"].sum()) < 1e-14
    assert abs(-np.dot(info["b_derivative"], np.arange(4 * s + 1)) / fs - 1) < 1e-12


def test_polarity():
    fs = 360.0
    x, _ = synth(fs)
    _, idx = peak_det_pan_tompkins(x, fs)
    _, idx_neg, info = peak_det_pan_tompkins(-x, fs, return_info=True)  # default: the sign of the skewness
    assert info["polarity"] == -1
    np.testing.assert_array_equal(idx_neg, idx)
    np.testing.assert_array_equal(peak_det_pan_tompkins(-x, fs, 0)[1], idx)
    np.testing.assert_array_equal(peak_det_pan_tompkins(-x, fs, False)[1], idx)
    np.testing.assert_array_equal(peak_det_pan_tompkins(x, fs, 1)[1], idx)


def test_legacy_positional_arguments():
    fs = 257.3
    x, _ = synth(fs, t_wave=TALL_T)
    np.testing.assert_array_equal(peak_det_pan_tompkins(x, fs, None, 0.12, 0.30)[1],
                                  peak_det_pan_tompkins(x, fs, mwi_width=0.12, t_wave_window=0.30)[1])


def test_errors():
    x, _ = synth(200.0)
    for bad_fs in (0, -200, np.nan, np.inf, "200", [200, 250]):
        with pytest.raises(ValueError, match="fs must be"):
            peak_det_pan_tompkins(x, bad_fs)
    with pytest.raises(ValueError, match="vector"):
        peak_det_pan_tompkins(np.vstack([x, x]), 200.0)
    y = x.copy()
    y[100] = np.nan
    with pytest.raises(ValueError, match="finite"):
        peak_det_pan_tompkins(y, 200.0)
    with pytest.raises(ValueError, match="ecg_polarity"):
        peak_det_pan_tompkins(x, 200.0, 2)
    with pytest.raises(ValueError, match="rr_count"):
        peak_det_pan_tompkins(x, 200.0, rr_count=2.5)
    for kw in ({"refractory": 0}, {"rr_low": -1}, {"threshold_fraction": np.nan}, {"learning_period": 0}):
        with pytest.raises(ValueError, match="positive"):
            peak_det_pan_tompkins(x, 200.0, **kw)
    with pytest.raises(ValueError, match="learning period"):
        peak_det_pan_tompkins(x[:399], 200.0)


def test_flat_signal_has_no_beats():
    _, idx = peak_det_pan_tompkins(np.zeros(1000), 200.0)
    assert idx.size == 0
