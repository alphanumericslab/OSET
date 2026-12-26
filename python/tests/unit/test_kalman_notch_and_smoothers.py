"""Kalman notch filters, transfer-function and smoothness-prior Kalman smoothers."""

import warnings
from pathlib import Path

import numpy as np
import pytest
import scipy.io as sio

from oset._compat import mround
from oset.ecg.denoising import ecg_den_ekf_smoother, ecg_den_smoothness_priors_kf
from oset.generic.filters import (
    arma_filter_kalman,
    lp_filter_kalman,
    notch_filter_kalman,
    notch_filter_kalman_adaptive,
    notch_filter_kalman_ar,
    smoothness_prior_filter_kalman,
    tf_filter_kalman,
)
from oset.generic.modeling import tvar_identify_kalman_adaptive

pytestmark = pytest.mark.unit

FS = 500
SAMPLES = Path(__file__).resolve().parents[3] / "datasets" / "sample-data"
LINE_HZ = 60.0  # Hz: the line of the synthetic notch-filter test records noise_0004 and noise_0005
MAX_LINE_POWER = 0.01  # power of the line after the notch, relative to before (-20 dB, as test_notch_removes_the_mains)


def _line_power(x, fs, f0):
    """Power (units of x squared) of the sinusoid at f0 (Hz) of the least-squares fit of a sinusoid and an offset."""
    n = np.arange(len(x))
    basis = np.column_stack([np.cos(2 * np.pi * f0 * n / fs), np.sin(2 * np.pi * f0 * n / fs), np.ones(len(x))])
    c = np.linalg.lstsq(basis, np.asarray(x, dtype=float), rcond=None)[0]
    return (c[0] ** 2 + c[1] ** 2) / 2


def _power_at(x, f):
    t = np.arange(len(x)) / FS
    return abs(np.mean(x * np.exp(-2j * np.pi * f * t))) ** 2


# R adaptation windows (3 s) and the innovation window of the Q adaptation (0.5 s)
@pytest.mark.parametrize("func, wlen_s", [(notch_filter_kalman, 3), (notch_filter_kalman_ar, 3),
                                          (notch_filter_kalman_adaptive, 0.5)])
def test_notch_removes_the_mains(func, wlen_s):
    t = np.arange(4 * FS) / FS
    s = np.sin(2 * np.pi * 1.3 * t)
    x = s + 0.5 * np.sin(2 * np.pi * 50 * t)
    _y1, y2, Pbar, _Phat, _PS, K = func(x, 50, FS, wlen_s)
    assert _power_at(y2[FS:], 50) < 0.01 * _power_at(x[FS:], 50)
    assert np.std(y2[FS:] - s[FS:]) < 0.1
    assert Pbar.shape == (2, 2, len(x)) and K.shape == (2, len(x))


@pytest.mark.parametrize("name", ["noise_0004", "noise_0005"])
def test_notch_removes_the_60hz_line_of_the_synthetic_samples(name):
    # channel 1 of the synthetic notch-filter test records (2500 Hz, arbitrary units) is dominated by a 60 Hz line;
    # default Q and R; gamma 1 (default): R is not adapted, so the window (1 s) has no effect
    d = sio.loadmat(SAMPLES / f"{name}.mat")
    x, fs = d["data"][0].astype(float), float(d["fs"][0, 0])
    y1, y2, *_ = notch_filter_kalman(x, LINE_HZ, fs, 1.0)
    for y in (y1, y2):
        assert _line_power(y, fs, LINE_HZ) < MAX_LINE_POWER * _line_power(x, fs, LINE_HZ)


@pytest.mark.parametrize("name", ["noise_0004", "noise_0005"])
@pytest.mark.parametrize("func", [notch_filter_kalman, notch_filter_kalman_ar])
def test_notch_dc_offset_with_the_default_and_the_mean_removed(name, func):
    # channel 2 of the synthetic notch-filter test records is a level of about 1 (arbitrary units) with
    # fluctuations of std about 0.01: the state models have no DC mode and the default Q (from max(abs(x))^2,
    # offset included) over R = var(x) (offset excluded) gives a wide notch that removes most of the level
    # (a documented property, as the original KFNotch); with the mean removed first and added back the level
    # is kept. Thresholds: 0.1 for the default level (most of the level removed; measured 0.006-0.050, the DC gain
    # of the steady-state notch), 1e-3 for the kept level
    d = sio.loadmat(SAMPLES / f"{name}.mat")
    x, fs = d["data"][1].astype(float), float(d["fs"][0, 0])
    mu = np.mean(x)
    assert abs(mu - 1) < 0.01
    y1, y2, *_ = func(x, LINE_HZ, fs, 1.0)
    for y in (y1, y2):
        assert abs(np.mean(y)) < 0.1
    y1, y2, *_ = func(x - mu, LINE_HZ, fs, 1.0)
    for y in (y1 + mu, y2 + mu):
        assert abs(np.mean(y) - mu) < 1e-3


def test_transfer_function_smoother_reduces_noise():
    rs = np.random.default_rng(0)
    from scipy.signal import lfilter
    s = lfilter([1.0], [1, -1.6, 0.8], rs.standard_normal(4000))
    x = s + rs.standard_normal(4000)
    y1, y2, *_ = tf_filter_kalman(x, [1], [1, -1.6, 0.8], 1.0, 1.0, None, 400)  # no sampling rate: 1/10 of the signal
    assert np.mean((y2 - s) ** 2) < np.mean((y1 - s) ** 2) < np.mean((x - s) ** 2)
    # controller form: H = b (padded), the model output is delayed by one sample
    _y1c, y2c, *_ = tf_filter_kalman(x, [1], [1, -1.6, 0.8], 1.0, np.ones(4000), None, 400, "contr")
    assert y2c.shape == (4000,) and np.all(np.isfinite(y2c))
    # numerators longer than a scalar (they gave a shape error): both forms run, and a
    # zero-padded scalar numerator is the scalar case
    for mode in ("obsvr", "contr"):
        out = tf_filter_kalman(x, [1, 0.5], [1, -1.6, 0.8], 1.0, 1.0, None, 400, mode)
        assert out[1].shape == (4000,) and out[5].shape == (2, 4000) and np.all(np.isfinite(out[1]))
        y2p = tf_filter_kalman(x, [0, 1], [1, -1.6, 0.8], 1.0, 1.0, None, 400, mode)[1]
        y2s = tf_filter_kalman(x, [1], [1, -1.6, 0.8], 1.0, 1.0, None, 400, mode)[1]
        np.testing.assert_array_equal(y2p, y2s)
    y2b = tf_filter_kalman(x, [1, 0.5], [1, -1.6, 0.8], 1.0, 1.0, None, 400)[1]
    assert np.mean((y2b - s) ** 2) < np.mean((x - s) ** 2)


def _lag_mse(y, s):
    """MSE of y(n) against s(n - l), l = -1, 0, +1 (edges excluded)."""
    n = np.arange(1, len(s) - 1)
    return [np.mean((y[n] - s[n - lag]) ** 2) for lag in (-1, 0, 1)]


def test_kalman_outputs_are_the_modeled_signal_in_every_mode():
    # the outputs were the first state, which is the modeled signal s(n)
    # only in the observer form (one sample ahead in the controller form, one sample late in
    # 'corrected'). Every signal output must now be closest to s(n) at lag 0.
    from scipy.signal import lfilter
    rs = np.random.default_rng(92)
    w, v = rs.standard_normal(4000), 2.0 * rs.standard_normal(4000)
    a1, a2, b2 = [1, -1.8, 0.9], [1, -1.6, 0.8], [1, 0.5]
    s1 = lfilter([1.0], a1, w)  # AR(2), the issue's case
    s2 = lfilter([0, *b2], a2, w)  # 2-tap numerator (realized as z^-1 b(z)/a(z))
    for s, b, a in ((s1, [1], a1), (s2, b2, a2)):
        x = s + v
        smoothed, predicted = [], []
        for mode in ("obsvr", "contr"):
            y1, y2 = tf_filter_kalman(x, b, a, 1.0, 4.0, 1, 100, mode)[:2]
            for y in (y1, y2):
                e = _lag_mse(y, s)
                assert e[1] < min(e[0], e[2]), (mode, e)
            smoothed.append(_lag_mse(y2, s)[1])
        modes = ("observer", "controller", "corrected") if b == [1] else ("observer", "controller")
        for mode in modes:
            out = arma_filter_kalman(x, b, a, 1.0, 4.0, 1, 100, mode)
            for y in (out[1], out[2]):  # filter and smoother
                e = _lag_mse(y, s)
                assert e[1] < min(e[0], e[2]), (mode, e)
            if mode != "corrected":
                smoothed.append(_lag_mse(out[2], s)[1])
                predicted.append(_lag_mse(out[0], s)[1])
                np.testing.assert_array_equal(out[0], out[8])  # predict_forward = 1
        # the two realizations of the same model give the same errors
        assert max(smoothed) < 1.01 * min(smoothed) < 0.4 * np.mean(v ** 2)
        assert max(predicted) < 1.01 * min(predicted)


def test_transfer_function_smoother_adapts_r():
    from scipy.signal import lfilter
    rs = np.random.default_rng(0)
    s = lfilter([1.0], [1, -1.6, 0.8], rs.standard_normal(4000))
    x = s + np.r_[np.ones(2000), 3 * np.ones(2000)] * rs.standard_normal(4000)  # noise variance x9
    fixed = tf_filter_kalman(x, [1], [1, -1.6, 0.8], 1.0, 1.0, 1, 200)
    adapt = tf_filter_kalman(x, [1], [1, -1.6, 0.8], 1.0, 1.0, 0.99, 200)
    # the whiteness monitor flags the mismatch with a fixed R and returns near 1 with adaptation
    assert fixed[7][-1] > 3 and 0.5 < adapt[7][-1] < 1.5
    mse = [np.mean((y[1][2000:] - s[2000:]) ** 2) for y in (fixed, adapt)]
    assert mse[1] < mse[0]
    with pytest.raises(ValueError, match="R must be a scalar"):
        tf_filter_kalman(x, [1], [1, -1.6, 0.8], 1.0, np.ones(4000), 0.99, 200)


def test_smoothness_priors_filter_and_ecg_wrapper():
    fs = 1000
    t = np.arange(3000) / fs
    s = np.sin(2 * np.pi * 2 * t)
    x = s + 0.1 * np.random.default_rng(1).standard_normal(3000)
    wlen = mround(0.5 * fs)  # adaptation window (samples)
    out = smoothness_prior_filter_kalman(x, 0.01, None, None, None, None, wlen)
    assert len(out) == 11 and np.std(out[1] - s) < np.std(x - s)
    ecg = ecg_den_smoothness_priors_kf(x, 2, 0.01, 1e-6, 0.9, True, wlen)
    np.testing.assert_allclose(ecg[1], out[1], atol=1e-12)
    np.testing.assert_allclose(ecg[6], out[6], atol=1e-12)
    # orders 1, 3 and 4 are smoothed with the default (full-rank) P0
    for order in (1, 3, 4):
        assert np.all(np.isfinite(smoothness_prior_filter_kalman(x, 0.01, order, None, None, None,
                                                                 wlen)[1]))


def _sine_test(offset, n=2000, order=2):
    """Sine of period 250 samples plus white noise (std 0.3), as in items 90 and 91."""
    k = np.arange(1, n + 1)
    s = np.sin(2 * np.pi * k / 250) + offset
    return s, s + 0.3 * np.random.default_rng(0).standard_normal(n)


def _legacy_start(x, order, Q):
    """The initial values before items 90/91: X0 = [x[0], 0, ...], P0 = 100*Q*B*B'."""
    B = np.zeros(order)
    B[-1] = 1.0
    X0 = np.zeros(order)
    X0[0] = x[0]
    return X0, 100 * Q * np.outer(B, B)


@pytest.mark.parametrize("offset", [0, 5])
@pytest.mark.parametrize("Q", [1e-6, 2e-5])
def test_smoothness_prior_kalman_default_start_is_accurate(offset, Q):
    # items 90/91: the default X0 (a constant signal) and the large full-rank P0; the legacy
    # ramp start gave RMS errors of 0.2-7000 and diverged with an offset
    s, x = _sine_test(offset)
    out = smoothness_prior_filter_kalman(x, 0.09, 2, Q, None, None, 100)
    for y in (out[0], out[1], out[7]):
        assert np.sqrt(np.mean((y[:100] - s[:100]) ** 2)) < 0.3
        assert np.sqrt(np.mean((y[1000:] - s[1000:]) ** 2)) < 0.25


def test_smoothness_prior_kalman_leading_zeros():
    # Q adapts to 0 while the window is all zeros; the full-rank P0 keeps the a priori
    # covariance invertible (was LinAlgError)
    _, x = _sine_test(0)
    x = np.concatenate([np.zeros(3), x])
    out = smoothness_prior_filter_kalman(x, 0.09, 2, None, None, None, 100)
    assert all(np.all(np.isfinite(out[i])) for i in (0, 1, 7))
    ecg = ecg_den_smoothness_priors_kf(x, 2, 0.09, 1e-6, 0.9, True, 100)
    assert np.all(np.isfinite(ecg[1]))


def test_smoothness_prior_kalman_explicit_legacy_start():
    # the legacy initial values, passed explicitly, give the legacy behavior: the smoother
    # pinned to the first sample, the divergence with an offset, the order-3 smoother skipped
    s, x = _sine_test(5)
    X0, P0 = _legacy_start(x, 2, 1e-6)
    out = smoothness_prior_filter_kalman(x, 0.09, 2, 1e-6, None, None, 100, X0=X0, P0=P0)
    assert out[1][0] == x[0]
    assert np.sqrt(np.mean((out[0][1000:] - s[1000:]) ** 2)) > 100
    X0, P0 = _legacy_start(x, 3, 1e-6)
    with pytest.warns(UserWarning, match="P0 has rank 1"):
        o3 = smoothness_prior_filter_kalman(x, 0.09, 3, 1e-6, None, None, 100, X0=X0, P0=P0)
    assert np.all(np.isfinite(o3[0])) and np.all(np.isnan(o3[1])) and np.all(np.isnan(o3[4]))
    # a second page sets the H-infinity start only
    X0, P0 = _legacy_start(x, 2, 1e-6)
    a = smoothness_prior_filter_kalman(x, 0.09, 2, 1e-6, 1, False, 100, X0=X0, P0=P0)
    b = smoothness_prior_filter_kalman(x, 0.09, 2, 1e-6, 1, False, 100, X0=X0,
                                       P0=np.stack([P0, 2 * P0], axis=2))
    np.testing.assert_array_equal(a[0], b[0])
    assert not np.array_equal(a[7], b[7])


def test_smoothness_prior_kalman_initial_value_sizes():
    _, x = _sine_test(0, n=300)
    a = smoothness_prior_filter_kalman(x, 0.09, 2, None, None, None, 100, P0=10.0)
    b = smoothness_prior_filter_kalman(x, 0.09, 2, None, None, None, 100, P0=10.0 * np.eye(2))
    np.testing.assert_array_equal(a[1], b[1])
    c = smoothness_prior_filter_kalman(x, 0.09, 2, None, None, None, 100, X0=[[x[0]], [-x[0]]])
    d = smoothness_prior_filter_kalman(x, 0.09, 2, None, None, None, 100)
    np.testing.assert_array_equal(c[1], d[1])
    with pytest.raises(ValueError, match="X0 must have order"):
        smoothness_prior_filter_kalman(x, 0.09, 2, None, None, None, 100, X0=[1.0, 2.0, 3.0])
    for bad in (np.eye(3), np.ones((2, 2, 3)), np.ones(2)):
        with pytest.raises(ValueError, match="P0 must be"):
            smoothness_prior_filter_kalman(x, 0.09, 2, None, None, None, 100, P0=bad)
    with pytest.raises(ValueError, match="X0 must have order"):
        ecg_den_smoothness_priors_kf(x, 2, 0.09, 1e-6, 0.9, True, 100, X0=[1.0])


def test_smoothness_prior_hinf_y3_is_the_a_posteriori_estimate():
    # y3 is the a posteriori H-infinity estimate H x(k|k), aligned with x (was the
    # one-step prediction H x(k+1|k) = H A x(k|k), one sample ahead); 'one-step-prediction' keeps it
    fs = 200.0
    t = np.arange(4000) / fs
    s = np.sin(2 * np.pi * 3 * t) + 0.5 * np.sin(2 * np.pi * 7 * t)
    x = s + 0.3 * np.random.default_rng(0).standard_normal(len(t))
    out = smoothness_prior_filter_kalman(x, 0.09, 2, 0.1, 1, False, 100)
    pred = smoothness_prior_filter_kalman(x, 0.09, 2, 0.1, 1, False, 100,
                                          y3_mode="one-step-prediction")
    np.testing.assert_array_equal(pred[0], out[0])
    # order 1 (A = 1): the prediction equals the a posteriori estimate
    o1 = smoothness_prior_filter_kalman(x, 0.09, 1, 0.1, 1, False, 100)
    p1 = smoothness_prior_filter_kalman(x, 0.09, 1, 0.1, 1, False, 100,
                                        y3_mode="one-step-prediction")
    np.testing.assert_allclose(p1[7], o1[7], rtol=1e-12, atol=1e-12)

    def delay(y, f0):
        """Phase delay (samples) of y relative to s at f0 Hz; positive: y lags s."""
        sl = slice(200, len(t) - 10)
        ph = np.arctan2(np.dot(y[sl], np.cos(2 * np.pi * f0 * t[sl])),
                        np.dot(y[sl], np.sin(2 * np.pi * f0 * t[sl])))
        return -ph / (2 * np.pi * f0) * fs

    for f0 in (3, 7):
        assert abs(delay(out[7], f0) - delay(out[0], f0)) < 0.1  # aligned with y1
        assert abs(delay(pred[7], f0) - delay(out[7], f0) + 1) < 0.15  # about one sample ahead
    rms = lambda y, d: np.sqrt(np.mean((y[200:-10] - s[200 + d:len(s) - 10 + d]) ** 2))
    assert rms(out[7], 0) < rms(out[7], 1) and rms(pred[7], 1) < rms(pred[7], 0)
    with pytest.raises(ValueError, match="y3_mode"):
        smoothness_prior_filter_kalman(x, 0.09, 2, 0.1, 1, False, 100, y3_mode="smoothed")


def test_lp_filter_kalman_effective_response_and_q_mode():
    # in steady state the smoother response is G = rho Hzp/(1 + rho Hzp), rho = Q/R,
    # Hzp the zero-phase prototype (-3 dB at fc); 'stationary-variance' multiplies Q, hence rho,
    # by (1 + alpha)/(1 - alpha); the default P0 = 1000*Q uses the chosen Q
    from oset._compat import filtfilt, var
    n, fc = 2 ** 16, 0.05
    x = np.random.default_rng(3).standard_normal(n)
    k = np.sqrt(2) / 2
    c, s = np.cos(2 * np.pi * fc), np.sin(2 * np.pi * fc)
    alpha = (1 - k * c - np.sqrt(2 * k * (1 - c) - k ** 2 * s ** 2)) / (1 - k)
    xm = x - np.mean(x)
    bw = filtfilt([1 - alpha], [1, -alpha], xm)
    rho0 = var(bw) / var(xm - bw)
    X = np.fft.rfft(xm)
    f = np.arange(len(X)) / n
    fg = np.arange(0, 0.3, 0.005)
    hzp = (1 - alpha) ** 2 / (1 - 2 * alpha * np.cos(2 * np.pi * fg) + alpha ** 2)
    cut = {}
    for mode, rho in (("lowpass-variance", rho0),
                      ("stationary-variance", rho0 * (1 + alpha) / (1 - alpha))):
        y = lp_filter_kalman(x, fc, 100, 100, None, None, None, mode)[0]
        Y = np.fft.rfft(y - np.mean(x))
        G = np.array([np.real(np.sum(Y[m] * np.conj(X[m]))) / np.sum(np.abs(X[m]) ** 2)
                      for m in (np.abs(f - ff) <= 0.0025 for ff in fg)])
        np.testing.assert_allclose(G, rho * hzp / (1 + rho * hzp), atol=2e-3)
        g = G / G[0]
        i = np.argmax(g < k)
        cut[mode] = fg[i - 1] + (fg[i] - fg[i - 1]) * (g[i - 1] - k) / (g[i - 1] - g[i])
        theory = np.arccos((1 + alpha ** 2 - (1 - alpha) ** 2 * (1 + rho * (1 - k)) / k)
                           / (2 * alpha)) / (2 * np.pi)
        assert abs(cut[mode] - theory) < 0.002
    assert fc < cut["lowpass-variance"] < cut["stationary-variance"]
    # the default is the 2006 heuristic, and P0 = 1000*Q with the chosen Q
    np.testing.assert_array_equal(lp_filter_kalman(x[:2000], fc, 100, 100)[0],
                                  lp_filter_kalman(x[:2000], fc, 100, 100, None, None, None,
                                                   "lowpass-variance")[0])
    xs = x[:2000]
    xsm = xs - np.mean(xs)
    Qc = var(filtfilt([1 - alpha], [1, -alpha], xsm)) * (1 + alpha) / (1 - alpha)
    np.testing.assert_allclose(lp_filter_kalman(xs, fc, 100, 100, None, None, None,
                                                "stationary-variance")[0],
                               lp_filter_kalman(xs, fc, 100, 100, None, None, 1000 * Qc,
                                                "stationary-variance")[0], rtol=1e-12, atol=1e-14)
    with pytest.raises(ValueError, match="q_mode"):
        lp_filter_kalman(xs, fc, 100, 100, None, None, None, "consistent")


def test_ekf_smoother_tracks_a_synthetic_ecg():
    from oset.ecg.modeling import ecg_gen_from_phase
    fs, w = 500, 2 * np.pi * 1.2
    n = 5 * fs
    phase = np.mod(w * np.arange(n) / fs + np.pi, 2 * np.pi) - np.pi
    prm = np.array([0.1, -0.15, 1.0, -0.2, 0.3, 0.2, 0.05, 0.04, 0.05, 0.4, -1.2, -0.15, 0.0, 0.15, 1.5])
    s = ecg_gen_from_phase(prm, phase)
    x = s + 0.05 * np.random.default_rng(2).standard_normal(n)
    Q = np.diag(np.r_[(0.1 * prm[:5]) ** 2, 0.05 ** 2 * np.ones(10), 0.1 ** 2, 1e-4])
    R = np.diag([(w / fs) ** 2 / 12, 0.05 ** 2])
    _Xekf, _Pekf, Xeks, Peks, _a = ecg_den_ekf_smoother(np.vstack([phase, x]), [-np.pi, 0], np.diag([4 * np.pi ** 2, 1]),
                                                     Q, R, np.r_[prm, w, 0], [0, 0], np.r_[prm, w, fs], 0.5, None, 1, 3)  # windows (s)
    assert np.std(Xeks[1, fs:] - s[fs:]) < 0.5 * np.std(x[fs:] - s[fs:])
    assert Peks.shape == (2, 2, n)


def test_ekf_smoother_r_adaptation_uses_the_ecg_window():
    # the ECG noise variance is adapted from the ECG innovations of the last
    # r_adapt_wlen_s seconds (formerly one sample of both rows: the window had no effect and 1 sample
    # errored)
    from oset.ecg.modeling import ecg_gen_from_phase
    fs, w = 250, 2 * np.pi * 1.2
    n = 4 * fs
    phase = np.mod(w * np.arange(n) / fs + np.pi, 2 * np.pi) - np.pi
    prm = np.array([0.1, -0.15, 1.0, -0.2, 0.3, 0.2, 0.05, 0.04, 0.05, 0.4, -1.2, -0.15, 0.0, 0.15, 1.5])
    x = ecg_gen_from_phase(prm, phase) + 0.1 * np.random.default_rng(2).standard_normal(n)
    Q = np.diag(np.r_[(0.1 * prm[:5]) ** 2, 0.05 ** 2 * np.ones(10), 0.1 ** 2, 1e-4])
    R = np.diag([(w / fs) ** 2 / 12, 0.1 ** 2])

    def run(L):
        return ecg_den_ekf_smoother(np.vstack([phase, x]), [-np.pi, 0], np.diag([4 * np.pi ** 2, 1]), Q, R,
                                    np.r_[prm, w, 0], [0, 0], np.r_[prm, w, fs], 0.5, None, 0.9, L)[0]
    assert np.max(np.abs(run(0.2)[1] - run(0.028)[1])) > 0  # 50 and 7 samples
    assert np.all(np.isfinite(run(0.004)))  # 1 sample


def test_kalman_windows_are_required():
    # the innovation and adaptation windows have no default; a missing window is
    # a TypeError naming it, None a ValueError naming it
    fs = 500
    t = np.arange(fs) / fs
    x = np.sin(2 * np.pi * 1.3 * t) + 0.5 * np.sin(2 * np.pi * 50 * t)
    with pytest.raises(TypeError, match="r_adapt_wlen_s"):
        notch_filter_kalman(x, 50, fs)
    with pytest.raises(ValueError, match="r_adapt_wlen_s"):
        notch_filter_kalman_ar(x, 50, fs, None)
    with pytest.raises(TypeError, match="q_adapt_wlen_s"):
        notch_filter_kalman_adaptive(x, 50, fs)
    with pytest.raises(TypeError, match="r_adapt_wlen"):
        lp_filter_kalman(x, 0.01)
    with pytest.raises(ValueError, match="innov_wlen"):
        lp_filter_kalman(x, 0.01, 50, None)
    with pytest.raises(ValueError, match="innov_wlen"):
        tf_filter_kalman(x, [1], [1, -0.9], 1.0, 1.0, None, None)
    with pytest.raises(ValueError, match="q_adapt_wlen"):
        smoothness_prior_filter_kalman(x, 0.01, None, None, None, None, None)
    with pytest.raises(ValueError, match="q_adapt_wlen"):
        ecg_den_smoothness_priors_kf(x, 2, 0.01, 1e-6, 0.9, True, None)
    with pytest.raises(ValueError, match="innov_wlen"):
        arma_filter_kalman(x, [1], [1, -0.9], None, None, None, None)
    with pytest.raises(TypeError, match="innov_wlen"):
        tvar_identify_kalman_adaptive(x, 2, None, None, None)
    prm = np.array([1.0, 0.1, 0.0])
    Q = np.diag([1e-4, 1e-4, 1e-4, 0.01, 1e-4])
    R = np.diag([1e-4, 0.01])
    Y = np.vstack([np.mod(2 * np.pi * 1.2 * t + np.pi, 2 * np.pi) - np.pi, x])
    w = 2 * np.pi * 1.2
    with pytest.raises(ValueError, match="innov_wlen_s"):
        ecg_den_ekf_smoother(Y, [-np.pi, 0], np.eye(2), Q, R, np.r_[prm, w, 0], [0, 0], np.r_[prm, w, fs], None,
                             None, 1, 3)
    with pytest.raises(TypeError, match="r_adapt_wlen_s"):
        ecg_den_ekf_smoother(Y, [-np.pi, 0], np.eye(2), Q, R, np.r_[prm, w, 0], [0, 0], np.r_[prm, w, fs], 0.5)
    # (deflation_pica_den_kf: optional windows, default 0.5 s, by decision of 2026-12-22; see
    # test_deflation_gp_segwise_options)


def test_kalman_windows_in_seconds_match_samples():
    # the windows in seconds are ceil(seconds*fs) samples; a non-integer fs is allowed
    fs = 257.3
    t = np.arange(int(3 * fs)) / fs
    x = np.sin(2 * np.pi * 1.3 * t) + 0.5 * np.sin(2 * np.pi * 50 * t)
    a = notch_filter_kalman(x, 50, fs, 0.1, None, None, 0.9)[1]
    b = notch_filter_kalman(x, 50, fs, np.ceil(0.1 * fs) / fs - 1e-9, None, None, 0.9)[1]  # same number of samples
    np.testing.assert_array_equal(a, b)
    c = notch_filter_kalman(x, 50, fs, 0.5, None, None, 0.9)[1]
    assert np.max(np.abs(a - c)) > 0


def _pulses_and_line(scale):
    """Deterministic ECG-like pulse train (1.25 Hz, mV) with a 0.05 mV 50 Hz line and two small
    high-frequency tones (stand-in for noise), times scale; FS = 500 Hz, 6 s. Also the clean pulses."""
    t = np.arange(6 * FS) / FS
    s = np.exp(-((t % 0.8) - 0.4) ** 2 / (2 * 0.012 ** 2)) + 0.2 * np.exp(-((t % 0.8) - 0.62) ** 2 / (2 * 0.04 ** 2))
    tones = 0.03 * np.sin(2 * np.pi * 97 * t) + 0.02 * np.sin(2 * np.pi * 173 * t + 0.3)
    return scale * (s + 0.05 * np.sin(2 * np.pi * 50 * t + 0.4) + tones), scale * (s + tones)


def test_notch_adaptive_defaults_are_scale_invariant():
    # item 175 (4): default R = var(x), Qbar = 1e-6*var(x); x in uV (1000 x) gives outputs 1000 times
    # larger; defaults='legacy' (R = 1, Qbar = 1e-4*max(abs(x))**2) depends on the units
    x, clean = _pulses_and_line(1.0)
    c = 1000.0
    y = notch_filter_kalman_adaptive(x, 50, FS, 0.1)
    z = notch_filter_kalman_adaptive(c * x, 50, FS, 0.1)
    for i in (0, 1):
        np.testing.assert_allclose(z[i], c * y[i], rtol=1e-9, atol=1e-9 * c * np.max(np.abs(y[i])))
    np.testing.assert_allclose(z[2], c ** 2 * y[2], rtol=1e-8, atol=1e-12 * c ** 2 * np.max(np.abs(y[2])))
    v = np.var(x, ddof=1)
    ref = notch_filter_kalman_adaptive(x, 50, FS, 0.1, 1e-6 * v, None, None, v)
    for u, w in zip(y, ref):
        np.testing.assert_array_equal(u, w)
    # the 50 Hz line is removed after the start-up (error against the clean signal below 1 %)
    n0 = FS
    assert np.linalg.norm(y[1][n0:] - clean[n0:]) < 0.01 * np.linalg.norm(clean[n0:])
    # legacy: exactly the former defaults, and unit dependent
    leg = notch_filter_kalman_adaptive(x, 50, FS, 0.1, None, None, None, None, "legacy")
    ref = notch_filter_kalman_adaptive(x, 50, FS, 0.1, 1e-4 * np.max(np.abs(x)) ** 2, None, None, 1.0)
    for u, w in zip(leg, ref):
        np.testing.assert_array_equal(u, w)
    leg_uv = notch_filter_kalman_adaptive(c * x, 50, FS, 0.1, defaults="legacy")[1]
    assert np.max(np.abs(leg_uv - c * leg[1])) > 1e-3 * c * np.max(np.abs(leg[1]))
    np.testing.assert_array_equal(notch_filter_kalman_adaptive(x, 50, FS, 0.1, defaults="")[1], y[1])
    for bad in ("unit", 1):
        with pytest.raises(ValueError, match="defaults"):
            notch_filter_kalman_adaptive(x, 50, FS, 0.1, defaults=bad)


def test_smoothness_prior_default_q_is_relative_to_r():
    # item 175 (5): default Q = 1e-4*R (computed R/1e4); equal to the former 1e-6 for R = 0.01;
    # scale-invariant when R scales with x**2 (y1, y2, alpha; and y3 since v5.1.0, see
    # test_smoothness_prior_hinf_bound_is_relative_to_r); defaults='legacy' gives Q = 1e-6 (and the
    # absolute H-infinity bound theta = 1, so only the Kalman outputs 0 to 6 are compared with it)
    x, _ = _pulses_and_line(1.0)
    run = lambda x, R, Q=None, **kw: smoothness_prior_filter_kalman(x, R, 2, Q, None, None, 100, **kw)
    a, b, leg = run(x, 0.01), run(x, 0.01, 1e-6), run(x, 0.01, defaults="legacy")
    for u, v in zip(a, b):
        np.testing.assert_array_equal(u, v)
    for u, w in zip(a[:7], leg[:7]):
        np.testing.assert_array_equal(u, w)
    a, b, leg, ref = run(x, 0.04), run(x, 0.04, 0.04 / 1e4), run(x, 0.04, defaults="legacy"), run(x, 0.04, 1e-6)
    for u, v in zip(a, b):
        np.testing.assert_array_equal(u, v)
    for u, v in zip(leg[:7], ref[:7]):
        np.testing.assert_array_equal(u, v)
    assert np.max(np.abs(a[1] - leg[1])) > 1e-3
    c = 1000.0
    z = run(c * x, 0.04 * c ** 2)
    for i in (0, 1):
        np.testing.assert_allclose(z[i], c * a[i], rtol=1e-7, atol=1e-9 * c)
    np.testing.assert_allclose(z[6], a[6], rtol=1e-7, atol=1e-9)
    zl = run(c * x, 0.04 * c ** 2, defaults="legacy")
    assert np.max(np.abs(zl[1] - c * leg[1])) > 1e-3 * c
    # ecg_den_smoothness_priors_kf passes an omitted Q through (same default)
    np.testing.assert_array_equal(ecg_den_smoothness_priors_kf(x, 2, 0.04, None, 0.9, True, 100)[1], a[1])
    for bad in ("unit", 2):
        with pytest.raises(ValueError, match="defaults"):
            run(x, 0.04, defaults=bad)


def _sine_in_noise():
    """3 Hz unit sine in white noise of standard deviation 0.1, 500 Hz, 5 s (audit 07-01)."""
    t = np.arange(2500) / 500.0
    s = np.sin(2 * np.pi * 3 * t)
    return s + 0.1 * np.random.default_rng(0).standard_normal(t.size), s


def test_smoothness_prior_hinf_bound_is_relative_to_r():
    # audit 07-01 (v5.1.0): theta = theta_rel/R, so y3 scales with x as y1 and y2 do (the absolute
    # theta = 1 made y3 diverge to 1e9 - 1e36 for c = 10 and 100)
    x, s = _sine_in_noise()
    run = lambda c, **kw: smoothness_prior_filter_kalman(c * x, 0.01 * c ** 2, None, None, None, None, 250, **kw)
    base = run(1.0)
    assert np.sqrt(np.mean((base[7] - s) ** 2)) < 0.3
    for c in (1e-3, 10.0, 100.0, 1e3):
        out = run(c)
        assert all(np.all(np.isfinite(o)) for o in out)
        np.testing.assert_allclose(out[7] / c, base[7], rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(out[9], base[9], rtol=1e-9, atol=1e-9)  # the gain is dimensionless
    # the default is theta = 1 at R = 0.01: with a fixed R (gamma = 1) it is the legacy filter
    new = smoothness_prior_filter_kalman(x, 0.01, None, None, 1, None, 250)
    leg = smoothness_prior_filter_kalman(x, 0.01, None, None, 1, None, 250, defaults="legacy")
    np.testing.assert_array_equal(new[7], leg[7])
    np.testing.assert_array_equal(new[7], smoothness_prior_filter_kalman(x, 0.01, None, None, 1, None, 250,
                                                                         theta_rel=0.01)[7])
    # the legacy bound is absolute: it depends on the units (and diverges here)
    with np.errstate(all="ignore"):
        legc = smoothness_prior_filter_kalman(10 * x, 1.0, None, None, None, None, 250, defaults="legacy")
    assert not np.max(np.abs(legc[7] / 10 - base[7])) < 1.0
    # theta_rel = 0 is the Kalman gain recursion: with fixed Q and R, y3 = y1
    k = smoothness_prior_filter_kalman(x, 0.01, 2, 1e-6, 1, False, 250, theta_rel=0)
    np.testing.assert_allclose(k[7], k[0], rtol=1e-6, atol=1e-8)
    for bad in (-0.1, [0.1, 0.2], "a"):
        with pytest.raises((ValueError, TypeError)):
            smoothness_prior_filter_kalman(x, 0.01, None, None, None, None, 250, theta_rel=bad)


def test_smoothness_prior_hinf_falls_back_to_kalman_update():
    # audit 07-01: where the H-infinity filter does not exist (theta_rel >= 1 can violate
    # 1 + (1/R - theta) H P H' > 0) the Kalman update is used for that sample, with one warning
    x, _ = _sine_in_noise()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = smoothness_prior_filter_kalman(x, 0.01, None, None, None, None, 250, theta_rel=5.0)
    msgs = [str(m.message) for m in w if "H-infinity filter does not exist" in str(m.message)]
    assert len(msgs) == 1 and "first at sample 0" in msgs[0]
    # no divergence (where the filter exists with such a bound its gain is large, hence the margin)
    assert all(np.all(np.isfinite(o)) for o in out) and np.max(np.abs(out[7])) < 1e3
    # no warning with the default bound, nor with the legacy one (unchecked)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        smoothness_prior_filter_kalman(x, 0.01, None, None, None, None, 250)
        smoothness_prior_filter_kalman(x, 0.01, None, None, None, None, 250, defaults="legacy")


def test_smoothness_prior_all_zero_record_gives_zeros():
    # audit 07-02: the Q adaptation divided by the zero global norm (y1 and y2 were NaN)
    out = smoothness_prior_filter_kalman(np.zeros(100), 0.01, None, None, None, None, 10)
    for i in (0, 1, 7):
        np.testing.assert_array_equal(out[i], np.zeros(100))
    assert all(np.all(np.isfinite(o)) for o in out)


def test_smoothness_prior_positional_order_follows_matlab():
    # audit 07-03: the 8th to 12th positional arguments are X0, P0, y3_mode, defaults, theta_rel as
    # in MATLAB (the 8th was hinf, so a ported X0 was silently read as a switch); hinf is keyword-only
    x, _ = _sine_in_noise()
    x = x[:400]
    a = smoothness_prior_filter_kalman(x, 0.01, 1, None, None, None, 50, 5.0)
    b = smoothness_prior_filter_kalman(x, 0.01, 1, None, None, None, 50, X0=5.0)
    d = smoothness_prior_filter_kalman(x, 0.01, 1, None, None, None, 50)
    assert len(a) == 11
    for u, v in zip(a, b):
        np.testing.assert_array_equal(u, v)
    assert abs(a[0][0] - d[0][0]) > 0  # the given initial state is used
    assert len(smoothness_prior_filter_kalman(x, 0.01, 1, None, None, None, 50, 0.0)) == 11  # X0 = 0, not hinf
    full = smoothness_prior_filter_kalman(x, 0.01, 2, None, None, None, 50, [x[0], -x[0]], 10.0,
                                          "one-step-prediction", "legacy", 0.02)
    kw = smoothness_prior_filter_kalman(x, 0.01, 2, None, None, None, 50, X0=[x[0], -x[0]], P0=10.0,
                                        y3_mode="one-step-prediction", defaults="legacy", theta_rel=0.02)
    for u, v in zip(full, kw):
        np.testing.assert_array_equal(u, v)
    assert len(smoothness_prior_filter_kalman(x, 0.01, 1, None, None, None, 50, hinf=False)) == 7
    with pytest.raises(TypeError):
        smoothness_prior_filter_kalman(x, 0.01, 1, None, None, None, 50, None, None, None, None, None, False)
