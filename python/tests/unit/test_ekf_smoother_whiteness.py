"""ecg_den_ekf_smoother: the innovation consistency measure a (normalized innovation squared).

Item 146: a(1,:) divided the post-update phase residual (rad^2) by the ECG innovation variance
(uV^2) and a(2,:) used the prior covariance without the forgetting factor. Each row is now the
normalized innovation squared of its own observation, averaged over innov_wlen_s; the estimates
are unchanged.
"""

import numpy as np
import pytest

from oset.ecg.denoising import ecg_den_ekf_smoother

pytestmark = pytest.mark.unit

FS = 500.0  # Hz
W = 2 * np.pi * 1.2  # angular heart rate (rad/s)
# Kernel amplitudes (uV), widths (rad) and centers (rad) of a P-QRS-T beat
PRM = np.array([100.0, -150.0, 1000.0, -200.0, 300.0, 0.2, 0.05, 0.04, 0.05, 0.4, -1.2, -0.15, 0.0, 0.15, 1.5])
# Process noise: 5 % of the amplitudes and widths, 0.02 rad on the centers, 5 % on w, 1 uV on eta
Q = np.diag(np.r_[(0.05 * PRM[:10]) ** 2, 0.02 ** 2 * np.ones(5), (0.05 * W) ** 2, 1.0])
R = np.diag([0.02 ** 2, 20.0 ** 2])  # phase (rad^2) and ECG (uV^2) observation noise


def _synthesize(rng, n, w_true=None):
    # Phase and ECG drawn from the filter's own model with the process noise Q and the observation
    # noise R; w_true (rad/s per sample) replaces the mean angular heart rate of the data
    dt, nk = 1 / FS, 5
    wn = np.r_[PRM, W, 0.0] + rng.standard_normal((n, 3 * nk + 2)) * np.sqrt(np.diag(Q))
    if w_true is not None:
        wn[:, 3 * nk] += w_true - W
    th, z = np.zeros(n), np.zeros(n)
    th[0] = -np.pi
    for k in range(n - 1):
        p = wn[k]
        al, b, t, wk, eta = p[:nk], p[nk:2 * nk], p[2 * nk:3 * nk], p[3 * nk], p[3 * nk + 1]
        th[k + 1] = th[k] + wk * dt
        if th[k + 1] > np.pi:
            th[k + 1] -= 2 * np.pi
        d = np.mod(th[k + 1] - t + np.pi, 2 * np.pi) - np.pi   # wrapped phase distance, as in the filter
        z[k + 1] = z[k] - dt * np.sum(wk * al / b ** 2 * d * np.exp(-d ** 2 / (2 * b ** 2))) + eta
    y1 = np.mod(th + np.sqrt(R[0, 0]) * rng.standard_normal(n) + np.pi, 2 * np.pi) - np.pi
    y2 = z + np.sqrt(R[1, 1]) * rng.standard_normal(n)
    return np.vstack([y1, y2]), th[0], z[0]


def _run(Y, x0, tau=None, gamma=1.0, innov_wlen_s=0.0, r_adapt_wlen_s=0.0, f=ecg_den_ekf_smoother):
    return f(Y, x0, np.diag(np.diag(R)), Q, R, np.r_[PRM, W, 0.0], [0.0, 0.0], np.r_[PRM, W, FS],
             innov_wlen_s, tau, gamma, r_adapt_wlen_s)


def test_ekf_smoother_whiteness_is_one_for_a_consistent_filter():
    # Data from the filter's own model with the true Q and R: the time average of each row of a
    # is 1. Under consistency the normalized innovations squared are chi-square(1) (mean 1,
    # variance 2), so the average of N samples has a standard deviation sqrt(2/N) (0.014 here);
    # the tolerance allows 3.29 of them (99.9 %) plus 0.06 for the EKF linearization error
    # (about +3 % on this model). The 2006 measure gave about 1e-6 on row 1 (rad^2 / uV^2).
    n = 10000
    Y, th0, z0 = _synthesize(np.random.default_rng(0), n)
    a = _run(Y, [th0, z0])[4]
    m = np.mean(a[:, int(FS):], axis=1)  # after a 1 s transient
    tol = 3.29 * np.sqrt(2 / (n - FS)) + 0.06
    assert a.shape == (2, n)
    assert np.all(np.abs(m - 1) < tol), m


def test_ekf_smoother_whiteness_flags_a_heart_rate_change():
    # The data heart rate steps from 1.2 Hz to 1.6 Hz while the model keeps w = 2*pi*1.2 rad/s: the
    # phase consistency row rises far above 1 after the change, and stays near 1 before it
    n = 10000
    w_true = np.r_[np.full(n // 2, W), np.full(n - n // 2, 2 * np.pi * 1.6)]
    Y, th0, z0 = _synthesize(np.random.default_rng(0), n, w_true)
    a = _run(Y, [th0, z0], innov_wlen_s=0.5)[4]
    before = np.mean(a[0, int(FS):n // 2])
    after = np.mean(a[0, n // 2:n // 2 + int(2 * FS)])
    assert abs(before - 1) < 0.2, before
    assert after > 5, after


def test_ekf_smoother_kernel_across_the_phase_wrap():
    # A kernel centered at pi - 0.05 rad (width 0.3 rad) straddles the beat boundary. With the ECG observation
    # ignored (huge R) and a perfectly observed phase, the filtered amplitude integrates the model: it must be the
    # Gaussian kernel of the wrapped phase distance, beat after beat. The 2006 rem(theta - theta_i, 2*pi) cut the
    # kernel at the wrap, so z climbed by about the kernel amplitude (500 uV) at every beat.
    fs, w, n = 500.0, 2 * np.pi * 1.0, 2500                  # Hz, rad/s (60 bpm), samples (5 beats)
    alpha, b, c = 500.0, 0.3, np.pi - 0.05                   # uV, rad, rad
    th = np.mod(w * np.arange(n) / fs, 2 * np.pi) - np.pi     # rad, starts at -pi
    ref = alpha * np.exp(-(np.mod(th - c + np.pi, 2 * np.pi) - np.pi) ** 2 / (2 * b ** 2))
    prm = np.array([alpha, b, c])
    tiny = 1e-12                                             # near-zero process noise (not zero: no warning)
    out = ecg_den_ekf_smoother(np.vstack([th, np.zeros(n)]), [th[0], ref[0]], np.diag([1e-10, 1e-10]),
                               tiny * np.eye(5), np.diag([1e-10, 1e12]), np.r_[prm, w, 0.0], [0.0, 0.0],
                               np.r_[prm, w, fs], 0.0, None, 1.0, 0.0)
    z = out[0][1]
    beat = int(fs)                                           # samples per beat
    assert np.max(np.abs(z[::beat] - ref[0])) < 1e-6 * alpha   # no drift from beat to beat
    assert np.max(np.abs(z - ref)) < 0.02 * alpha              # Euler integration error of the model


@pytest.mark.parametrize("tau, gamma", [(None, 1.0), (2.0, 0.95)])
def test_ekf_smoother_whiteness_leaves_the_estimates_unchanged(tau, gamma):
    # The four estimates and the R adaptation are bitwise those of the 2006 code (inline copy below)
    n = 2000
    Y, th0, z0 = _synthesize(np.random.default_rng(1), n)
    new = _run(Y, [th0, z0], tau, gamma, 0.5, 0.5)
    old = _run(Y, [th0, z0], tau, gamma, 0.5, 0.5, f=_ecg_den_ekf_smoother_2006)
    for k in range(4):
        assert np.array_equal(new[k], old[k]), k
    assert not np.array_equal(new[4], old[4])


def _ecg_den_ekf_smoother_2006(Y, X0, P0, Q, R, Wmean, Vmean, Inits, innov_wlen_s, tau, gamma, r_adapt_wlen_s):
    # The algorithm before item 146 (only its whiteness measure differs), to check the estimates; its phase
    # distance is the wrapped one of the current model (the 2006 rem was replaced later, see the wrap test below)
    Y = np.asarray(Y, dtype=float)
    Inits = np.asarray(Inits, dtype=float).ravel()
    nk = (len(Inits) - 2) // 3
    alphai, bi, tetai = Inits[:nk], Inits[nk:2 * nk], Inits[2 * nk:3 * nk]
    w, fs = Inits[3 * nk], Inits[3 * nk + 1]
    dt = 1 / fs
    Q = np.asarray(Q, dtype=float)
    R = np.array(R, dtype=float)
    Vmean = np.asarray(Vmean, dtype=float).ravel()
    VarWinlen1 = int(np.ceil(float(innov_wlen_s) * fs))
    VarWinlen2 = int(np.ceil(float(r_adapt_wlen_s) * fs))
    alpha = 1.0 if tau is None or np.size(tau) == 0 else np.exp(-dt / float(tau))

    def state_prop(x):
        th = x[0] + w * dt
        if th > np.pi:
            th -= 2 * np.pi
        d = np.mod(x[0] - tetai + np.pi, 2 * np.pi) - np.pi  # at theta(k), as the current model (v5.1.0)
        return np.array([th, x[1] - dt * np.sum(w * alphai / bi ** 2 * d * np.exp(-d ** 2 / (2 * bi ** 2)))])

    def linearize(x):
        d = np.mod(x[0] - tetai + np.pi, 2 * np.pi) - np.pi
        e = np.exp(-d ** 2 / (2 * bi ** 2))
        A = np.array([[1.0, 0.0], [-dt * np.sum(w * alphai / bi ** 2 * (1 - d ** 2 / bi ** 2) * e), 1.0]])
        F = np.zeros((2, 3 * nk + 2))
        F[0, 3 * nk] = dt
        F[1, :nk] = -dt * w / bi ** 2 * d * e
        F[1, nk:2 * nk] = 2 * dt * alphai * w * d / bi ** 3 * (1 - d ** 2 / (2 * bi ** 2)) * e
        F[1, 2 * nk:3 * nk] = dt * w * alphai / bi ** 2 * e * (1 - d ** 2 / bi ** 2)
        F[1, 3 * nk] = -np.sum(dt * alphai * d / bi ** 2 * e)
        F[1, 3 * nk + 1] = 1.0
        return A, F

    n = Y.shape[1]
    Xminus = np.asarray(X0, dtype=float).ravel().copy()
    Pminus = np.asarray(P0, dtype=float)
    Xbar, Xhat = np.zeros((2, n)), np.zeros((2, n))
    Pbar, Phat = np.zeros((2, 2, n)), np.zeros((2, 2, n))
    mem2 = np.zeros((2, VarWinlen2)) + R[1, 1]
    mem1 = np.ones((2, VarWinlen1))
    a = np.zeros((2, n))
    eye = np.eye(2)
    for k in range(n):
        if abs(Xminus[0] - Y[0, k]) > np.pi:
            Xminus[0] = Y[0, k]
        Xbar[:, k] = Xminus
        Pbar[:, :, k] = Pminus.T
        XX, PP = Xminus.copy(), Pminus.copy()
        for jj in range(2):
            Yminus = XX + Vmean
            C = eye[jj]
            K = PP @ C / (float(C @ PP @ C) + alpha * R[jj, jj])
            IKC = eye - np.outer(K, C)
            PP = (IKC @ PP @ IKC.T + np.outer(K, K) * R[jj, jj]) / alpha
            XX = XX + K * (Y[jj, k] - Yminus[jj])
        inov = Y[:, k] - Yminus
        Yk = Pminus[1, 1] + R[1, 1]
        mem1 = np.hstack([(inov ** 2 / Yk)[:, None], mem1[:, :-1]])
        mem2 = np.hstack([(inov ** 2)[:, None], mem2[:, :-1]])
        a[:, k] = np.mean(mem1, axis=1)
        R[1, 1] = gamma * R[1, 1] + (1 - gamma) * np.mean(mem2[1, :])
        Xplus = XX
        Pplus = (PP + PP.T) / 2
        Xminus = state_prop(Xplus)
        A, F = linearize(Xplus)
        Pminus = A @ Pplus @ A.T + F @ Q @ F.T
        Xhat[:, k] = Xplus
        Phat[:, :, k] = Pplus.T
    X = np.zeros_like(Xhat)
    PS = np.zeros_like(Phat)
    X[:, -1] = Xhat[:, -1]
    PS[:, :, -1] = Phat[:, :, -1]
    for k in range(n - 2, -1, -1):
        A, _ = linearize(Xhat[:, k])
        S = np.linalg.solve(Pbar[:, :, k + 1].T, (Phat[:, :, k] @ A.T).T).T
        X[:, k] = Xhat[:, k] + S @ (X[:, k + 1] - Xbar[:, k + 1])
        PS[:, :, k] = Phat[:, :, k] - S @ (Pbar[:, :, k + 1] - PS[:, :, k + 1]) @ S.T
    return Xhat, Phat, X, PS, a
