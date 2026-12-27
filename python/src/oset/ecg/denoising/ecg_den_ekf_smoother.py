"""
ecg_den_ekf_smoother - ECG denoising with the extended Kalman filter (EKF) and smoother (EKS) of the
phase-domain sum-of-Gaussians ECG dynamical model.

Revision History:
    2006: First release (EKSmoother, MATLAB).
    2026: Renamed from EKSmoother; Python port. The window lengths are required inputs in seconds
        (innov_wlen_s, r_adapt_wlen_s; were VarWinlen1 and VarWinlen2 in samples). The ECG
        observation noise adaptation uses the ECG innovations of the whole adaptation window (it
        averaged one column of the memory). Warning when Q or R is zero.
    2026: The innovation consistency measure a is the normalized innovation squared of each row.
        The 2006 normalization was wrong: row 1 divided the post-update phase residual by the ECG
        innovation variance, and row 2 used the prior covariance without the forgetting factor.
        The estimates are unchanged.
    2026: The phase distance to each kernel center is fully wrapped to [-pi, pi) (mod), as in
        ecg_gen_from_phase; the 2006 rem left it in (-2*pi, 2*pi), so a kernel near +-pi lost its
        part across the phase wrap in the state equation and its Jacobians.
    2026 (v5.1.0): Phase distance of the amplitude update taken at theta(k), matching the paper.
    2026 (v5.1.1): Help and warning text of a zero Q or R corrected: with Q = 0 the measurements
        still correct the initial uncertainty P0.

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.modeling._common import wrap
from oset.generic.filters._kalman_common import warn_zero_noise


def ecg_den_ekf_smoother(Y, X0, P0, Q, R, Wmean, Vmean, Inits, innov_wlen_s, tau, gamma, r_adapt_wlen_s, flag=0):
    """Extended Kalman filter and smoother of the phase-domain sum-of-Gaussians ECG model.

    The ECG is modeled as a two-state nonlinear dynamical system. The state is [theta, z]: the
    cardiac phase theta (rad, in [-pi, pi]) and the ECG amplitude z. Between samples (dt = 1/fs)
    the phase rotates at the angular heart rate w, theta(k+1) = theta(k) + w*dt (wrapped to
    [-pi, pi]), and the amplitude follows the derivative of a sum of L Gaussian kernels in the
    phase domain,

        z(k+1) = z(k) - dt * sum_i w*alpha_i/b_i^2 * dtheta_i * exp(-dtheta_i^2/(2*b_i^2)) + eta,

    with dtheta_i = mod(theta(k) - theta_i + pi, 2*pi) - pi (wrapped to [-pi, pi)) and kernel amplitudes alpha_i, widths b_i and
    centers theta_i (e.g. from ecg_beat_fitter_gmm_gui or ecg_beat_fitter_gmm_auto). The kernel
    parameters, w and the additive amplitude term eta are the 3L+2 process noises (W, mean Wmean,
    covariance Q), so beat-to-beat morphology and rate variations are absorbed by the filter.
    Both state variables are observed in additive noise (V, mean Vmean, covariance R): the phase,
    built from the R-peaks (e.g. with phase_calculator), and the noisy ECG.

    At each sample the EKF linearizes the model around the current estimate and updates the state
    with the two observations one at a time (sequential scalar updates, Joseph-form covariance).
    An optional forgetting factor exp(-dt/tau) inflates the covariance to follow non-stationary
    data. The ECG observation noise variance can adapt to the squared ECG innovations of a
    sliding window (rate gamma), which lets the filter track changing noise levels. The EKS is
    the Rauch-Tung-Striebel smoother run backward over the EKF results; its amplitude estimate
    (Xeks[1]) is usually the denoised ECG of choice.

    Parameters
    ----------
    Y : array_like
        Observations, 2 x N: phase in rad (row 0) and noisy ECG (row 1; any amplitude unit,
        called the ECG unit below).
    X0 : array_like
        Initial state [theta, z] (2): phase (rad) and ECG (ECG unit).
    P0 : array_like
        Covariance of the initial state (2 x 2; diagonal in rad^2 and ECG unit^2).
    Q : array_like
        Process noise covariance (3L+2 x 3L+2), in the order [alpha_1..L, b_1..L, theta_1..L, w,
        eta] (alpha and eta: ECG unit^2; b and theta: rad^2; w: (rad/s)^2).
    R : array_like
        Observation noise covariance (2 x 2; diagonal in rad^2 and ECG unit^2); R[1, 1] is the
        initial ECG noise variance when adapted.
    Wmean : array_like
        Mean process noise vector (3L+2), same order as Q (units of the square roots of the
        diagonal of Q).
    Vmean : array_like
        Mean observation noise vector (2; rad and ECG unit).
    Inits : array_like
        [alpha_1..L, b_1..L, theta_1..L, w, fs]: kernel amplitudes (ECG unit), widths (rad) and
        centers (rad), angular heart rate (rad/s) and sampling frequency (Hz).
    innov_wlen_s : float
        Innovation monitoring window length (s; required), converted to ceil(innov_wlen_s*fs)
        samples with fs = Inits[-1]; 0 monitors the last sample only.
    tau : float or None
        Forgetting time of the filter (s); None for no forgetting factor.
    gamma : float
        Observation covariance adaptation rate, 0 < gamma <= 1 (1: no adaptation):
        R[1, 1] <- gamma*R[1, 1] + (1-gamma)*(mean squared ECG innovation of the adaptation window).
    r_adapt_wlen_s : float
        Observation covariance adaptation window length (s; required), converted to
        ceil(r_adapt_wlen_s*fs) samples with fs = Inits[-1]; 0 adapts to the last sample only.
    flag : int, optional
        Progress bar in MATLAB; ignored in Python.

    Returns
    -------
    Xekf : ndarray
        EKF state estimates (2 x N): phase (row 0, rad) and denoised ECG (row 1, units of Y[1]).
    Pekf : ndarray
        EKF state covariance matrices (2 x 2 x N; units of P0).
    Xeks : ndarray
        EKS state estimates (2 x N): phase (row 0, rad) and denoised ECG (row 1, units of Y[1]).
    Peks : ndarray
        EKS state covariance matrices (2 x 2 x N; units of P0).
    a : ndarray
        Innovation consistency measure (2 x N, dimensionless): the moving average, over the
        innovation monitoring window (innov_wlen_s), of the normalized innovation squared (NIS) of
        each observation row: its squared innovation (observation minus prediction, before the
        row's own update) divided by its predicted variance (the denominator of the Kalman gain,
        C P C' + alpha R[j, j]). Each row's expected value is 1 when the filter is consistent.
        a[0], phase consistency: above 1 when the heart rate changes faster than the phase model
        (w) and Q allow, or at R-peak detection errors. The phase innovation is at most pi (and 0
        at the beat boundaries), because of the phase wrap reset (see Notes).
        a[1], ECG model consistency: above 1 when the beat morphology departs from the Gaussian
        kernel model or R[1, 1] is underestimated.

    Notes
    -----
    A Q or R of zero (all entries) gives a UserWarning (not an error): with Q = 0 the states
    evolve deterministically and the measurements only correct the initial uncertainty P0 (the
    gain tends to zero, unless the model is unstable); with R = 0 the measurements are taken as
    exact. A partly zero Q (e.g. fixed kernel parameters) does not warn, and the adapted R may
    become zero internally without a warning.

    When the predicted and observed phases differ by more than pi (a wrap at the beat boundary),
    the predicted phase is reset to the observed one.

    References
    ----------
    R. Sameni, M. B. Shamsollahi, C. Jutten, and G. D. Clifford, "A nonlinear Bayesian filtering
    framework for ECG denoising," IEEE Transactions on Biomedical Engineering, 54(12), 2172-2185,
    2007, doi:10.1109/TBME.2007.897817.

    McSharry, P. E., Clifford, G. D., Tarassenko, L., and Smith, L. A. (2003). A dynamical model
    for generating synthetic electrocardiogram signals. IEEE Transactions on Biomedical
    Engineering, 50(3), 289-294, doi:10.1109/TBME.2003.808805.

    Y. Bar-Shalom, X. R. Li, and T. Kirubarajan, Estimation with Applications to Tracking and
    Navigation, Wiley, 2001 (normalized innovation squared consistency test).

    Examples
    --------
    0.5 s innovation monitoring and 3 s observation covariance adaptation windows, adaptation
    rate 0.95, no forgetting factor:

    >>> Xeks = ecg_den_ekf_smoother(Y, X0, P0, Q, R, Wmean, Vmean, Inits, 0.5, None, 0.95, 3)[2]  # doctest: +SKIP
    >>> ecg_denoised = Xeks[1]  # doctest: +SKIP
    """
    if innov_wlen_s is None or np.size(innov_wlen_s) == 0:
        raise ValueError("innov_wlen_s (the innovation monitoring window length, in seconds) is required")
    if r_adapt_wlen_s is None or np.size(r_adapt_wlen_s) == 0:
        raise ValueError("r_adapt_wlen_s (the observation covariance adaptation window length, in seconds) "
                         "is required")
    warn_zero_noise("ecg_den_ekf_smoother", "Q", Q, "Q")
    warn_zero_noise("ecg_den_ekf_smoother", "R", R, "R")
    Y = np.asarray(Y, dtype=float)
    Inits = np.asarray(Inits, dtype=float).ravel()
    nk = (len(Inits) - 2) // 3
    alphai, bi, tetai = Inits[:nk], Inits[nk:2 * nk], Inits[2 * nk:3 * nk]
    w, fs = Inits[3 * nk], Inits[3 * nk + 1]
    dt = 1 / fs
    Q = np.asarray(Q, dtype=float)
    R = np.array(R, dtype=float)
    Vmean = np.asarray(Vmean, dtype=float).ravel()
    # Innovation memory lengths in samples
    VarWinlen1 = int(np.ceil(float(innov_wlen_s) * fs))
    VarWinlen2 = int(np.ceil(float(r_adapt_wlen_s) * fs))
    # Forgetting factor: dividing the covariance by alpha < 1 at each step discounts old samples
    # with the time constant tau
    alpha = 1.0 if tau is None or np.size(tau) == 0 else np.exp(-dt / float(tau))

    def state_prop(x):
        # State equation: phase advanced by w*dt and wrapped, amplitude advanced by the derivative
        # of the sum of Gaussians (process noise at its mean through the stored parameters).
        th = x[0] + w * dt
        if th > np.pi:
            th -= 2 * np.pi
        # phase distance to each kernel center, wrapped to [-pi, pi) (MATLAB mod)
        # d = wrap(th - tetai)  # v5.0.0
        d = wrap(x[0] - tetai)  # v5.1.0: phase distance at theta(k), as in the paper (eq. 7)
        return np.array([th, x[1] - dt * np.sum(w * alphai / bi ** 2 * d * np.exp(-d ** 2 / (2 * bi ** 2)))])

    def linearize(x):
        # Jacobians of the state equation w.r.t. the state (A, 2 x 2) and the process noise
        # [alpha_1..L, b_1..L, theta_1..L, w, eta] (F, 2 x 3L+2).
        d = wrap(x[0] - tetai)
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
    # Innovation memories: mem1 holds the normalized squared innovations for the whiteness
    # measure, mem2 the squared innovations for the R adaptation (initialized at the given ECG
    # variance)
    mem2 = np.zeros((2, VarWinlen2)) + R[1, 1]
    mem1 = np.ones((2, VarWinlen1))
    a = np.zeros((2, n))
    eye = np.eye(2)
    # Forward pass: extended Kalman filter
    for k in range(n):
        # Phase wrap: at a beat boundary the prediction and the observed phase can lie on opposite
        # sides of +/-pi; reset the prediction to the observation to avoid a 2*pi innovation
        if abs(Xminus[0] - Y[0, k]) > np.pi:  # phase wrap of the prediction
            Xminus[0] = Y[0, k]
        Xbar[:, k] = Xminus
        Pbar[:, :, k] = Pminus.T
        XX, PP = Xminus.copy(), Pminus.copy()
        # Sequential scalar measurement updates (phase, then ECG): with a diagonal R and no
        # forgetting factor this equals the joint update, and it avoids a matrix inverse; the
        # forgetting factor alpha is applied at each scalar update; the observation Jacobians are
        # identity
        inov = np.zeros(2)  # innovation of each row before its own update
        S = np.zeros(2)  # its predicted variance
        for jj in range(2):
            Yminus = XX + Vmean
            C = eye[jj]
            inov[jj] = Y[jj, k] - Yminus[jj]  # innovation of row jj
            S[jj] = float(C @ PP @ C) + alpha * R[jj, jj]  # its predicted variance
            K = PP @ C / S[jj]
            IKC = eye - np.outer(K, C)
            PP = (IKC @ PP @ IKC.T + np.outer(K, K) * R[jj, jj]) / alpha
            XX = XX + K * (Y[jj, k] - Yminus[jj])
        # Innovation monitoring: normalized innovation squared of each row (its squared innovation
        # divided by its predicted variance, the denominator of the gain)
        mem1 = np.hstack([(inov ** 2 / S)[:, None], mem1[:, :-1]])
        mem2 = np.hstack([(inov ** 2)[:, None], mem2[:, :-1]])
        a[:, k] = np.mean(mem1, axis=1)
        # Adapt the ECG observation noise variance toward the windowed mean squared ECG innovation
        R[1, 1] = gamma * R[1, 1] + (1 - gamma) * np.mean(mem2[1, :])  # ECG row, last VarWinlen2 samples
        Xplus = XX
        Pplus = (PP + PP.T) / 2  # enforce symmetry against round-off
        # Time update: propagate the state with the nonlinear model and the covariance with its
        # Jacobians
        Xminus = state_prop(Xplus)
        A, F = linearize(Xplus)
        Pminus = A @ Pplus @ A.T + F @ Q @ F.T
        Xhat[:, k] = Xplus
        Phat[:, :, k] = Pplus.T

    # Backward pass: Rauch-Tung-Striebel smoother over the EKF estimates, with the state Jacobian
    # evaluated at the filtered estimate
    X = np.zeros_like(Xhat)
    PS = np.zeros_like(Phat)
    X[:, -1] = Xhat[:, -1]
    PS[:, :, -1] = Phat[:, :, -1]
    for k in range(n - 2, -1, -1):
        A, _ = linearize(Xhat[:, k])
        S = np.linalg.solve(Pbar[:, :, k + 1].T, (Phat[:, :, k] @ A.T).T).T  # Phat A' Pbar^-1
        X[:, k] = Xhat[:, k] + S @ (X[:, k + 1] - Xbar[:, k + 1])
        PS[:, :, k] = Phat[:, :, k] - S @ (Pbar[:, :, k + 1] - PS[:, :, k + 1]) @ S.T
    return Xhat, Phat, X, PS, a
