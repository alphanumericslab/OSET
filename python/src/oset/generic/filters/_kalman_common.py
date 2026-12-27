"""
_kalman_common - Shared parts of the linear Kalman filters and smoothers of oset.generic.filters.

Helpers used by the Kalman notch filters (notch_filter_kalman, notch_filter_kalman_ar,
notch_filter_kalman_adaptive), the Kalman smoothness-prior and transfer-function filters and the
Kalman-based identification functions: the warning on a user-given zero noise covariance, the
MATLAB-compatible variance, the Rauch-Tung-Striebel smoother, the default noise and initial
covariances of the notch filters, and the forward pass of the two-state notch models. Each MATLAB
function carries the same steps inline.

Revision History:
    2026: First release (shared code of the Python ports)
    2026: notch_filter_pass stores P0 * eye(2) as the first a priori covariance of a scalar P0
        (was P0 in every entry, a singular matrix)
    2026 (v5.1.1): Text of the zero-noise warnings corrected: with Q = 0 the measurements still
        correct the initial uncertainty P0.

Authors:
    Reza Sameni, 2026

References:
    H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates of linear dynamic
    systems", AIAA Journal, vol. 3, no. 8, pp. 1445-1450, 1965.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

_ZERO_NOISE = {
    "Q": "{fn}: {name} (process noise) is zero, so the states evolve deterministically and the measurements "
         "only correct the initial uncertainty P0 (the gain tends to zero, unless the model is unstable); "
         "give {name} > 0",
    "R": "{fn}: {name} (observation noise) is zero, so the measurements are taken as exact; give {name} > 0",
}


def warn_zero_noise(fn, name, value, kind):
    """UserWarning when a user-given noise covariance is all zero (kind 'Q' or 'R').

    With a zero Q the states evolve deterministically and the measurements only correct the initial
    uncertainty P0; with a zero R the measurements are taken as exact. Both are legal but rarely
    intended. Same text as the MATLAB warnings '<fn>:zeroQ' and '<fn>:zeroR'. None or empty (the
    default) and a partly zero value do not warn.

    Parameters
    ----------
    fn : str
        Name of the calling function (prefix of the message).
    name : str
        Name of the argument in the caller (e.g. 'Q', 'Qbar').
    value : float, array_like or None
        The user-given covariance.
    kind : {'Q', 'R'}
        Process ('Q') or observation ('R') noise.
    """
    if value is None or np.size(value) == 0:
        return
    if np.all(np.asarray(value, dtype=float) == 0):
        warnings.warn(_ZERO_NOISE[kind].format(fn=fn, name=name), UserWarning, stacklevel=3)


def var(x):
    """Variance of the samples of x, flattened, with the N - 1 normalization of MATLAB's var."""
    return float(np.var(np.asarray(x, dtype=float).ravel(), ddof=1))


def rts_smoother(A, Xhat, Phat, Xbar, Pbar, gain="solve", symmetrize=False):
    """Rauch-Tung-Striebel smoother of a linear Kalman filter, backward from the last sample.

    With the smoother gain S[k] = Phat[k] A' Pbar[k+1]^-1:
    X[k] = Xhat[k] + S[k] (X[k+1] - Xbar[k+1]) and
    PS[k] = Phat[k] - S[k] (Pbar[k+1] - PS[k+1]) S[k]', starting from X[n-1] = Xhat[n-1] and
    PS[n-1] = Phat[n-1].

    Parameters
    ----------
    A : ndarray
        State transition matrix (L x L).
    Xhat, Phat : ndarray
        A posteriori states (L x n) and covariances (L x L x n) of the filter.
    Xbar, Pbar : ndarray
        A priori states (L x n) and covariances (L x L x n) of the filter.
    gain : {'solve', 'pinv', 'inv'}, optional
        How the smoother gain is computed, as in the MATLAB code of the caller: 'solve'
        (MATLAB's mrdivide), 'pinv' (pseudo-inverse, robust to a singular Pbar) or 'inv'.
        Default 'solve'.
    symmetrize : bool, optional
        Symmetrize each smoothed covariance against rounding. Default False.

    Returns
    -------
    X : ndarray
        Smoothed states (L x n).
    PS : ndarray
        Smoothed covariances (L x L x n).
    """
    n = Xhat.shape[1]
    X = np.zeros_like(Xhat)
    PS = np.zeros_like(Phat)
    X[:, -1] = Xhat[:, -1]
    PS[:, :, -1] = Phat[:, :, -1]
    for k in range(n - 2, -1, -1):
        PA = Phat[:, :, k] @ A.T
        if gain == "pinv":
            S = PA @ np.linalg.pinv(Pbar[:, :, k + 1])
        elif gain == "inv":
            S = PA @ np.linalg.inv(Pbar[:, :, k + 1])
        else:
            S = np.linalg.solve(Pbar[:, :, k + 1].T, PA.T).T
        X[:, k] = Xhat[:, k] + S @ (X[:, k + 1] - Xbar[:, k + 1])
        PS[:, :, k] = Phat[:, :, k] - S @ (Pbar[:, :, k + 1] - PS[:, :, k + 1]) @ S.T
        if symmetrize:
            PS[:, :, k] = (PS[:, :, k] + PS[:, :, k].T) / 2
    return X, PS


# Factor of the default notch-filter model-error variance: Q_FACTOR * max(abs(x))**2 (a variance,
# units of x^2). 1e-4 is the original factor, so for a peak-normalized x the default is the
# original 1e-4*max(abs(x)); with the default R = var(x), Q/R does not depend on the units of x.
NOTCH_Q_FACTOR = 1e-4
# Factor of the default initial covariances: P0_FACTOR times the signal power per state (a prior
# standard deviation 100 times the RMS of the signal, uninformative relative to it), as in
# smoothness_prior_filter_kalman.
P0_FACTOR = 1e4


def signal_power(x):
    """Power of the signal: mean(x**2) of the non-NaN samples, floored at eps (positive for an all-zero
    or empty x); MATLAB max(mean(x.^2, 'omitnan'), eps)."""
    pw = float(np.nanmean(np.asarray(x, dtype=float) ** 2)) if np.size(x) else np.nan
    return pw if pw > np.finfo(float).eps else float(np.finfo(float).eps)


def notch_default_q(x):
    """Default model-error variance of the notch filters: NOTCH_Q_FACTOR * max(abs(x))**2."""
    return NOTCH_Q_FACTOR * float(np.max(np.abs(x))) ** 2


def notch_default_p0(x):
    """Default initial covariance of the notch filters: P0_FACTOR * max(mean(x**2), eps) * eye(2).

    Both state components are samples of the interference sinusoid (units of x); independent of
    Q, so with Q = 0 the filter still adapts and the smoother is not singular.
    """
    return P0_FACTOR * signal_power(x) * np.eye(2)


def notch_initial_values(x, X0, P0, P0_default):
    """Initial state and covariance of the notch filters, defaults filled and sizes checked.

    X0 defaults to [x[1], x[0]] and must have 2 elements; P0 defaults to P0_default and must be a
    scalar (returned as a float, meaning P0 times the identity) or a 2 x 2 matrix. ValueError
    otherwise.
    """
    if X0 is None or np.size(X0) == 0:
        X0 = np.array([x[1], x[0]])
    X0 = np.asarray(X0, dtype=float).ravel()
    if X0.size != 2:
        raise ValueError("X0 should be a vector of length 2")
    if P0 is None or np.size(P0) == 0:
        P0 = P0_default
    if np.size(P0) == 1:
        P0 = float(np.ravel(P0)[0])
    else:
        P0 = np.asarray(P0, dtype=float)
        if P0.shape != (2, 2):
            raise ValueError("P0 should be a scalar or a 2 x 2 matrix")
    return X0, P0


def notch_filter_pass(x, A, H, BQBT, P0, R, gamma, var_winlen, gain, adaptive_q=None, X0=None):
    """Forward Kalman filter of the two-state notch models and Rauch-Tung-Striebel smoother.

    The model is X[k+1] = A X[k] + process noise, x[k] = H X[k] + observation noise (variance R).
    Each sample does the measurement update (gain, Joseph-form covariance, a posteriori state),
    the noise adaptation, and the time update. Two variants:

    - adaptive_q None (notch_filter_kalman, notch_filter_kalman_ar): fixed process covariance
      BQBT; R tracks the mean squared innovation over the last var_winlen samples,
      R <- gamma R + (1 - gamma) mean.
    - adaptive_q = (Qbar, B, wlen, Vmean) (notch_filter_kalman_adaptive): fixed R; the process
      covariance is Q B B' with Q = Qbar times the mean, over the last wlen samples, of the
      squared innovation divided by its predicted variance (H P H' + R), so Q grows when the
      innovations exceed what the model predicts. Vmean is an offset (the caller passes the
      mean of x) added to the predicted observation.

    Parameters
    ----------
    x : array_like
        Observed signal (flattened).
    A : ndarray
        State transition matrix (2 x 2).
    H : ndarray
        Observation vector (2,).
    BQBT : ndarray or None
        Process noise covariance (2 x 2) of the fixed-Q variant.
    P0 : float or ndarray
        Initial covariance: a scalar (times the identity) or a 2 x 2 matrix.
    R : float
        Observation noise variance (initial value when adapted).
    gamma : float
        Adaptation rate of R (fixed-Q variant), 0 < gamma <= 1.
    var_winlen : int
        Window of the adaptation of R (samples; fixed-Q variant).
    gain : {'solve', 'pinv', 'inv'}
        Smoother gain computation, see rts_smoother.
    adaptive_q : tuple or None, optional
        (Qbar, B, wlen, Vmean) of the adaptive-Q variant. Default None.
    X0 : array_like or None, optional
        Initial state (2 elements). Default None: [x[1], x[0]].

    Returns
    -------
    Xhat, X : ndarray
        Filtered and smoothed states (2 x N).
    Pbar, Phat, PS : ndarray
        A priori, a posteriori and smoothed covariances (2 x 2 x N).
    Kgain : ndarray
        Kalman gains (2 x N).
    """
    x = np.asarray(x, dtype=float).ravel()
    n = len(x)
    Xminus = np.array([x[1], x[0]]) if X0 is None else np.asarray(X0, dtype=float).ravel().copy()
    Pminus = P0 * np.eye(2) if np.ndim(P0) == 0 else np.asarray(P0, dtype=float).copy()
    Xhat = np.zeros((2, n))
    Xbar = np.zeros((2, n))
    Phat = np.zeros((2, 2, n))
    Pbar = np.zeros((2, 2, n))
    Kgain = np.zeros((2, n))
    vmean = 0.0
    # Memories of the noise adaptation: recent squared innovations (initialized at R) for the
    # adaptation of R; recent innovation variances and squared innovations for the adaptive Q.
    if adaptive_q is None:
        mem2 = np.zeros(var_winlen) + R
    else:
        qbar, B, wlen, vmean = adaptive_q
        mem1 = np.ones(wlen)
        mem2 = np.ones(wlen)
        Q = qbar
    eye = np.eye(2)
    for k in range(n):
        # Measurement update: gain, Joseph-form covariance (stays positive semidefinite), state.
        Xbar[:, k] = Xminus
        Pbar[:, :, k] = Pminus.T
        HP = H @ Pminus
        s = float(HP @ H) + R  # predicted innovation variance
        K = Pminus @ H / s
        IKH = eye - np.outer(K, H)
        Pplus = IKH @ Pminus @ IKH.T + np.outer(K, K) * R
        innovation = x[k] - (float(H @ Xminus) + vmean)
        Xplus = Xminus + K * innovation
        # Noise adaptation: R tracks the mean squared innovation, or the innovation and its
        # predicted variance are stored for the adaptive Q.
        if adaptive_q is None:
            mem2 = np.concatenate([[innovation ** 2], mem2[:-1]])
            R = gamma * R + (1 - gamma) * np.mean(mem2)
        else:
            mem1 = np.concatenate([[s], mem1[:-1]])
            mem2 = np.concatenate([[innovation ** 2], mem2[:-1]])
        Pplus = (Pplus + Pplus.T) / 2  # symmetric against rounding
        # Time update; the adaptive Q of the next step is Qbar times the mean normalized squared
        # innovation.
        Xminus = A @ Xplus
        if adaptive_q is None:
            Pminus = A @ Pplus @ A.T + BQBT
        else:
            Pminus = A @ Pplus @ A.T + Q * np.outer(B, B)
            Q = qbar * np.mean(mem2 / mem1)
        Xhat[:, k] = Xplus
        Phat[:, :, k] = Pplus.T
        Kgain[:, k] = K
    X, PS = rts_smoother(A, Xhat, Phat, Xbar, Pbar, gain=gain, symmetrize=True)
    return Xhat, X, Pbar, Phat, PS, Kgain
