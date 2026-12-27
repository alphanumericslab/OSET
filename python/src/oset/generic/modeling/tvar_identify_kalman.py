"""
tvar_identify_kalman - Time-variant autoregressive (AR) model coefficients
estimated by a Kalman filter and smoother.

Revision History:
    2006: First release
    2023: Renamed from deprecated version TimeVariantAR()
    2026: Python port
    2026: Renamed from time_variant_ar_kalman (purpose-based names; the MATLAB name
        time_variant_ar_kalman remains as a deprecated wrapper); renamed again from tvar_kalman
        to tvar_identify_kalman, for coherence with the other
        identification tools (no alias for tvar_kalman)
    2026: The AR model is fitted to the zero-mean signal (the global mean was added to the
        prediction while the regressor used the raw data, so the coefficients depended on the
        offset)
    2026: The sizes of x0 and p0 are checked and p0 may be an order x order matrix; a warning
        when q or R is zero
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.
    2026 (v5.1.1): Help and warning text of a zero q or R corrected: with q = 0 the measurements
        still correct the initial uncertainty P0.

Authors:
    Reza Sameni, 2006-2026

References:
    H. E. Rauch, F. Tung and C. T. Striebel (1965). Maximum likelihood estimates of linear
    dynamic systems. AIAA Journal, 3(8), 1445-1450, doi:10.2514/3.3166.
    S. Haykin (2002). Adaptive Filter Theory, 4th ed., Prentice Hall.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.generic.filters._kalman_common import warn_zero_noise


def tvar_identify_kalman(data, order, x0, q, R, p0, alpha):
    """Time-variant AR coefficients by Kalman filtering and smoothing.

    The AR coefficients ``a(n) = [a_1(n) ... a_L(n)]`` (L = order) are the Kalman state, a
    random walk a(n+1) = a(n) + w(n) with cov(w) = q*I, and each sample is the observation
    ``yc(n) = -[yc(n-1) ... yc(n-L)] a(n) + v(n)``, ``var(v) = R``, where
    ``yc = data - mean(data)`` (MATLAB's AR convention, A(z) = 1 + a_1 z^-1 + ... + a_L z^-L, as
    aryule/arburg). An AR model describes a zero-mean process, so the sample mean is removed
    first and the coefficients do not depend on a constant offset of the data. (A slowly varying
    mean can instead be tracked by augmenting the state with a constant-intercept term; that
    standard alternative is not implemented here.) The forward Kalman filter tracks the
    coefficients causally (with an optional forgetting factor alpha) and a Rauch-Tung-Striebel
    smoother uses the whole record. A typical use is to model a nonstationary noise template
    (e.g., ECG baseline wander, muscle or electrode-motion noise) and to synthesize new noise by
    filtering white noise through the time-varying AR model.

    Parameters
    ----------
    data : array_like
        Template signal used for model training (vector of length N, any orientation; no NaN; any
        amplitude unit).
    order : int
        AR model order L.
    x0 : array_like
        Initial AR coefficients, e.g., a global AR model of the entire signal (length ``order``,
        any orientation, without the leading 1 of the AR polynomial).
    q : float
        Variance of the per-sample random-walk changes of the AR coefficients (the coefficients
        have no units).
    R : float
        Observation noise variance (variance of the AR innovations of the zero-mean signal; units
        of data^2).
    p0 : float or array_like
        Initial state covariance: a scalar (times the identity) or an order x order matrix. A
        large p0 (relative to the squared coefficients) makes the prior uninformative.
    alpha : float
        Forgetting factor, 0 < alpha <= 1 (1 for the standard Kalman filter; alpha < 1 discounts
        past samples by inflating the covariance).

    Returns
    -------
    ARCoefsKF : ndarray
        Kalman filter estimates (order x N).
    ARCoefsKS : ndarray
        Kalman smoother estimates (order x N).

    Raises
    ------
    ValueError
        If x0 does not have ``order`` elements or p0 is neither a scalar nor order x order.

    Notes
    -----
    A q or R of zero gives a UserWarning (not an error): with q = 0 the states evolve
    deterministically and the measurements only correct the initial uncertainty P0 (the gain tends
    to zero, unless the model is unstable); with R = 0 the measurements are taken as exact. The
    first ``order`` samples use a regressor padded with zeros.

    Examples
    --------
    TV-AR(12) model of a noise template, initialized by a global Yule-Walker model (see
    examples/modeling/example_ar_noise_synthesis.py)::

        a0 = ...  # global AR(12) polynomial [1, a_1, ..., a_12] of the template
        q = (0.05 * np.max(np.abs(a0[1:]))) ** 2  # random-walk std: 5% of the largest coefficient
        Ahat, Asmoothed = tvar_identify_kalman(template, 12, a0[1:], q, 1.0, 1e6 * q, 1.0)
    """
    # Input checks.
    warn_zero_noise("tvar_identify_kalman", "q", q, "Q")
    warn_zero_noise("tvar_identify_kalman", "R", R, "R")
    if np.size(x0) != order:
        raise ValueError("x0 should be a vector of length order")
    if np.size(p0) == 1:
        Pminus = p0 * np.eye(order)
    else:
        Pminus = np.asarray(p0, dtype=float)
        if Pminus.shape != (order, order):
            raise ValueError("p0 should be a scalar or an order x order matrix")
    # Zero-mean signal and random-walk model of the coefficients.
    d = np.asarray(data, dtype=float).ravel()
    d = d - np.mean(d)  # zero-mean signal: the AR model describes a zero-mean process
    N = len(d)
    Q = q * np.eye(order)
    Xminus = np.asarray(x0, dtype=float).ravel()
    Pbar, Phat = np.zeros((order, order, N)), np.zeros((order, order, N))
    Xhat, Xbar = np.zeros((order, N)), np.zeros((order, N))
    I = np.eye(order)
    # Kalman filter; the priors (Xbar, Pbar) and posteriors (Xhat, Phat) are stored for the
    # smoother.
    for i in range(N):
        Pbar[:, :, i], Xbar[:, i] = Pminus, Xminus
        # Regressor of the past order samples (zero-padded at the start).
        past = -d[max(i - order, 0):i][::-1]
        H = np.concatenate([past, np.zeros(order - len(past))])
        inov = d[i] - H @ Xminus  # prediction of the zero-mean sample
        # Gain and Joseph-form covariance update; dividing by alpha inflates the covariance
        # (forgetting factor).
        K = Pminus @ H / (H @ Pminus @ H + alpha * R)
        IKH = I - np.outer(K, H)
        Pplus = (IKH @ Pminus @ IKH.T + np.outer(K, K) * R) / alpha
        Xplus = Xminus + K * inov
        Xminus = Xplus
        Pminus = Pplus + Q
        Phat[:, :, i], Xhat[:, i] = Pplus, Xplus
    # Rauch-Tung-Striebel smoother (backward pass).
    X = np.zeros_like(Xhat)
    X[:, -1] = Xhat[:, -1]
    for k in range(N - 2, -1, -1):
        S = np.linalg.solve(Pbar[:, :, k + 1].T, Phat[:, :, k].T).T
        X[:, k] = Xhat[:, k] + S @ (X[:, k + 1] - Xbar[:, k + 1])
    return Xhat.copy(), X
