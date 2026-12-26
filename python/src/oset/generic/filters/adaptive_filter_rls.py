"""
adaptive_filter_rls - Exponentially weighted recursive least squares (RLS) adaptive FIR filter.

Revision History:
    2020: First release
    2023: Renamed from deprecated version RLS()
    2026: Renamed from rls (purpose-based names; the MATLAB name rls remains as a deprecated
        wrapper)
    2026: Recursion start fixed as in MATLAB (the filter starts from w = 0 and P = I/delta at
        the first full regressor; p >= 1). Docstring: the outputs described as they are (y the
        a priori error, e the filter output)
    2026: Python version rewritten from the MATLAB code.
    2026 (v5.1.0): No change here: the MATLAB version returns P with T slices for a record
        shorter than p - 1 samples, as here (it returned p - 1 slices).

Authors:
    Reza Sameni, 2006-2026

References:
    S. Haykin, Adaptive Filter Theory, 3rd ed., Prentice Hall, 1996, Chapter 13 (recursive
    least squares).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def adaptive_filter_rls(x, d, p, lambda_, delta):
    """Exponentially weighted recursive least squares (RLS) adaptive FIR filter.

    Adapts the p weights w of an FIR filter so that its output w @ u[n], with
    u[n] = [x[n], x[n-1], ..., x[n-p+1]], tracks the desired signal d[n] in the least squares
    sense, with the past errors weighted by lambda_**(n-i) (an effective memory of about
    1/(1 - lambda_) samples). Typical uses are system identification and adaptive noise
    cancellation, e.g. removing from a biosignal d the part that is linearly predictable from a
    reference channel x (power-line or maternal ECG references).

    At each sample, with gamma = 1/lambda_ (Haykin, Ch. 13)::

        k[n]  = gamma P[n-1] u[n] / (1 + gamma u[n]' P[n-1] u[n])   (gain)
        xi[n] = d[n] - w[n-1] @ u[n]                                (a priori error)
        w[n]  = w[n-1] + k[n] xi[n]
        P[n]  = gamma P[n-1] - gamma k[n] u[n]' P[n-1]

    P[n] is the inverse of the exponentially weighted input correlation matrix. RLS is a Kalman
    filter of the weight vector (state transition lambda_**(-1/2), no process noise, unit
    measurement noise variance), so P is also the weight-error covariance of that model. The
    recursion starts at the first full regressor (n = p - 1, 0-based) from w = 0 and
    P = I/delta: a small delta (a weak prior) gives fast initial convergence.

    Parameters
    ----------
    x : array_like
        Input (reference) signal, vector of length T (any amplitude unit).
    d : array_like
        Desired signal, vector of length T (any amplitude unit).
    p : int
        Filter order (number of taps), p >= 1.
    lambda_ : float
        Forgetting factor (dimensionless), 0 < lambda_ <= 1 (1: growing window, no forgetting).
    delta : float
        Regularization factor of the initial matrix P = I/delta, delta > 0 (units of x^2).

    Returns
    -------
    y : ndarray
        A priori estimation error xi[n] = d[n] - w[n-1] @ u[n], shape (T,) (units of d; zero for the first
        p - 1 samples).
    e : ndarray
        Filter output d - y = w[n-1] @ u[n], the a priori estimate of the desired signal d,
        shape (T,) (units of d; equal to d for the first p - 1 samples).
    P : ndarray
        Inverse correlation matrices (weight-error covariances), p x p x T (units of 1/x^2); the first p - 1
        slices hold the initial I/delta.

    Raises
    ------
    ValueError
        If p < 1.

    Notes
    -----
    The output names are those of the MATLAB function: y is the error of the filter (xi(n) in
    the reference) and e its output (the estimate of d), not the reverse. In noise
    cancellation, y is the cleaned signal.

    References
    ----------
    S. Haykin, Adaptive Filter Theory, 3rd ed., Prentice Hall, 1996, Chapter 13.

    Examples
    --------
    Identify a 3-tap FIR system from its noisy output:

    >>> import numpy as np
    >>> from scipy.signal import lfilter
    >>> rng = np.random.default_rng(0)
    >>> x = rng.standard_normal(2000)
    >>> d = lfilter([0.5, -0.3, 0.2], 1, x) + 0.01 * rng.standard_normal(2000)
    >>> y, e, P = adaptive_filter_rls(x, d, 3, 0.999, 1e-2)
    """
    if p < 1:
        raise ValueError("Filter order p must be >= 1")
    x = np.asarray(x, dtype=float).ravel()
    d = np.asarray(d, dtype=float).ravel()
    T = x.size
    P = np.zeros((p, p, T))  # inverse correlation matrices
    K = np.zeros((p, T))  # gains
    w = np.zeros((p, T))  # filter weights
    y = np.zeros(T)  # a priori errors

    # Exponentially weighted RLS from w = 0 and P = I/delta at the first full regressor; the
    # previous weights and matrix are carried in w_prev, P_prev.
    gamma = 1 / lambda_
    P_prev = np.eye(p) / delta
    w_prev = np.zeros(p)
    for n in range(p - 1, T):  # first full regressor at sample p - 1 (0-based)
        u = x[n - p + 1:n + 1][::-1]  # regressor [x[n], ..., x[n-p+1]]
        K[:, n] = gamma * (P_prev @ u) / (1 + gamma * (u @ P_prev @ u))  # gain vector
        y[n] = d[n] - w_prev @ u  # a priori estimation error
        w[:, n] = w_prev + K[:, n] * y[n]  # weights corrected along the gain
        # Riccati update of the inverse correlation matrix
        P[:, :, n] = gamma * P_prev - gamma * np.outer(K[:, n], u) @ P_prev
        P_prev = P[:, :, n]
        w_prev = w[:, n]
    # Samples before the first full regressor keep the initial matrix
    P[:, :, :p - 1] = (np.eye(p) / delta)[:, :, None]

    e = d - y  # filter output (the a priori estimate of d)
    return y, e, P
