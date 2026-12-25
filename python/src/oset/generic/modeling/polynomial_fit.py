"""
polynomial_fit - Polynomial fit over a signal segment using least squares or
pseudo-inversion.

Revision History:
    2011: First release
    2023: Documented, extended to LS and renamed from deprecated version PolyFit()
    2026: Python version rewritten from the MATLAB code (N+1 coefficients for order N).

Authors:
    Reza Sameni, 2011-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def polynomial_fit(x, fs, N, method=None):
    """Least-squares polynomial fit over a signal segment.

    Fits the polynomial y(t) = p[0] + p[1] t + ... + p[N] t^N, with t in seconds from the first
    sample (t = arange(L) / fs), to the L samples of x in the least-squares sense. With the
    (N+1) x L matrix T of the powers of t, the coefficients solve the normal equations
    (T T') p = T x, either directly ('LS') or with the pseudo-inverse of T T' ('PINV', which also
    gives the minimum-norm solution when T T' is singular, e.g., for fewer samples than
    coefficients). Typical uses are the removal of a slow baseline trend or the smoothing of a
    short segment of an ECG or other biosignal.

    Parameters
    ----------
    x : array_like
        The (noisy) input signal, vector of length L (any orientation; any amplitude unit).
    fs : float
        Sampling frequency (Hz).
    N : int
        Polynomial order (>= 0; N = 0 fits the mean).
    method : {'LS', 'PINV'}, optional
        Least squares or pseudo-inverse solution. Default is ``'LS'``.

    Returns
    -------
    y : ndarray
        Fitted polynomial evaluated at the signal samples (length L; units of x).
    p : ndarray
        Polynomial coefficients (N+1), in increasing order of power (of time in seconds); p[k] is in
        units of x per s^k.

    Raises
    ------
    ValueError
        If N < 0 or the method is unknown.
    numpy.linalg.LinAlgError
        With 'LS' if T T' is exactly singular (MATLAB warns and returns an inaccurate solution).

    Notes
    -----
    The normal equations square the condition number of T; for high orders or long segments
    (large t) the system becomes ill-conditioned, in which case 'PINV' is the safer choice.

    Examples
    --------
    Fit a quadratic baseline trend to a 10 s noisy segment sampled at 250 Hz:

    >>> fs = 250
    >>> t = np.arange(10 * fs) / fs
    >>> x = 0.2 + 0.05 * t - 0.01 * t**2 + 0.1 * np.random.randn(t.size)
    >>> y, p = polynomial_fit(x, fs, 2)  # p is close to [0.2, 0.05, -0.01]
    """
    x = np.asarray(x, dtype=float).ravel()  # the segment as a vector

    if N < 0:
        raise ValueError("polynomial order must be >= 0")

    method = method or "LS"
    if method not in ("LS", "PINV"):
        raise ValueError("Unknown method")

    # Time axis in seconds and the normal equations (T T') p = T x of the least-squares fit.
    L = x.size
    t = np.arange(L) / fs

    T = np.zeros((N + 1, L))
    for i in range(N + 1):
        T[i, :] = t**i  # row i: t^i
    TX = T @ x
    TT = T @ T.T

    if method == "LS":
        p = np.linalg.solve(TT, TX)
    else:  # 'PINV': minimum-norm solution if T T' is singular
        p = np.linalg.pinv(TT) @ TX

    y = p @ T  # fitted polynomial at the sample times
    return y, p
