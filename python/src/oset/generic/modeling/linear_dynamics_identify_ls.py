"""
linear_dynamics_identify_ls - Time-varying linear dynamics of a multichannel signal, fitted by
least squares in a sliding window.

Revision History:
    2026 (v5.1.0): First version.

Authors:
    Reza Sameni, 2022-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np


def _sort_modes(lam, tol):
    """Eigenvalues by decreasing magnitude; among equal magnitudes (conjugate pairs), by decreasing angle."""
    lam = lam[np.argsort(-np.abs(lam), kind="stable")]
    mag = np.abs(lam)
    start = 0
    for k in range(1, lam.size + 1):
        # A group of equal magnitudes ends where the magnitude drops by more than the tolerance
        if k == lam.size or mag[start] - mag[k] > tol * mag[start]:
            group = lam[start:k]
            lam[start:k] = group[np.argsort(-np.angle(group), kind="stable")]
            start = k
    return lam


def linear_dynamics_identify_ls(x, wlen, step=1):
    """Time-varying linear dynamics of a multichannel signal, by least squares in a sliding window.

    The signal is modeled as a first-order vector autoregressive process with slowly varying
    coefficients,

        x[n + 1] = A[n] x[n] + w[n].

    In every window of wlen consecutive pairs (x[n], x[n + 1]), A is the matrix that maps each
    sample to the next one with the least squared error, and Q is the covariance of what this
    prediction leaves unexplained. The eigenvalues of A describe the local modes: an eigenvalue
    r exp(1j a) is a mode that oscillates at a fs / (2 pi) Hz (fs: the sampling frequency in
    Hz) and whose amplitude is multiplied by r at each sample (r < 1: decaying; r > 1:
    growing). This is the dynamic mode decomposition of the window.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any units), zero-mean (the model has no
        constant term). A vector (1-D, row or column) is one channel.
    wlen : int
        Number of sample pairs per window (samples), more than the number of channels and less
        than the number of samples.
    step : int, optional
        Shift between consecutive windows (samples), >= 1. Default 1.

    Returns
    -------
    A : ndarray
        Transition matrices (channels x channels x windows; unitless when the channels share
        their units).
    eigenvalues : ndarray of complex
        Eigenvalues of each A (channels x windows; unitless), by decreasing magnitude; the
        eigenvalue of positive angle comes first in a complex conjugate pair.
    Q : ndarray
        Covariance of the residual w (channels x channels x windows; squared units of x):
        E E' / (wlen - channels), with E the residuals of the window.
    last : ndarray of int
        Index of the last sample of each window (0-based; the window holds the samples
        last - wlen to last).

    Raises
    ------
    ValueError
        If wlen is not an integer between the number of channels and the number of samples
        (both excluded), or step is not a positive integer.

    Notes
    -----
    The least-squares solution is A = X1 pinv(X0), with X0 and X1 the samples of the window
    and their successors: the minimum-norm solution when the window does not excite all the
    channels (rank-deficient X0).

    Eigenvalues whose magnitudes differ by less than 1e-9 (relative) are taken as equal for the
    ordering, so that the two members of a conjugate pair always come in the same order.

    The MATLAB linear_dynamics_identify_ls gives the same results (with 1-based ``last``).

    Examples
    --------
    A decaying rotation at 0.2 rad/sample, recovered from its free response:

    >>> import numpy as np
    >>> A0 = 0.99 * np.array([[np.cos(0.2), -np.sin(0.2)], [np.sin(0.2), np.cos(0.2)]])
    >>> x = np.zeros((2, 300)); x[:, 0] = 1
    >>> for k in range(299):
    ...     x[:, k + 1] = A0 @ x[:, k]
    >>> A, eigenvalues, Q, last = linear_dynamics_identify_ls(x, 20, 5)
    >>> bool(np.allclose(A[:, :, 0], A0)), round(float(np.angle(eigenvalues[0, 0])), 6)
    (True, 0.2)
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    if x.shape[1] == 1 and x.shape[0] > 1:
        x = x.T  # a column vector is one channel
    n, t = x.shape

    def is_integer(v):
        return isinstance(v, (numbers.Integral, numbers.Real)) and not isinstance(v, bool) and v == np.round(v)

    if not is_integer(wlen) or not n < wlen < t:
        raise ValueError(f"wlen must be an integer larger than the number of channels ({n}) and smaller than "
                         f"the number of samples ({t}).")
    if not is_integer(step) or step < 1:
        raise ValueError("step must be a positive integer.")
    wlen, step = int(wlen), int(step)
    last = np.arange(wlen, t, step)
    A = np.zeros((n, n, last.size))
    Q = np.zeros((n, n, last.size))
    eigenvalues = np.zeros((n, last.size), dtype=complex)
    for i, k in enumerate(last):
        # Each sample of the window against the previous one
        now = x[:, k - wlen + 1:k + 1]
        prev = x[:, k - wlen:k]
        Ai = now @ np.linalg.pinv(prev)
        A[:, :, i] = Ai

        # What the linear prediction does not explain (n coefficients fitted per channel)
        e = now - Ai @ prev
        Q[:, :, i] = e @ e.T / (wlen - n)

        # Modes, from the slowest decay to the fastest
        eigenvalues[:, i] = _sort_modes(np.linalg.eigvals(Ai), 1e-9)
    return A, eigenvalues, Q, last
