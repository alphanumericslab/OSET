"""
smoothness_prior_filter_tikhonov - Smoothing by Tikhonov regularization with a smoothness prior
(offline, zero-phase).

Revision History:
    2020: First release
    2023: Renamed from deprecated version TikhonovRegularization
    2026: Renamed from tikhonov_regularization (purpose-based names); tikhonov_regularization
        remains as a deprecated alias (oset.generic)
    2026: Sparse (banded) system matrix, vector or matrix input
    2026: A column vector (N x 1) is one channel, returned as a column, as in MATLAB
    2026: Python version rewritten from the MATLAB code.
    2026-12-24: The Python alias tikhonov_regularization and the module path
        oset.generic.lp_filter.tikhonov_regularization removed (OSET v5 is the first Python
        release); tikhonov_regularization remains a deprecated MATLAB wrapper

Authors:
    Reza Sameni, 2020-2026

References:
    R. Sameni, "Online filtering using piecewise smoothness priors: Application to normal and
    abnormal electrocardiogram denoising", Signal Processing, vol. 133, pp. 52-63, 2017,
    doi:10.1016/j.sigpro.2016.10.019.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu


def smoothness_prior_filter_tikhonov(x, diff_order_or_filter_coefs, lambda_):
    """Smoothing by Tikhonov regularization with a smoothness prior (offline, zero-phase).

    Each channel x is replaced by the signal y that solves the regularized least squares
    problem::

        y_opt = argmin_y ||x - y||^2 + lambda_ ||D y||^2,

    whose solution is y_opt = (I + lambda_ D' D)^(-1) x, where D is the (N - L + 1) x N
    Toeplitz matrix that applies the filter h of length L to y (the N - L + 1 outputs that need
    no padding). With a scalar order d, h is the d-th order difference (d = 2: h = [1, -2, 1],
    penalizing the curvature of y), so large lambda_ gives smooth outputs and lambda_ = 0 returns
    x. Away from the ends, the smoother acts as a zero-phase lowpass filter of frequency response
    1/(1 + lambda_ |H(f)|^2); for the d-th difference |H(f)|^2 = (2 sin(pi f))^(2d), so the gain
    is 1/2 (-6 dB) at the frequency fc (normalized by the sampling frequency) where
    lambda_ (2 sin(pi fc))^(2d) = 1. Unlike a recursive filter, the solution handles the record
    ends without transients. Typical uses are baseline wander estimation of ECG (large lambda_)
    and the smoothing of spectra or trends. D' D is banded, so the system is solved as a sparse
    banded system, in O(N) time and memory.

    Parameters
    ----------
    x : array_like
        Input signal, channels x samples, or a vector (1-D, row or column) for a single
        channel, smoothed along the samples. Any amplitude unit.
    diff_order_or_filter_coefs : int or array_like
        Difference order d (scalar, e.g. 2) or the coefficients h of the smoothness filter
        (vector).
    lambda_ : float
        Regularization (penalty) factor, lambda_ >= 0 (dimensionless for a difference order).

    Returns
    -------
    y : ndarray
        Smoothed signal, the shape of ``x``. Units of x.

    References
    ----------
    R. Sameni, "Online filtering using piecewise smoothness priors: Application to normal and
    abnormal electrocardiogram denoising", Signal Processing, vol. 133, pp. 52-63, 2017,
    doi:10.1016/j.sigpro.2016.10.019.

    Examples
    --------
    ECG baseline wander estimate (fs = 500 Hz) and its removal; lambda_ = 1e9 puts the
    half-gain frequency near 0.45 Hz for d = 2:

    >>> bl = smoothness_prior_filter_tikhonov(ecg, 2, 1e9)  # doctest: +SKIP
    >>> ecg_bc = ecg - bl  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)

    # Smoothness filter: the d-th difference of a unit impulse (e.g. [1, -2, 1] for d = 2), or the
    # given coefficients
    if np.ndim(diff_order_or_filter_coefs) == 0:
        d = int(diff_order_or_filter_coefs)
        h = np.diff(np.concatenate([np.zeros(d), [1.0], np.zeros(d)]), d)
    else:
        h = np.asarray(diff_order_or_filter_coefs, dtype=float).ravel()

    is_column = x.ndim == 2 and x.shape[1] == 1 and x.shape[0] > 1  # one channel, returned as a column
    xm = x.T if is_column else np.atleast_2d(x)

    L = len(h)
    N = xm.shape[1]
    # h applied to each full window: banded Toeplitz, (N-L+1) x N
    D = sparse.diags([np.full(N - L + 1, h[i]) for i in range(L)], offsets=list(range(L)),
                     shape=(N - L + 1, N), format="csc")
    F = (lambda_ * (D.T @ D) + sparse.identity(N, format="csc")).tocsc()  # I + lambda*D'*D, sparse and banded

    # Each row y = x*F^(-1) (MATLAB x / F): F' y' = x', by a sparse LU factorization
    y = splu(F.T.tocsc()).solve(xm.T).T
    if is_column:
        return y.T
    return y.reshape(x.shape)
