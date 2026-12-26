"""
notch_filter_cls - Constrained least squares (regularized) notch filter for powerline interference.

Revision History:
    2024: First release.
    2026: Python port (unified with the 2024 Python version); the diagnostic SVD of H and the
        per-sample filter response plot (commented out in MATLAB) are options, off by default.
    2026 (v5.1.0): A column vector (N, 1) is one channel, processed along its length and
        returned as a column (it raised a dimension error).

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.linalg import solve, toeplitz


def notch_filter_cls(x, ff, gamma, return_svd=False, plot_response=False):
    """Constrained least squares (regularized) notch filter for powerline interference.

    A sinusoid s_k of normalized frequency ff satisfies the second-order oscillator equation::

        s_{k+1} - 2 cos(2 pi ff) s_k + s_{k-1} = 0.

    The recorded signal is modeled as x_k = s_k + n_k, with s_k the powerline interference and
    n_k the signal of interest. Per channel, the interference is estimated as the record S that
    stays close to the data while satisfying the oscillator equation as closely as gamma
    demands::

        S_opt = argmin_S ( gamma ||H S||^2 + ||X - S||^2 ) = (I + gamma H' H)^-1 X,

    where H is the (N-2) x N Toeplitz matrix of the oscillator equation (rows
    [1, -2 cos(2 pi ff), 1]), X the samples x_k and S the samples s_k. The output is
    y = x - S_opt. Away from the record edges this is a zero-phase notch filter with frequency
    response::

        G(f) = 4 gamma (cos(2 pi f) - cos(2 pi ff))^2 / (1 + 4 gamma (cos(2 pi f) - cos(2 pi ff))^2),

    which is zero at ff and 1/2 (-6 dB) where |cos(2 pi f) - cos(2 pi ff)| = 1/(2 sqrt(gamma)): a
    larger gamma enforces the oscillator model more and gives a narrower notch. Near the edges
    the solution adapts to the shorter data support (the filter is time varying), with no
    startup transient. This is the batch (least squares) counterpart of the Kalman notch filter
    of the references.

    Parameters
    ----------
    x : array_like
        Input signal, a vector or a matrix (channels x samples); N >= 3 samples. A vector in any
        orientation (1-D, 1 x N or N x 1) is one channel, and the output has the shape of the
        input. Any amplitude unit.
    ff : float
        Powerline (mains) frequency divided by the sampling frequency.
    gamma : float
        Regularization factor (positive, dimensionless), the weight of the oscillator constraint; it sets the
        notch width (see above).
    return_svd : bool, optional
        Also return the SVD of the oscillator matrix H ((N - 2) x N), as the MATLAB block
        commented out (``[U, S, V] = svd(H); s = diag(S'*S)``). Default False (an N x N SVD is
        slow for long signals).
    plot_response : bool, optional
        Plot the time-varying impulse response of the filter at every sample: the rows of
        (I + gamma*H'*H)^-1, each circularly shifted to the center (the MATLAB block commented
        out). Default False (an N x N inverse).

    Returns
    -------
    y : ndarray
        Denoised signal after powerline cancellation, same shape as ``x``. Units of x.
    U, S, V, s : ndarray
        With ``return_svd``: ``H = U @ S @ V.T`` (U (N - 2) x (N - 2), S (N - 2) x N, V N x N)
        and ``s = diag(S.T @ S)`` (the squared singular values, then two zeros).

    Notes
    -----
    Due to the N x N linear system solved, this method is only computationally efficient for
    relatively short signals. Consider using the Kalman notch filters in OSET or a conventional
    IIR notch filter for long records.

    References
    ----------
    R. Sameni, "A linear Kalman notch filter for power-line interference cancellation," in Proc.
    16th CSI International Symposium on Artificial Intelligence and Signal Processing (AISP
    2012), IEEE, 2012. https://doi.org/10.1109/aisp.2012.6313817

    R. Sameni, "Online filtering using piecewise smoothness priors: Application to normal and
    abnormal electrocardiogram denoising," Signal Processing, vol. 133, pp. 52-63, 2017.
    https://doi.org/10.1016/j.sigpro.2016.10.019

    Examples
    --------
    Remove 50 Hz interference from a 10 s ECG segment sampled at fs = 500 Hz:

    >>> y = notch_filter_cls(ecg, 50 / 500, 1e4)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    x2 = x.T if x.ndim == 2 and x.shape[1] == 1 else np.atleast_2d(x)
    N = x2.shape[1]
    # Oscillator equation in Toeplitz form: (H s)_k = s_k - 2 cos(2 pi ff) s_{k+1} + s_{k+2}
    H = toeplitz(np.concatenate([[1.0], np.zeros(N - 3)]),
                 np.concatenate([[1.0, -2 * np.cos(2 * np.pi * ff), 1.0], np.zeros(N - 3)]))
    # Interference estimate (I + gamma H'H)^-1 x per channel (A is symmetric positive definite),
    # subtracted from the data
    A = np.eye(N) + gamma * (H.T @ H)
    y = x2 - solve(A, x2.T, assume_a="pos").T
    y = y.reshape(x.shape)

    if plot_response:  # diagnostic: the per-sample time-varying filter response, centered
        import matplotlib.pyplot as plt

        Ainv = np.linalg.inv(A)
        B = np.array([np.roll(Ainv[k], N // 2 - (k + 1)) for k in range(N)])
        plt.figure()
        plt.plot(B.T)
        plt.grid(True)

    if return_svd:  # diagnostic: SVD of H; s are the eigenvalues of H'H
        U, sv, Vt = np.linalg.svd(H)
        S = np.zeros(H.shape)
        S[:len(sv), :len(sv)] = np.diag(sv)
        s = np.concatenate([sv ** 2, np.zeros(N - len(sv))])
        return y, U, S, Vt.T, s
    return y
