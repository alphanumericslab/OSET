"""
gaus_val - Values of a sum of Gaussian kernels at given time samples.

Revision History:
    2021: First release (MATLAB GausVal).
    2026: Renamed to gaus_val; Python port.
    2026 (v5.1.0): A flat parameter vector given as a 2-D row or column (1 x 3K or 3K x 1) is read
        as [a1, b1, c1, a2, ...], as in MATLAB (a column returned the first kernel only, without
        an error, and a row raised IndexError).

Authors:
    Davood Fattahi, 2021
    Reza Sameni, 2026: Python port

Reference:
    D. Fattahi and R. Sameni, "Cramer-Rao lower bounds of model-based electrocardiogram
    parameter estimation," IEEE Transactions on Signal Processing, vol. 70, pp. 3181-3192, 2022,
    doi:10.1109/TSP.2022.3182113.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def gaus_val(t, p):
    """Values of a sum of Gaussian kernels at given time samples.

    Evaluates the sum-of-Gaussians model used for ECG beats and waves,

        g(t) = sum_k a_k * exp(-(t - c_k)**2 / (2 * b_k**2)),

    where a_k, b_k and c_k are the amplitude, width (standard deviation) and center of kernel k.
    Each ECG wave (P, Q, R, S, T) is typically described by one or two kernels. The time axis t
    and the widths and centers share the same unit (seconds, samples or phase radians, as chosen
    by the caller). This is the model fitted by gaus_fit; its gradient with respect to the
    parameters is given by gaus_grad.

    Parameters
    ----------
    t : array_like
        Time samples (vector, any orientation; any time unit, the same as the widths and centers in p).
    p : array_like
        Kernel parameters, either a 3 x K matrix with one kernel per column (rows: amplitude a
        (any unit), width b and center c (units of t)) or the flat vector ``[a1, b1, c1, a2, b2, c2, ...]`` of length 3*K
        (1-D, or a 2-D row or column).

    Returns
    -------
    g : ndarray
        Model values at the time samples, 1-D array of length ``len(t)`` (units of the amplitudes a).

    Notes
    -----
    - All K kernels are summed; a matrix ``p`` is not evaluated as separate models.
    - A zero width gives NaN (0/0) at the kernel center and 0 elsewhere.

    References
    ----------
    D. Fattahi and R. Sameni, "Cramer-Rao lower bounds of model-based electrocardiogram
    parameter estimation," IEEE Transactions on Signal Processing, vol. 70, pp. 3181-3192, 2022.

    Examples
    --------
    P, QRS and T waves of a synthetic beat sampled at 500 Hz (t in s):

    >>> import numpy as np
    >>> t = np.arange(400) / 500
    >>> p = np.array([[0.1, 0.02, 0.20], [1.0, 0.01, 0.35], [0.3, 0.04, 0.60]]).T
    >>> g = gaus_val(t, p)
    """
    t = np.asarray(t, dtype=float).ravel()
    p = np.asarray(p, dtype=float)
    # A flat parameter vector (1-D, or a 2-D row or column) holds the kernels as consecutive
    # [a, b, c] triplets; a 3 x 1 column is one kernel either way
    if p.ndim == 1 or (p.ndim == 2 and 1 in p.shape and p.shape != (3, 1)):
        p = p.reshape(-1, 3).T
    # Evaluate every kernel (one column per kernel) and sum them
    return np.sum(p[0] * np.exp(-((t[:, None] - p[2]) ** 2) / (2 * p[1] ** 2)), axis=1)
