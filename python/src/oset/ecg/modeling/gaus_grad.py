"""
gaus_grad - Gradient of a sum of Gaussian kernels with respect to their parameters.

Revision History:
    2021: First release (MATLAB GausGrad).
    2026: Renamed to gaus_grad; Python port.
    2026: A 3 x K parameter matrix is read column-wise, as MATLAB p(:) (it was read row-wise).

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

from oset.ecg.modeling.gaus_val import gaus_val


def gaus_grad(t, p):
    """Gradient of ``gaus_val(t, p)`` with respect to the Gaussian parameters.

    For the model g(t) = sum_k a_k * exp(-(t - c_k)**2 / (2 * b_k**2)) of gaus_val, returns the
    analytic partial derivatives at every time sample,

        dg/da_k = exp(-(t - c_k)**2 / (2 * b_k**2)),
        dg/db_k = a_k * (t - c_k)**2 / b_k**3 * exp(-(t - c_k)**2 / (2 * b_k**2)),
        dg/dc_k = a_k * (t - c_k) / b_k**2 * exp(-(t - c_k)**2 / (2 * b_k**2)).

    Its transpose is the Jacobian of the model used by the least-squares fit of gaus_fit; it
    also gives the Fisher information of the parameters in additive white Gaussian noise
    (Cramer-Rao bounds, see the reference).

    Parameters
    ----------
    t : array_like
        Time samples (vector, any orientation; any time unit, the same as the widths and centers in p).
    p : array_like
        Kernel parameters (amplitudes (any unit), widths and centers (units of t)) as the flat
        vector ``[a1, b1, c1, a2, b2, c2, ...]`` (length 3*K) or a
        3 x K matrix (one kernel per column, read column-wise).

    Returns
    -------
    gr : ndarray
        ``len(p) x len(t)`` matrix; row i is the derivative of the model at each time sample
        with respect to ``p[i]`` (units of the model per unit of ``p[i]``).

    References
    ----------
    D. Fattahi and R. Sameni, "Cramer-Rao lower bounds of model-based electrocardiogram
    parameter estimation," IEEE Transactions on Signal Processing, vol. 70, pp. 3181-3192, 2022.
    """
    t = np.asarray(t, dtype=float).ravel()
    p = np.asarray(p, dtype=float)
    p = p.T.ravel() if p.ndim == 2 else p.ravel()  # a 3 x K matrix is read column-wise, as MATLAB p(:)
    gr = np.zeros((len(p), len(t)))
    # Derivatives with respect to the amplitude, width and center of each kernel
    for i in range(0, len(p), 3):
        g = gaus_val(t, p[i:i + 3])
        gr[i] = gaus_val(t, [1, p[i + 1], p[i + 2]])  # unit-amplitude kernel
        gr[i + 1] = ((t - p[i + 2]) ** 2) / (p[i + 1] ** 3) * g
        gr[i + 2] = ((t - p[i + 2]) / (p[i + 1] ** 2)) * g
    return gr
