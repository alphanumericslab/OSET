"""
Shared helpers of the synthetic ECG and VCG generators (Gaussian mixture parameters, phase
wrapping, kernel sums and their time derivatives).

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mmod


def gmm_params(params):
    """Kernel parameters (alpha, b, theta) as 1-D float arrays.

    params is a dict with keys 'alpha', 'b', 'theta' or the flat vector [alpha, b, theta] of
    length 3L (L kernels), as accepted by ecg_gen_from_phase and gaussian_mixture_model.
    """
    if isinstance(params, dict):
        return (np.asarray(params["alpha"], dtype=float).ravel(),
                np.asarray(params["b"], dtype=float).ravel(),
                np.asarray(params["theta"], dtype=float).ravel())
    params = np.asarray(params, dtype=float).ravel()
    L = len(params) // 3
    return params[:L], params[L:2 * L], params[2 * L:3 * L]


def xyz(d):
    """The 'x', 'y', 'z' entries of a dipole parameter dict as 1-D float arrays (any input orientation)."""
    return {k: np.asarray(d[k], dtype=float).ravel() for k in ("x", "y", "z")}


def wrap(x):
    """Phase wrapped to [-pi, pi): mod(x + pi, 2 pi) - pi, with MATLAB's mod (result sign of 2 pi)."""
    return mmod(x + np.pi, 2 * np.pi) - np.pi


def kernel_sum(alpha, b, dtheta):
    """Gaussian mixture value sum_k alpha_k exp(-dtheta_k^2 / (2 b_k^2)) at one phase sample."""
    return np.sum(alpha * np.exp(-dtheta ** 2 / (2 * b ** 2)))


def kernel_derivative_sum(w, alpha, b, dtheta):
    """Minus the time derivative of the Gaussian mixture at one phase sample.

    For a phase rotating at w rad/s, d/dt sum_k alpha_k exp(-dtheta_k^2 / (2 b_k^2)) =
    -sum_k w alpha_k / b_k^2 dtheta_k exp(-dtheta_k^2 / (2 b_k^2)); this returns the sum, so
    that the forward-Euler update of the state-space generators is x(n+1) = x(n) - dt * sum.
    """
    return np.sum(w * alpha / b ** 2 * dtheta * np.exp(-dtheta ** 2 / (2 * b ** 2)))
