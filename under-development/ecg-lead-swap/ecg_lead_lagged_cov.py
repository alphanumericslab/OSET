"""
ecg_lead_lagged_cov - Normalized lagged covariance matrices of the leads of an ECG.

Revision History:
    2026 (v5.1.0): First version (under development: see the README of this folder).

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def ecg_lead_lagged_cov(ecg, lags):
    """Normalized lagged covariance matrices of the leads of an ECG.

    For each lag k, the covariance of the leads at the times t and t + k is estimated,
    symmetrized (its symmetric part does not depend on the direction of time) and divided by
    its Frobenius norm, which removes the overall amplitude of the ECG. The matrices describe
    how the leads relate to each other, which depends on the placement of the electrodes much
    more than on the subject: averaged over correctly recorded ECGs, they are the template of
    ecg_lead_swap_correct.

    Parameters
    ----------
    ecg : array_like
        ECG (leads x samples; any units, the same for all the leads). The mean of each lead is
        removed. The template and the records compared with it must be filtered in the same
        way and sampled at the same frequency.
    lags : array_like of int
        Lags (samples), nonnegative and smaller than the number of samples; 0 is the
        covariance matrix. A scalar is one lag.

    Returns
    -------
    stats : ndarray
        Normalized lagged covariances (number of lags x leads x leads; unitless), each of unit
        Frobenius norm (zeros for a lag whose covariance is zero).

    Raises
    ------
    ValueError
        If ecg is not a matrix with at least two samples, or a lag is not a nonnegative
        integer smaller than the number of samples.

    Examples
    --------
    >>> stats = ecg_lead_lagged_cov(ecg, [0, 5, 10])  # doctest: +SKIP
    """
    x = np.asarray(ecg, dtype=float)
    if x.ndim != 2 or x.shape[1] < 2:
        raise ValueError("ecg must be a matrix of leads x samples, with at least two samples.")
    n = x.shape[1]
    lags_f = np.atleast_1d(np.asarray(lags, dtype=float)).ravel()
    if np.any(lags_f != np.round(lags_f)) or np.any(lags_f < 0) or np.any(lags_f >= n):
        raise ValueError(f"The lags must be nonnegative integers smaller than the number of samples ({n}).")
    x = x - x.mean(axis=1, keepdims=True)
    out = np.zeros((lags_f.size, x.shape[0], x.shape[0]))
    for i, k in enumerate(lags_f.astype(int)):
        # Lagged covariance; its symmetric part does not depend on the time direction
        c = x[:, k:] @ x[:, :n - k].T / (n - k)
        c = (c + c.T) / 2

        # Remove the overall ECG amplitude, which differs between subjects
        norm = np.linalg.norm(c)
        if norm > 0:
            out[i] = c / norm
    return out
