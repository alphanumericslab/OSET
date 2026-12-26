"""
instantaneous_correlation - Symmetric instantaneous (local) autocorrelation of a signal at
given lags.

Revision History:
    2010: First release
    2026: Renamed from InstCorr; Python implementation

Authors:
    Reza Sameni, 2010-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround


def instantaneous_correlation(x, tau):
    """Symmetric instantaneous (local) autocorrelation of a signal at given lags.

    For every sample ``t`` and every lag ``tau[i]``, returns the product::

        r[t, i] = x[t - k_i] * x[t + k_i],   k_i = round(tau[i] / 2)

    i.e. the instantaneous autocorrelation centered on ``t``, which is the kernel of the
    Wigner-Ville distribution (its Fourier transform over the lag gives the
    time-frequency distribution). Unlike the ordinary autocorrelation it is not averaged
    over time, so it follows the local correlation structure of non-stationary
    biosignals; averaging ``r`` over time or over beats gives a smoothed local
    autocorrelation (e.g. of the fetal ECG in abdominal recordings).

    Parameters
    ----------
    x : array_like
        Input signal (real vector, any orientation; any amplitude unit).
    tau : array_like
        Lags (samples); each half-lag ``tau[i] / 2`` is rounded to an integer (halves
        away from zero, as MATLAB ``round``).

    Returns
    -------
    r : ndarray
        ``N x len(tau)`` matrix of instantaneous correlations (``N = len(x)``); column
        ``i`` corresponds to ``tau[i]``; units of x^2 (r = x(n + tau/2) x(n - tau/2)).

    Notes
    -----
    The effective lag between the two samples is ``2 * round(tau[i] / 2)``: it equals
    ``tau[i]`` for even lags; odd lags are rounded to an even lag (e.g. ``tau = 1`` and
    ``3`` use the sample pairs ``(t-1, t+1)`` and ``(t-2, t+2)``), and ``tau[i]`` and
    ``-tau[i]`` give the same column.

    Samples beyond the signal are taken as zero, so the first and last
    ``|round(tau[i] / 2)|`` rows of column ``i`` are zero.

    The function is intended for real signals: the input is cast to float (the imaginary
    part of a complex ``x`` is dropped, whereas MATLAB conjugates both factors).
    """
    x = np.asarray(x, dtype=float).ravel()
    tau = np.atleast_1d(np.asarray(tau, dtype=float))
    n = len(x)
    # Zero padding by the largest half-lag, so that every shifted index stays inside xx
    m = int(np.ceil(np.max(np.abs(tau)) / 2))
    xx = np.concatenate([np.zeros(m), x, np.zeros(m)])
    t = np.arange(n)
    r = np.zeros((n, len(tau)))
    for i, ti in enumerate(tau):
        # Symmetric pair (t - h, t + h) centered on t; + m maps to the padded signal
        h = int(mround(ti / 2))
        r[:, i] = xx[t - h + m] * xx[t + h + m]
    return r
