"""
sqi_rank_non_gaussianity - Channel ranking by non-Gaussianity: a negentropy approximation.

Revision History:
    2020: First release
    2026: Renamed from SQI3; the help text described the spectral energy ratio of
          sqi_rank_spectral_energy
    2026: Python port (Reza Sameni; 0-based channel numbers)
    2026: Every channel is standardized (zero mean, unit variance) before the index, by default,
          so that the index and the ranking do not depend on the amplitude unit or the scale of x
          (they did); optional standardize, False for the former behaviour (x used as given)

Authors:
    Fahimeh Jamshidian Tehrani, 2020
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def sqi_rank_non_gaussianity(x, standardize=True):
    """Channel ranking by non-Gaussianity: a negentropy approximation.

    The index of each channel is Hyvarinen's negentropy approximation
    J = k1 mean(x exp(-x^2/2))^2 + k2 (mean(exp(-x^2/2)) - sqrt(1/2))^2,
    k1 = 36/(8 sqrt(3) - 9), k2 = 24/(16 sqrt(3) - 27) (eq. 5.48 of the reference; the 'Jb' method
    of sqi_negentropy). It is zero for Gaussian data and grows with the non-Gaussianity of the
    amplitude distribution; a source carrying the (fetal) ECG, with its sparse QRS complexes, is
    far from Gaussian, while noise sources are close to Gaussian. Channels are ranked by
    decreasing index (best first). The approximation assumes zero-mean, unit-variance channels, so
    by default every channel is standardized first (its mean removed and divided by its standard
    deviation): the index and the ranking then do not depend on the amplitude unit, the scale or
    the offset of each channel.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples), in any amplitude unit; a 1-D array is one
        channel.
    standardize : bool, optional
        True (default) standardizes every channel to zero mean and unit variance (std with the
        N - 1 normalization) before the index; a constant channel (zero standard deviation) gets
        the index 0. False uses x as given (the behaviour before 2026, for zero-mean,
        unit-variance channels such as the normalized components of an ICA; otherwise the index
        changes with the scale of x).

    Returns
    -------
    values : ndarray
        Index values (dimensionless) of the channels, sorted (best first).
    ranking : ndarray of int
        0-based channel numbers in the same order.

    References
    ----------
    A. Hyvarinen, J. Karhunen, and E. Oja, Independent Component Analysis.
    Wiley-Interscience, 2001, Chapter 5.
    """
    if isinstance(standardize, str) or np.ndim(standardize) != 0 or standardize not in (True, False):
        raise ValueError("standardize must be True or False")
    x = np.atleast_2d(np.asarray(x, dtype=float))
    flat = np.zeros(x.shape[0], dtype=bool)
    if standardize:
        # Zero mean and unit variance per channel: the approximation assumes them
        sd = np.std(x, axis=1, ddof=1, keepdims=True)
        flat = sd[:, 0] == 0
        sd[sd == 0] = 1.0
        x = (x - np.mean(x, axis=1, keepdims=True)) / sd
    k1 = 36 / (8 * np.sqrt(3) - 9)
    k2 = 24 / (16 * np.sqrt(3) - 27)
    # Negentropy approximation of each channel (both terms are nonnegative)
    g = np.exp(-x ** 2 / 2)
    ind = np.abs(k1 * np.mean(x * g, axis=1) ** 2 + k2 * (np.mean(g, axis=1) - np.sqrt(2) / 2) ** 2)
    ind[flat] = 0.0  # a constant channel carries no information
    # Decreasing index; ties keep the channel order, as MATLAB sort
    ranking = np.argsort(-ind, kind="stable")
    return ind[ranking], ranking
