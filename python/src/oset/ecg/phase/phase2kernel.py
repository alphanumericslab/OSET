"""
phase2kernel - Circular kernel representation of a phase time series over uniform phase bins.

Revision History:
    2026: First release

Authors:
    Reza Sameni, 2026 (MATLAB and Python)

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mmod


def phase2kernel(phase, num_bins, sigma):
    """Circular kernel representation of a phase time series over uniform phase bins.

    Represents the phase of each sample (e.g. the cardiac phase from ``phase_calculator``)
    by a column of weights over num_bins uniformly spaced phase bins centered at -pi,
    -pi + 2*pi/num_bins, ..., pi - 2*pi/num_bins. Each weight is a Gaussian function of the
    circular distance between the sample phase and the bin center, so phases near -pi and pi
    are treated as neighbors and every column is centered at the phase of its sample. The
    matrix is a soft (sigma > 0) or hard (sigma = 0) phase-bin assignment, usable to pool
    samples of different beats by phase, e.g. for phase-domain beat averaging or as a
    phase-domain regression basis.

    Parameters
    ----------
    phase : array_like
        Phase values in radians (any orientation), treated as circular with period 2*pi and
        wrapped to [-pi, pi).
    num_bins : int
        Number of uniformly spaced phase bins over [-pi, pi) (positive integer).
    sigma : float
        Standard deviation of the circular Gaussian kernel in radians (nonnegative). If
        sigma = 0, each sample is assigned to its nearest phase bin, giving a binary kernel
        with exactly one nonzero value per column.

    Returns
    -------
    K : ndarray
        num_bins x len(phase) circular kernel matrix (dimensionless weights). Each column
        corresponds to one time sample and is centered at the phase value of that sample.

    Raises
    ------
    ValueError
        If num_bins is not a positive integer or sigma is not a nonnegative scalar.

    Notes
    -----
    For sigma > 0 the kernel is ``K[m, t] = exp(-d(m, t)**2 / (2 sigma**2))``, where
    d(m, t), in [-pi, pi), is the signed circular distance between phase bin m and
    phase[t]. The kernel has a peak value of 1 and is not normalized (neither over bins nor
    over samples); only the nearest 2*pi-image of each phase is used, so it is a close
    approximation of the wrapped Gaussian when sigma is small compared with pi.

    For sigma = 0, K is binary with one nonzero entry per column, at the nearest phase bin
    (ties go to the lower bin).

    Examples
    --------
    Soft assignment of a 500 Hz ECG phase to 100 bins, 0.05 rad wide kernel:

    >>> phase, _ = phase_calculator(peaks)                     # doctest: +SKIP
    >>> K = phase2kernel(phase, 100, 0.05)                     # doctest: +SKIP
    >>> avg_beat = (K @ ecg) / K.sum(axis=1)                   # doctest: +SKIP
    """
    # Check inputs
    if np.size(num_bins) != 1 or num_bins < 1 or num_bins != round(num_bins):
        raise ValueError("num_bins must be a positive integer.")
    if np.size(sigma) != 1 or sigma < 0:
        raise ValueError("sigma must be a nonnegative scalar.")
    num_bins = int(num_bins)
    # Wrap phase to [-pi, pi)
    phase = mmod(np.asarray(phase, dtype=float).ravel() + np.pi, 2 * np.pi) - np.pi
    # Uniform phase-bin centers over [-pi, pi)
    centers = -np.pi + np.arange(num_bins)[:, None] * (2 * np.pi / num_bins)
    # Signed circular distance between each phase bin and each time sample, wrapped to [-pi, pi)
    delta = mmod(centers - phase[None, :] + np.pi, 2 * np.pi) - np.pi
    if sigma == 0:
        # Hard assignment to the nearest phase bin
        K = np.zeros((num_bins, len(phase)))
        K[np.argmin(np.abs(delta), axis=0), np.arange(len(phase))] = 1
        return K
    # Circular Gaussian kernel
    return np.exp(-0.5 * (delta / sigma) ** 2)
