"""
vcg_spatial_velocity - Spatial velocity of a vectorcardiographic loop (amplitude unit per second) at every sample
(its mean over a window: vcg_mean_spatial_velocity).

    sv = vcg_spatial_velocity(vcg, fs)                     # |d(X, Y, Z)/dt|, the speed of the loop's tip
    sv = vcg_spatial_velocity(vcg, fs, norm="sum_abs")     # |dX/dt| + |dY/dt| + |dZ/dt|

At every sample the derivative of each lead is the central difference (numpy.gradient; one-sided at the two ends)
times fs. "euclidean" (default): the length of the derivative vector, ((dX/dt)^2 + (dY/dt)^2 + (dZ/dt)^2)^(1/2).
"sum_abs": 'An equally useful function can be derived as |dx|+|dy|+|dz|, where dx is the amplitude difference
between 2 consecutive samples in lead x, etc, which is a spatial velocity function'
(Kligfield et al. 2007, p. 6 of the PDF), per second.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: Comments and help text
    2026: Any vector (row or column) is one lead in both languages: a k x 1 array is one lead of k samples
        (Python read it as k leads of one sample); matrices stay leads x samples

Authors:
    Reza Sameni, 2026

References:
    P. Kligfield, L.S. Gettes, J.J. Bailey, et al., Recommendations for the standardization and interpretation of
    the electrocardiogram, part I: the electrocardiogram and its technology. A scientific statement from the AHA,
    ACCF and HRS, Circulation 2007;115(10):1306-1324, doi:10.1161/CIRCULATIONAHA.106.180200 (p. 6 of the PDF: the
    spatial velocity |dx| + |dy| + |dz|).
    Related: the spatial-velocity QRS detection of oset.ecg.delineation.ecg_delineate_avg_beat (not
    derived).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.features.vcg_at import _as_leads

NORMS = ("euclidean", "sum_abs")


def _norm(d, norm):
    """Length of each column of the difference (or derivative) array `d`: euclidean or |dx| + |dy| + |dz|."""
    if norm not in NORMS:
        raise ValueError(f"unknown norm {norm!r} ({', '.join(NORMS)})")
    if norm == "euclidean":
        return np.sqrt(np.sum(d ** 2, axis=0))
    return np.sum(np.abs(d), axis=0)


def vcg_spatial_velocity(vcg, fs, norm="euclidean"):
    """Spatial velocity of `vcg` (3 x n, or k x n for any k leads) sampled at `fs` Hz.

    The spatial velocity is the speed at which the tip of the cardiac vector moves along the VCG loop: high during
    the fast ventricular depolarization (QRS), low on the slow repolarization (T) and the isoelectric segments,
    which makes it a marker of the QRS onset and offset. At every sample the derivative of each lead is the central
    difference (one-sided at the two ends, numpy.gradient) times `fs`; its length is euclidean or
    ``|dX/dt| + |dY/dt| + |dZ/dt|`` (see the module help). The mean over a window is vcg_mean_spatial_velocity.

    Parameters
    ----------
    vcg : array_like
        Leads x samples (at least 2 samples); a vector (1-D, 1 x n or n x 1) is one lead, as in MATLAB. A matrix
        is never transposed.
    fs : float
        Sampling frequency (Hz).
    norm : {"euclidean", "sum_abs"}, optional
        Length of the derivative vector: euclidean (default) or the sum of the absolute lead derivatives.

    Returns
    -------
    ndarray
        n values, in the amplitude unit of `vcg` per second.

    Raises
    ------
    ValueError
        An unknown norm, or fewer than 2 samples.

    Examples
    --------
    Spatial velocity (uV/s) of a VCG (3 x n, uV) at 1000 Hz; its maximum falls inside the QRS complex:

    >>> sv = vcg_spatial_velocity(vcg, 1000.0)  # doctest: +SKIP
    """
    if norm not in NORMS:
        raise ValueError(f"unknown norm {norm!r} ({', '.join(NORMS)})")
    vcg = _as_leads(vcg)
    if vcg.shape[1] < 2:
        raise ValueError("a spatial velocity needs at least 2 samples")
    # Central differences (one-sided at the ends) are per sample; times fs gives per second.
    return _norm(np.gradient(vcg, axis=1) * float(fs), norm)

