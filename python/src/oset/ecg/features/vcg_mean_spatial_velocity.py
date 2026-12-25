"""
vcg_mean_spatial_velocity - Mean spatial velocity of a vectorcardiographic loop over a window (amplitude unit per
second).

    m = vcg_mean_spatial_velocity(vcg, fs, start, stop)                   # euclidean steps
    m = vcg_mean_spatial_velocity(vcg, fs, start, stop, norm="sum_abs")   # |dx| + |dy| + |dz|

The mean over a window [start, stop] (fractional sample indices) is the length of the path the loop travels in it
divided by its duration: the sum over consecutive samples (ends interpolated) of the length of each step ("euclidean")
or of |dx| + |dy| + |dz| ("sum_abs", the consecutive-sample differences of Kligfield et al. 2007, p. 6 of the PDF),
times fs / (stop - start). For a loop that is a straight line between samples this is the exact mean of the speed and
does not depend on the sampling rate. The output is in the amplitude unit of the loop per second.

Revision History:
    2026: First release (ecg-diagnosis project, in vcg_spatial_velocity); own module in OSET
    2026: Comments and help text
    2026: Any vector (row or column) is one lead in both languages: a k x 1 array is one lead of k samples
        (Python read it as k leads of one sample); matrices stay leads x samples

Authors:
    Reza Sameni, 2026

References:
    P. Kligfield et al., Recommendations for the standardization and interpretation of the electrocardiogram,
    part I: the electrocardiogram and its technology (AHA/ACC/HRS), Circulation 2007;115:1306-1324,
    doi:10.1161/CIRCULATIONAHA.106.180200 (p. 6 of the PDF: the spatial velocity |dx| + |dy| + |dz|).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.features._vcg_window import window_knots
from oset.ecg.features.vcg_at import vcg_at
from oset.ecg.features.vcg_spatial_velocity import _norm


def vcg_mean_spatial_velocity(vcg, fs, start, stop, norm="euclidean"):
    """Mean spatial velocity of `vcg` over [start, stop].

    The loop is read as a straight line between samples. Its knots in the window are the two
    window ends (interpolated) and every whole sample between them; the path length is the sum
    of the step lengths between successive knots (euclidean or ``|dx| + |dy| + |dz|``), and the
    mean velocity is the path length divided by the window duration ``(stop - start) / fs``.
    Typical windows are the QRS complex or the T wave of an average beat.

    Parameters
    ----------
    vcg : array_like
        k x n loop, leads x samples (e.g. rows X, Y, Z); a vector (1-D, 1 x n or n x 1) is one lead, as in MATLAB.
        A matrix is never transposed.
    fs : float
        Sampling frequency (Hz).
    start, stop : float
        Window, as (fractional) 0-based sample indices, stop > start.
    norm : {"euclidean", "sum_abs"}, optional
        Length of each step: euclidean (default) or |dx| + |dy| + |dz|.

    Returns
    -------
    float
        The path length in the window times fs / (stop - start), in the amplitude unit of `vcg` per second.

    Raises
    ------
    ValueError
        The window has no length, or an unknown norm.

    Examples
    --------
    Mean spatial velocity (uV/s) of the QRS loop of a VCG (3 x n, uV) at 1000 Hz:

    >>> v = vcg_mean_spatial_velocity(vcg, 1000, qrs_on, qrs_off)  # doctest: +SKIP
    """
    if stop <= start:
        raise ValueError(f"window {start}..{stop} has no length")
    # The loop at the knots: the window ends (interpolated) and every whole sample between them.
    knots = window_knots(start, stop)
    pts = np.stack([vcg_at(vcg, t) for t in knots], axis=1)
    # Path length: the sum of the step lengths between knots; divided by the duration (stop - start) / fs.
    path = float(np.sum(_norm(np.diff(pts, axis=1), norm)))
    return path * float(fs) / (stop - start)
