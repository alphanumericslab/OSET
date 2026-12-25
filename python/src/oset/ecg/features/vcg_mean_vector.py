"""
vcg_mean_vector - The mean vector of a vectorcardiographic loop over a window: the area of each lead from `start` to
`stop` divided by the window's length.

    v = vcg_mean_vector(vcg, start, stop)       # mean (area / duration) of each lead

`start` and `stop` are (fractional) sample indices. The loop is read as a straight line between samples, so the mean
vector is the exact area of each lead (trapezoidal rule, ends interpolated) divided by the window's length: it does
not depend on the sampling rate for a piecewise-linear signal sampled at its knots. The output is in the amplitude
unit of the loop.

Revision History:
    2026: First release (ecg-diagnosis project, in vcg_window_vectors); own module when moved to OSET
    2026: Comments and help text
    2026: Any vector (row or column) is one lead in both languages: a k x 1 array is one lead of k samples
        (Python read it as k leads of one sample); matrices stay leads x samples

Authors:
    Reza Sameni, 2026

References:
    P. Kligfield et al., Recommendations for the standardization and interpretation of the electrocardiogram,
    part I: the electrocardiogram and its technology (AHA/ACC/HRS), Circulation 2007;115:1306-1324,
    doi:10.1161/CIRCULATIONAHA.106.180200 (p. 6 of the PDF: the spatial magnitude (x^2 + y^2 + z^2)^(1/2) of the
    orthogonal leads).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.features._vcg_window import _check, window_knots
from oset.ecg.features.vcg_at import vcg_at


def vcg_mean_vector(vcg, start, stop):
    """Mean vector of a vectorcardiographic loop over a window (area of each lead / window length).

    The loop is read as a straight line between samples, so the area of each lead over
    [start, stop] is the exact trapezoidal integral over the knots (the interpolated window
    ends and every whole sample between them). Divided by the window length, it gives the
    mean vector, e.g. the mean QRS or mean T vector of a Frank-lead VCG between delineated
    onsets and offsets, whose directions and angle are common VCG features.

    Parameters
    ----------
    vcg : array_like
        k x n loop, leads x samples (e.g. rows X, Y, Z; any amplitude unit); a vector (1-D, 1 x n or n x 1) is one lead, as in MATLAB.
        A matrix is never transposed.
    start, stop : float
        Window, as (fractional) 0-based sample indices, 0 <= start <= stop <= n - 1.

    Returns
    -------
    ndarray
        k values: the area of each lead (trapezoidal, ends interpolated) / (stop - start); the vector at `start`
        when the window has no length. In the amplitude unit of `vcg`.

    Raises
    ------
    ValueError
        The window is not inside the loop or is reversed (stop < start).

    Examples
    --------
    A lead rising linearly from 0 to 3 over four samples has mean 1.5; a constant lead its value:

    >>> vcg = np.array([[0.0, 1.0, 2.0, 3.0], [2.0, 2.0, 2.0, 2.0]])
    >>> vcg_mean_vector(vcg, 0, 3)
    array([1.5, 2. ])
    """
    vcg = _check(vcg, start, stop)
    # A window of no length: the (interpolated) vector at that instant.
    if stop == start:
        return vcg_at(vcg, start)
    # Knots: the window ends (interpolated) and every whole sample between them.
    knots = window_knots(start, stop)
    pts = np.stack([vcg_at(vcg, t) for t in knots], axis=1)
    # Trapezoidal area of each lead between the knots, divided by the window's length in samples.
    widths = np.diff(knots)
    area = np.sum((pts[:, :-1] + pts[:, 1:]) / 2 * widths, axis=1)
    return area / (stop - start)
