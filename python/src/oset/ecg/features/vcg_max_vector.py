"""
vcg_max_vector - The maximum vector of a vectorcardiographic loop over a window of samples: the sample of largest
magnitude (spatial, or of the projection on a plane) among the samples from `start` to `stop` (ends included when
they fall on a sample).

    k, v = vcg_max_vector(vcg, start, stop)                       # largest spatial magnitude |(X, Y, Z)|
    k, v = vcg_max_vector(vcg, start, stop, plane="horizontal")   # largest projection on a plane

The magnitude is the spatial magnitude (x^2 + y^2 + z^2)^(1/2) (Kligfield et al. 2007, p. 6 of the PDF) or that of
the projection on a body plane (vcg_magnitude). The window ends are fractional 0-based sample indices; the maximum is
taken over the whole samples inside it, so the result is a recorded sample, not an interpolated one.

Revision History:
    2026: First release (ecg-diagnosis project, in vcg_window_vectors); own module in OSET
    2026: NaN samples are skipped (np.argmax returned the first NaN); an all-NaN window gives a NaN index and
        a NaN vector
    2026: Any vector (row or column) is one lead in both languages (Python read a k x 1 array as k leads of one
        sample); the maximum of a one-lead loop is its sample of largest |x| (MATLAB read the window of a one-lead
        loop as one spatial vector and returned its first sample)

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

import math

import numpy as np

from oset.ecg.features._vcg_window import _check
from oset.ecg.features.vcg_magnitude import vcg_magnitude


def vcg_max_vector(vcg, start, stop, plane=None):
    """Sample index (into `vcg`) and vector (3,) of the largest magnitude among the samples in [start, stop].

    The maximum vector of a wave loop (e.g. the maximum QRS or T vector between the wave onset and offset) gives
    the peak spatial amplitude of the wave and its direction in space.

    Samples whose magnitude is NaN are skipped; when every sample of the window is NaN the index is NaN (float) and
    the vector is (NaN, NaN, NaN).

    Parameters
    ----------
    vcg : array_like
        3 x n loop (rows X, Y, Z), leads x samples (any amplitude unit). A vector (1-D, 1 x n or n x 1) is one lead (1 x n), as in
        MATLAB, whose magnitude is |x|; a matrix is never transposed.
    start, stop : float
        Window, as (fractional) 0-based sample indices, 0 <= start <= stop <= n - 1.
    plane : {None, "frontal", "horizontal", "sagittal"}, optional
        None (default): the spatial magnitude; otherwise the magnitude of the projection on the plane.

    Returns
    -------
    k : int or float
        0-based sample index of the maximum vector (the first sample wins a tie); NaN (float) when every sample of
        the window is NaN.
    v : ndarray
        The vector (3,) at `k`, in the amplitude unit of `vcg`; (NaN, NaN, NaN) when every sample of the window is NaN.

    Raises
    ------
    ValueError
        The window is not inside the loop or holds no sample.
    """
    vcg = _check(vcg, start, stop)
    # The whole samples inside the fractional window [start, stop].
    i0, i1 = math.ceil(start), math.floor(stop)
    if i1 < i0:
        raise ValueError(f"window {start}..{stop} holds no sample")
    # An all-NaN window has no maximum: NaN index and vector instead of the first NaN sample.
    # The magnitude of each sample (column) of the window: a one-lead window is a row of samples, not one spatial
    # vector (as in MATLAB).
    w = vcg[:, i0:i1 + 1]
    mag = np.sqrt(np.sum(w ** 2, axis=0)) if plane is None else vcg_magnitude(w, plane)
    if np.all(np.isnan(mag)):
        return float("nan"), np.full(vcg.shape[0], np.nan)
    # NaN samples are skipped; the index is returned in the sample base of the whole loop.
    k = i0 + int(np.nanargmax(mag))
    return k, vcg[:, k].copy()
