"""
vcg_at - The vector of a vectorcardiographic loop at a fractional sample index, by linear interpolation.

    v = vcg_at(vcg, t)        # k values: the loop at 0-based sample index t (fractional)

Fiducial points from delineation (wave onsets, offsets, peaks) and the edges of the windows of the VCG features fall
between samples. The loop is read as a straight line between consecutive samples, so its vector at a fractional
index t is the linear interpolation of the two samples around t; at a whole index it is that sample. The VCG window
features (vcg_mean_vector, vcg_mean_spatial_velocity, vcg_rotation_index) evaluate the loop this way at their
fractional window edges.

Revision History:
    2026: First release (ecg-diagnosis project, private helper of the VCG window measures)
    2026: Public function (oset.ecg.features.vcg_at); oset.ecg.features._vcg_window.vcg_at is the same object; a NaN
        index raises the out-of-range ValueError
    2026: Any vector (row or column) is one lead in both languages: a k x 1 array is one lead of k samples
        (Python read it as k leads of one sample); matrices stay leads x samples

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

import numpy as np


def _as_leads(vcg):
    # The loop as a 2-D float array, leads x samples. Any vector (1-D, 1 x n or n x 1, or a scalar) is one lead
    # (1 x n), as MATLAB isvector (1 x n or n x 1, n >= 0); a matrix (k x n, k > 1 and n > 1) is never transposed.
    vcg = np.asarray(vcg, dtype=float)
    if vcg.ndim <= 1 or (vcg.ndim == 2 and 1 in vcg.shape):
        return vcg.reshape(1, -1)
    return vcg


def vcg_at(vcg, t):
    """The vector of the loop `vcg` (k x n) at the fractional 0-based sample index `t` (linear interpolation).

    Between samples i and i + 1 (i = floor(t)) the vector is ``vcg[:, i] * (1 - f) + vcg[:, i + 1] * f`` with
    ``f = t - i``; at a whole index it is that sample; at the last sample (t = n - 1), which has no right neighbour,
    it is the last sample itself. No extrapolation: an index outside the loop raises.

    Parameters
    ----------
    vcg : array_like
        k x n loop, leads x samples, with any number of leads k (e.g. 3 rows X, Y, Z). A vector (1-D, 1 x n or
        n x 1) is one lead (1 x n), as in MATLAB. A matrix is not transposed: an n x k array (n, k > 1) is read as
        n leads of k samples.
    t : float
        Fractional 0-based sample index, 0 <= t <= n - 1 (MATLAB vcg_at: the 1-based index t + 1).

    Returns
    -------
    ndarray
        k values (1-D, float): the vector of the loop at `t`, in the amplitude unit of the loop.

    Raises
    ------
    ValueError
        `t` is outside 0..n - 1 (or NaN).

    See Also
    --------
    vcg_mean_vector, vcg_mean_spatial_velocity, vcg_rotation_index

    Examples
    --------
    A 3-lead loop of four samples; the QRS onset found by delineation lies a quarter of the way from sample 1 to
    sample 2, so the vector there is 3/4 of sample 1 plus 1/4 of sample 2:

    >>> vcg = np.array([[0.0, 2.0, 4.0, 6.0], [1.0, 1.0, 3.0, 3.0], [0.0, -1.0, -2.0, -3.0]])
    >>> vcg_at(vcg, 1.25)
    array([ 2.5 ,  1.5 , -1.25])
    >>> vcg_at(vcg, 3)                          # the last sample
    array([ 6.,  3., -3.])
    """
    vcg = _as_leads(vcg)
    n = vcg.shape[1]
    # No extrapolation: t must lie on the loop (a NaN index fails this test too).
    if not 0 <= t <= n - 1:
        raise ValueError(f"sample index {t} is not inside the loop (0..{n - 1})")
    i = math.floor(t)
    # The last sample has no right neighbour: the vector is that sample.
    if i == n - 1:
        return vcg[:, i].copy()
    frac = t - i
    return vcg[:, i] * (1 - frac) + vcg[:, i + 1] * frac
