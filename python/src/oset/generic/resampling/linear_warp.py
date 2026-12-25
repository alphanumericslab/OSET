"""
linear_warp - Linear time warping of vectors (linear interpolation) and matrices (bilinear
interpolation) to arbitrary lengths.

Revision History:
    2022: First release
    2023: Renamed from deprecated version LinearWarp()
    2026: Python implementation; a single-sample vector raises ValueError, as in MATLAB

Authors:
    Reza Sameni, 2022-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.interpolate import RegularGridInterpolator


def linear_warp(x, L):
    """Linear time warping of a vector or matrix to an arbitrary length or size.

    Stretches or compresses a vector to L samples, or a matrix to a given number of rows and
    columns, by uniform (linear) time warping: the input samples are placed on a normalized
    time axis 0, 1/(M-1), ..., 1 and the output is read on the axis 0, 1/(L-1), ..., 1 by
    linear interpolation (vectors) or bilinear interpolation (matrices, both dimensions
    warped). The first and last samples are kept and the waveform shape is preserved up to
    the time scaling, e.g. to bring ECG beats or other quasi-periodic segments of different
    lengths to a common length before averaging or comparing them.

    Parameters
    ----------
    x : array_like
        Input vector (1-D, row or column) or matrix.
    L : int or array_like of 2 ints
        Output length (vector input) or [num_rows, num_columns] (matrix input).

    Returns
    -------
    y : ndarray
        Warped vector (1-D, L samples) or matrix (num_rows x num_columns).

    Raises
    ------
    ValueError
        For a single-sample vector (as MATLAB) or an array with more than two dimensions.

    Notes
    -----
    The first and last samples of x are mapped to the first and last samples of y. A target
    length (or size) of 1 has no such mapping and gives NaN.

    Examples
    --------
    Bring an ECG-like beat of 287 samples to 300 samples:

    >>> beat = np.sin(np.pi * np.arange(287) / 286) ** 3
    >>> y = linear_warp(beat, 300)
    >>> y.shape, bool(y[0] == beat[0] and y[-1] == beat[-1])
    ((300,), True)
    """
    x = np.asarray(x, dtype=float)
    if x.ndim == 1 or (x.ndim == 2 and min(x.shape) == 1):
        # Vector: linear interpolation on normalized time axes [0, 1] (endpoints matched)
        v = x.ravel()
        L = int(np.ravel([L])[0])
        if len(v) < 2:  # as MATLAB's interp1 (np.interp would repeat the sample)
            raise ValueError("Interpolation requires at least two sample points for each grid dimension.")
        return np.interp(np.arange(L) / (L - 1), np.arange(len(v)) / (len(v) - 1), v)
    if x.ndim != 2:
        raise ValueError("First input should be either a vector or a matrix")
    # Matrix: bilinear interpolation on normalized row and column axes [0, 1]
    M1, M2 = x.shape
    rows, cols = int(L[0]), int(L[1])
    f = RegularGridInterpolator((np.arange(M1) / (M1 - 1), np.arange(M2) / (M2 - 1)), x)
    g1, g2 = np.meshgrid(np.arange(rows) / (rows - 1), np.arange(cols) / (cols - 1),
                         indexing="ij")
    return f(np.stack([g1, g2], axis=-1))
