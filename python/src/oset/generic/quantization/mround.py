"""
mround - Round to the nearest integer, halves away from zero: exactly C99 round() and
MATLAB round().

Revision History:
    2026: First release (public version of the former private helper oset._compat.mround,
        now exact: the former floor(|x| + 0.5) formula rounded 0.49999999999999994 to 1 and
        the odd integers between 2^52 and 2^53 to the next even integer)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def mround(x):
    """Round to the nearest integer, halves away from zero (C ``round()``, MATLAB ``round``).

    Every value is rounded to its nearest integer; a value exactly halfway between two integers
    is rounded away from zero (0.5 -> 1, 1.5 -> 2, 2.5 -> 3, -2.5 -> -3). The result equals the
    C99 ``round()`` of the C library and MATLAB's ``round`` for every double, including the sign
    of zero (-0.4 -> -0.0), NaN (-> NaN), +-Inf (unchanged) and ``|x| >= 2**52`` (already
    integers, unchanged). The computation is exact: the fractional part ``x - trunc(x)`` of a
    double is representable, so no intermediate rounding occurs (``floor(|x| + 0.5)`` is not
    exact: it rounds 0.49999999999999994 to 1).

    Python's ``round`` and NumPy's ``np.round``/``np.rint`` round halves to even instead
    (``round(2.5) == 2``). The difference matters for sample indexes and window lengths: a
    50 ms window at 250 Hz is 12.5 samples, which ``mround`` makes 13 (as MATLAB does) and
    ``np.round`` makes 12.

    Parameters
    ----------
    x : float, int, array_like
        Scalar, list or array of any shape (row, column or N-D).

    Returns
    -------
    y : int, float or ndarray
        A Python ``int`` for a finite scalar (0-d) input, so that the result can index or size an
        array directly; a Python ``float`` (nan, inf or -inf) for a non-finite scalar; otherwise
        a float64 ndarray of the shape (orientation) of ``x``, with integral values.

    Examples
    --------
    >>> mround(0.05 * 250)                      # 50 ms at 250 Hz: 12.5 samples
    13
    >>> round(0.05 * 250), int(np.round(0.05 * 250))   # half to even
    (12, 12)
    >>> mround([[-2.5, -0.4], [0.49999999999999994, 1.5]])
    array([[-3., -0.],
           [ 0.,  2.]])
    """
    x = np.asarray(x, dtype=float)
    # Integer part toward zero; the fractional part x - t is exact in floating point, so
    # comparing it with 0.5 decides the halfway cases without intermediate rounding
    t = np.trunc(x)
    with np.errstate(invalid="ignore"):  # inf - inf for +-Inf; those keep t
        r = t + np.where(np.abs(x - t) >= 0.5, np.sign(x), 0.0)
    r = np.copysign(r, x)  # -0.4 -> -0.0, as C
    if r.ndim == 0:
        return int(r) if np.isfinite(r) else float(r)
    return r
