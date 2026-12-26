"""
warping_transform - Matrix that time-warps a vector to another length through matching knot
points (e.g. ECG beats to a fixed-length phase domain).

Revision History:
    2023: First release
    2026: Python implementation (0-based knot indexes)
    2026: The interpolation weights of the integer orders are computed in local coordinates
        (column indexes and t relative to the first column): the absolute indexes made the
        Vandermonde system ill-conditioned, with row sums off 1 by up to 1e-5 (order 8); now
        2e-12. Results change at round-off only.
    2026 (v5.1.0): One input sample mapped onto one output sample (lengths 1 and 1, or the single
        knot pair (0, 0)) returns the 1 x 1 identity (it returned the 1 x 1 zero matrix, which
        maps any signal to zero).

Authors:
    Reza Sameni, 2023-2026

References:
    Sameni, R., Jutten, C., & Shamsollahi, M. B. (2008). Multichannel electrocardiogram
    decomposition using periodic component analysis. IEEE Transactions on Biomedical
    Engineering, 55(8), 1935-1940, doi:10.1109/TBME.2008.919714.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

_EPS = np.finfo(float).eps


def _to_matlab_knots(b):
    """Knots in the 1-based convention of the MATLAB code.

    A scalar is a length and is kept; a vector of 0-based knot indexes is shifted by one, so
    that its last entry (index of the last sample) becomes the length.
    """
    b = np.asarray(b)
    return np.array([int(b)]) if b.ndim == 0 else b.astype(int).ravel() + 1


def _set(M, row, col, val, ncols):
    """Store a weight at the 1-based (row, col) of M, dropping columns outside the input."""
    if 1 <= col <= ncols:
        M[row - 1, col - 1] = val


def warping_transform(in_vector_boundaries, out_vector_boundaries, order):
    """Matrix that time-warps a vector to another length through matching knot points.

    Builds a linear operator M (output length x input length) such that ``y = M @ x`` is a
    piecewise-uniform time warping of x: the input is resampled between successive knot
    points so that each input knot lands on the corresponding output knot, and the first and
    last samples map onto each other. Between two knots the output samples are read at
    equally spaced fractional input times t, and each row of M holds the fractional-delay
    interpolation weights of the input samples around t: the weights of the polynomial of
    degree ``order`` through ``order + 1`` neighboring samples, evaluated at t (Lagrange
    interpolation). A typical use is ECG phase warping: beats of different lengths, with
    knots at fiducial points (onset, R peak, end), are mapped onto a common fixed-length
    "phase domain" where they can be averaged or compared sample by sample (Sameni et al.,
    2008); the same matrix applies to every lead.

    Parameters
    ----------
    in_vector_boundaries : int or array_like of int
        Input length (scalar), or increasing 0-based input knot indexes; the last knot is the
        index of the last input sample (input length - 1). Note that ``[n]`` (a one-knot
        vector) means length n + 1, unlike the scalar ``n``.
    out_vector_boundaries : int or array_like of int
        Output length (scalar), or increasing 0-based output knot indexes, with as many
        entries as ``in_vector_boundaries``. A first knot other than 0 (in either vector) is
        preceded by the knot pair (0, 0).
    order : int or {'1', '2', '3'}
        Interpolation order (integer >= 1; 1 is linear interpolation). Near the borders, where
        the ``order + 1`` neighboring samples would fall outside the input, linear
        interpolation is used. The string forms are kept for testing and compatibility: '1'
        equals 1, but '2' and '3' use the polynomial at the borders too (taps outside the
        input are dropped), so near the borders they differ from the integer orders and
        their rows do not sum to 1.

    Returns
    -------
    M : ndarray
        Warping matrix (output length x input length); ``M @ x`` warps x (a vector or the
        columns of a matrix).

    Raises
    ------
    ValueError
        For mismatched knot counts, non-increasing knots or an unsupported string order. A
        length of 1 on one side only is such a case (the knots (0, 0) and the last samples
        cannot both be matched); lengths 1 and 1 give the 1 x 1 identity.

    Notes
    -----
    The first, last and intermediate knots are matched exactly: the knot rows of M select
    the corresponding input samples. With an integer order the rows of M sum to 1 (up to the
    round-off below), so constants are preserved. The weights are computed from the polynomial
    through the sample indexes relative to the first of the ``order + 1`` columns (local
    coordinates, a well-conditioned Vandermonde system), as in MATLAB: the row sums deviate
    from 1 by about 1e-15 (order 2), 7e-15 (order 4), 1e-13 (order 6) and 2e-12 (order 8),
    independently of the input length. The last row can deviate more (5e-10 at 5000 samples),
    from the round-off accumulated by the input time t over the segment.

    Method: for each segment between knots k and k+1 the input time t advances by
    (in_len - 1) / (out_len - 1) per output sample. For each output row, the order + 1
    columns ``ceil(t - (order + 1) / 2)`` to ``ceil(t - (order + 1) / 2) + order`` are taken
    (1-based), the Vandermonde system of the polynomial through them is solved (pinv), in
    coordinates relative to the first column, and evaluated at t, giving the weight of each
    column; at the borders the weights fall back to linear interpolation between ``floor(t)``
    and ``floor(t) + 1``.

    Examples
    --------
    Piecewise-linear warping through intermediate knots (0-based):

    >>> in_knots, out_knots = [0, 4, 9, 14], [0, 6, 13, 19]
    >>> M = warping_transform(in_knots, out_knots, 1)
    >>> M.shape
    (20, 15)
    >>> x = np.cumsum(np.random.rand(15))
    >>> bool(np.allclose((M @ x)[out_knots], x[in_knots]))
    True
    """
    # Work in the 1-based knot convention of MATLAB, so both ports share the same arithmetic
    kin = _to_matlab_knots(in_vector_boundaries)
    kout = _to_matlab_knots(out_vector_boundaries)
    if len(kin) != len(kout):
        raise ValueError("input and output vectors should have the same number of knots")
    # Anchor the first samples: knots that do not start at the first sample (including the
    # scalar length form) are preceded by the pair (1, 1)
    if kin[0] != 1 or kout[0] != 1:
        kin = np.r_[1, kin]
        kout = np.r_[1, kout]
    if np.any(np.diff(kin) <= 0):
        raise ValueError("input knot sequence should be monotonically increasing")
    if np.any(np.diff(kout) <= 0):
        raise ValueError("output knot sequence should be monotonically increasing")
    ncols = int(kin[-1])
    M = np.zeros((int(kout[-1]), ncols))
    # One sample onto one sample (no segment between knots): the identity
    if len(kin) == 1:
        M[0, 0] = 1.0
    # Segment by segment between successive knots, the output rows read the input at equally
    # spaced fractional times t from kin[k] to kin[k + 1]
    for k in range(len(kin) - 1):
        in_len = kin[k + 1] - kin[k] + 1
        out_len = kout[k + 1] - kout[k] + 1
        step = (in_len - 1) / (out_len - 1)  # input time step per output sample
        t = float(kin[k])
        for row in range(int(kout[k]), int(kout[k + 1]) + 1):
            # Character orders (testing and compatibility): the polynomial is used at the
            # borders too, dropping the taps outside the input
            if isinstance(order, str):
                if order not in ("1", "2", "3"):
                    raise ValueError("Only orders 1, 2 and 3 are supported when order is a "
                                     "string.")
                q = int(order)
                if q == 1:
                    c1 = int(np.floor(t))
                    if c1 <= ncols:
                        M[row - 1, c1 - 1] = c1 + 1 - t
                    if c1 + 1 <= ncols:
                        M[row - 1, c1] = t - c1
                else:
                    c1 = int(np.ceil(t - (q + 1) / 2 + _EPS))
                    cols = np.arange(c1, c1 + q + 1)
                    A = np.vander(cols.astype(float), q + 1)
                    coefs = np.vander([t], q + 1)[0] @ np.linalg.pinv(A)
                    for c, v in zip(cols, coefs):
                        _set(M, row, c, v, ncols)
            else:
                # Integer order: polynomial of degree order through the order+1 samples
                # centered on t; linear interpolation where they would leave the input
                col_first = int(np.ceil(t - (order + 1) / 2.0 + _EPS))
                col_last = col_first + order
                if col_first >= 1 and col_last <= ncols:
                    cols = np.arange(col_first, col_last + 1)
                    # Vandermonde system of the columns; the weights evaluate the
                    # interpolating polynomial at t (Lagrange weights). Local coordinates
                    # (relative to col_first) keep the system well conditioned
                    A = np.vander((cols - col_first).astype(float), order + 1)
                    coefs = np.vander([t - col_first], order + 1)[0] @ np.linalg.pinv(A)
                    for c, v in zip(cols, coefs):
                        _set(M, row, c, v, ncols)
                else:
                    c1 = int(np.floor(t))
                    if c1 <= ncols:
                        M[row - 1, c1 - 1] = c1 + 1 - t
                    if c1 + 1 <= ncols:
                        M[row - 1, c1] = t - c1
            t += step
    return M
