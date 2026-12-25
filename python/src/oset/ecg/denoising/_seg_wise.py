"""
Shared parts of the block-wise smoothness-prior smoothers (ecg_den_seg_wise_smoother_adaptive and
ecg_den_seg_wise_smoother_filtfilt): the prior filter, the difference matrices, the knots of the
two rounds and the guard samples. In MATLAB the same code is inline in each function. Knots and
indexes are 1-based (MATLAB sample numbers); the callers subtract 1.

Authors:
    Reza Sameni, 2015-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import colon, mround


def diff_filter(FilterParam):
    """Impulse response of the smoothness prior: difference order (default 2) or a given filter."""
    if FilterParam is None or np.size(FilterParam) == 0:
        order = 2
    elif np.size(FilterParam) == 1:
        order = int(np.ravel(FilterParam)[0])
    else:
        return np.asarray(FilterParam, dtype=float).ravel()
    return np.diff(np.concatenate([np.zeros(order), [1.0], np.zeros(order)]), order)


def toeplitz_rows(h, ncols):
    """Difference matrix ((ncols - L + 1) x ncols) with h on each row, shifted by one column per row.

    Same as the MATLAB toeplitz([h(1) zeros(1, ncols - L)], [h zeros(1, ncols - L)]), L = len(h).
    """
    L = len(h)
    rows = ncols - L + 1
    D = np.zeros((rows, ncols))
    for i in range(rows):
        D[i, i:i + L] = h
    return D


def knot_sequences(KnotsParam, N):
    """(wlen, knots, knots0): segment length (0 for user knots) and the 1-based knots of the second
    and first rounds, with the first sample and N + 1 added.

    The default is 10 segments (wlen = round(N/10)); user knots outside [1, N + 1] are dropped and
    the rest sorted. The first-round knots are the mid-points of the knots, so the second-round
    borders fall inside the first-round segments.
    """
    if KnotsParam is None or np.size(KnotsParam) == 0:
        wlen = int(mround(N / 10))
        knots = colon(1, int(mround(wlen)), N + 1)
    elif np.size(KnotsParam) == 1:
        wlen = int(np.ravel(KnotsParam)[0])
        knots = colon(1, int(mround(wlen)), N + 1)
    else:
        wlen = 0
        knots = np.asarray(KnotsParam, dtype=float).ravel()
    knots = np.sort(knots[(knots >= 1) & (knots <= N + 1)]).astype(int)
    if knots[0] > 1:
        knots = np.concatenate([[1], knots])
    if knots[-1] < N + 1:
        knots = np.concatenate([knots, [N + 1]])
    knots0 = mround((knots[:-1] + knots[1:]) / 2).astype(int)
    if knots0[0] > 1:
        knots0 = np.concatenate([[1], knots0])
    if knots0[-1] < N + 1:
        knots0 = np.concatenate([knots0, [N + 1]])
    return wlen, knots, knots0


def first_round_indexes(knots0, k, L):
    """1-based sample indexes of segment k of the first round; a segment shorter than the filter
    length L is padded by repeating its last sample."""
    idx = np.arange(knots0[k], knots0[k + 1])
    if len(idx) < L:
        idx = np.concatenate([idx, np.full(L - len(idx), idx[-1])])
    return idx


def guard_indexes(idx, guard, N):
    """1-based left and right guard indexes of a second-round segment, limited to the signal."""
    il = np.maximum(np.arange(idx[0] - guard, idx[0]), 1)
    ir = np.minimum(np.arange(idx[-1] + 1, idx[-1] + guard + 1), N)
    return il, ir


def infinite_factor_limit(xx_tilde, s_tilde, V, shape):
    """Limit of y = (I + lambda D'D)^-1 x as lambda -> inf (first round, b = 0).

    In the SVD coordinates of D = U S V' (xx_tilde = V'x), the components on the nonzero singular
    values, xx_tilde_i/(1 + lambda s_i^2), tend to 0 and those on the null space of D keep their
    value: the projection of x onto the null space of D. Singular values below the rank tolerance
    of MATLAB rank() and pinv(), max(shape)*eps(max(s)), count as zero.
    """
    s_tilde = np.asarray(s_tilde, dtype=float)
    tol = max(shape) * np.spacing(np.max(s_tilde))
    n = int(np.sum(s_tilde > tol))
    return V[:, n:] @ xx_tilde[n:]


def svd_full(D):
    """MATLAB [U, S, V] = svd(D): U, singular values (diag(S)) and V."""
    U, s, Vh = np.linalg.svd(D, full_matrices=True)
    return U, s, Vh.T
