"""
ecg_den_seg_wise_smoother - Piece-wise ECG smoother using smoothness priors
(fixed or adaptive lambda), with guard samples to remove segment-border
discontinuities.

Revision History:
    2015: First release
    2023: Renamed from deprecated version ECGSmoothingPriors and added the
          multichannel feature
    2026: Python port. The second filtering round covers the last half segment (it was left at
        zero); DiffOrder = 1 is supported.
    2026: The right guard samples are clipped to the number of samples (they were clipped to
        max(channels, samples))
    2026 (v5.1.0): adapt = True with an all-zero segment or channel returned NaN (an infinite or
        0/0 adaptive lambda): a zero segment now gets the limit solution for lambda -> inf and a
        zero channel is returned as zeros.

Authors:
    Reza Sameni, 2015-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np
from scipy.signal.windows import hamming

from oset._compat import colon, mround


def _diff_matrix(order, rows, cols):
    """Dense (rows x cols) banded matrix with the order-th difference filter on its diagonals.

    Same as the MATLAB spdiags(ones(rows, 1) * h, 0:order, rows, cols); entries beyond the last
    column are dropped.
    """
    h = np.diff(np.r_[np.zeros(order), 1.0, np.zeros(order)], order)
    D = np.zeros((rows, cols))
    for k, v in enumerate(h):
        idx = np.arange(rows)
        ok = idx + k < cols
        D[idx[ok], idx[ok] + k] = v
    return D


def ecg_den_seg_wise_smoother(x, DiffOrder=None, wlen=None, lambda_=None, guardlen_l=None,
                              guardlen_u=None, adapt=None, withwindow=None):
    """Piece-wise ECG smoother using smoothness priors, with a border-correcting second round.

    The signal is split into consecutive segments of wlen samples, and each segment is smoothed
    by penalized least squares with a smoothness prior: the estimate y of the segment x minimizes

        (x - y)' W (x - y) + lambda^2 * ||D y||^2,

    where D is the finite difference matrix of order DiffOrder and W is the identity (or a Hamming
    window that down-weights the segment borders), i.e. y = (W + lambda^2 D'D)^-1 W x. Smoothing
    segment by segment keeps the linear systems small and allows a segment-dependent lambda, but
    the segments are solved independently, so the first-round output is discontinuous at the
    segment borders. A second round therefore smooths segments shifted by half a segment, whose
    borders lie in the middle of the first-round segments: each segment is extended by guardlen_l
    and guardlen_u guard samples on each side, fixed to the first-round estimate, which ties the
    second-round solution continuously to its neighbors. With adapt, the second-round lambda is
    divided by the ratio of the segment RMS to the whole-signal RMS, so high-energy segments
    (e.g. QRS complexes) are smoothed less than the low-amplitude segments.

    Parameters
    ----------
    x : array_like
        Signal (channels x samples), or a vector (any amplitude unit).
    DiffOrder : int, optional
        Order of the finite difference in the smoothness prior (>= 1). Default: 2, with a warning.
    wlen : int, optional
        Segment length (samples). Default: ceil(T/10) (T: number of samples), with a warning.
    lambda_ : float, optional
        Smoothness regularization factor (dimensionless; the penalty is lambda^2 * ||D y||^2). Default: 1.0, with
        a warning.
    guardlen_l, guardlen_u : int, optional
        Left/right guard samples of each segment in the second round. Default: 3.
    adapt : bool, optional
        Segment-adaptive lambda in the second round, lambda * RMS(x) / RMS(segment). Default:
        False.
    withwindow : bool, optional
        Weight the data term of each segment with a Hamming window. Default: False.

    Returns
    -------
    x_filtered : ndarray
        Output of the second (border-correcting) round, same shape and units as ``x``.
    x_filtered1 : ndarray
        Output of the first round (discontinuous at the segment borders), same shape and units as
        ``x``.

    Notes
    -----
    Segments should be longer than DiffOrder. At the signal borders the guard samples are clipped
    to the first or last sample.

    Zero-energy segments with adapt: the adaptive lambda of an all-zero segment (a blanked or
    lead-off interval, zero padding) is infinite; the segment is then given the limit of the
    solution as lambda -> inf, the minimum-norm least-squares solution of D y = -(D_l l + D_u u),
    i.e. the smoothest segment that joins the first-round guard samples. For an all-zero channel
    (0/0) the ratio is taken as 1 (the fixed lambda) and the channel is returned as zeros.

    References
    ----------
    Sameni, R. (2017). Online filtering using piecewise smoothness priors: Application to normal
    and abnormal electrocardiogram denoising. Signal Processing, 133, 52-63 (Section 2).
    https://doi.org/10.1016/j.sigpro.2016.10.019

    Examples
    --------
    Smooth a noisy ECG sampled at fs Hz in 1 s segments, second-order prior, lambda = 10:

    >>> y = ecg_den_seg_wise_smoother(x, 2, round(fs), 10)[0]  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    x2 = np.atleast_2d(x)
    N, T = x2.shape
    if DiffOrder is None:
        DiffOrder = 2
        warnings.warn(f"Unspecified smoothness order set to: {DiffOrder}", stacklevel=2)
    if wlen is None:
        wlen = int(np.ceil(T / 10.0))
        warnings.warn(f"Unspecified wlen set to: {wlen}", stacklevel=2)
    if lambda_ is None:
        lambda_ = 1.0
        warnings.warn("Unspecified lambda set to: 1.0", stacklevel=2)
    gl = 3 if guardlen_l is None else int(guardlen_l)
    gu = 3 if guardlen_u is None else int(guardlen_u)
    adapt = bool(adapt)
    withwindow = bool(withwindow)
    step = mround(wlen)

    # Segment borders (1-based knots) every wlen samples from start, with the first and last
    # samples added; the second round starts half a segment later than the first
    def knots(start):
        k = list(colon(start, step, T).astype(int))
        if k[0] > 1:
            k = [1] + k
        if k[-1] < T:
            k = k + [T]
        return k

    k1, k2 = knots(1), knots(mround(wlen / 2))
    f1 = np.zeros((N, T))
    f2 = np.zeros((N, T))
    for ch in range(N):
        xx = x2[ch]
        # First round: independent smoothing of each segment, (W + lambda^2 D'D) y = W x
        for n in range(len(k1) - 1):
            idx = np.arange(k1[n] - 1, k1[n + 1])
            L = len(idx)
            D = _diff_matrix(DiffOrder, L - DiffOrder, L)
            W = np.diag(hamming(L)) if withwindow else np.eye(L)
            f1[ch, idx] = np.linalg.solve(W + lambda_**2 * (D.T @ D), W @ xx[idx])
        # Second round: half-segment-shifted segments with guard samples fixed to the first-round
        # estimate; the guard terms of ||D_l l + D y + D_u u||^2 move to the right-hand side
        for n in range(len(k2) - 1):
            idx = np.arange(k2[n] - 1, k2[n + 1])
            L = len(idx)
            Dd = _diff_matrix(DiffOrder, L + gl + gu - DiffOrder, L + gl + gu)
            D_l, D, D_u = Dd[:, :gl], Dd[:, gl:Dd.shape[1] - gu], Dd[:, Dd.shape[1] - gu:]
            # Guard sample indexes, clipped to the signal borders
            il = np.maximum(np.arange(idx[0] - gl, idx[0]), 0)
            iu = np.minimum(np.arange(idx[-1] + 1, idx[-1] + gu + 1), T - 1)
            lv, uv = f1[ch, il], f1[ch, iu]
            # Adaptive lambda: lambda * RMS(x) / RMS(segment)
            # (zero-energy convention: lambda for an all-zero channel, inf for a zero segment)
            lam = lambda_
            if adapt and np.linalg.norm(xx) > 0:
                seg_norm = np.linalg.norm(xx[idx])
                lam = (lambda_ / (np.sqrt(T / L) * seg_norm / np.linalg.norm(xx))
                       if seg_norm > 0 else np.inf)
            if np.isinf(lam):
                # Limit for lambda -> inf on a zero segment: the minimum-norm least-squares
                # solution of D y = -(D_l l + D_u u)
                b = D_l[:, :len(lv)] @ lv + D_u[:, :len(uv)] @ uv
                f2[ch, idx] = -np.linalg.lstsq(D, b, rcond=None)[0]
                continue
            W = np.diag(hamming(L)) if withwindow else np.eye(L)
            rhs = W @ xx[idx] - lam**2 * (D.T @ D_l[:, :len(lv)]) @ lv - lam**2 * (
                D.T @ D_u[:, :len(uv)]) @ uv
            f2[ch, idx] = np.linalg.solve(W + lam**2 * (D.T @ D), rhs)
    return f2.reshape(x.shape), f1.reshape(x.shape)
