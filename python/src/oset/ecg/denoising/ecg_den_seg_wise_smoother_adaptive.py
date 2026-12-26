"""
ecg_den_seg_wise_smoother_adaptive - Segment-wise (block-wise) ECG denoising with smoothness priors
and an adaptive (optimized) smoothness factor per segment.

Revision History:
    2015: First release (MATLAB, ECGSmoothnessPriorsDenoiserBW)
    2026: Renamed from ECGSmoothnessPriorsDenoiserBW; Python port (0-based knots). Modes 4 and 5
        return their costs (they were NaN); modes 6 and 7 with LCurveSweepLength = 0 (the
        default) raise a clear error. Mode 5 uses lambda = 1/gamma (it used gamma as lambda); new
        keyword legacy (default False; True keeps the former mode 5). An infinite first-round
        factor gives the limit of the finite-factor solution as lambda -> Inf, the projection onto
        the null space of D (the segment mean before, the limit for DiffOrder = 1 only); legacy =
        true keeps the mean.
    2026: Multichannel x: the channels are independent, each with its own carried smoothness
        factor (1 x M) and reference RMS norm(x(ch,:))/sqrt(N); a channel's factor depended on the
        other channels (with FORGETTING_FACTOR < 1, in modes 4 and 5, and through the bisection
        bracket of modes 2, 3, 6 and 7). Single-channel results are unchanged; legacy = True keeps
        the former coupling.
    2026 (v5.1.0): The second-round smoothness costs (cc2/ee2 and the L-curves) include the
        boundary residual, the part of b that no segment can cancel (see
        optimal_smoothness_factor); they were too small, and in modes 2 and 6 the second-round
        factor was selected for a smoothness cost above the target, so x_smoothed2 changes in
        these modes. An all-zero channel (modes 4 and 5) or a zero segment with
        FORGETTING_FACTOR = 0 returned NaN: a zero channel is returned as zeros with zero costs.

Authors:
    Reza Sameni, 2015-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import empty
from oset.ecg.denoising._seg_wise import (
    diff_filter,
    first_round_indexes,
    guard_indexes,
    infinite_factor_limit,
    knot_sequences,
    svd_full,
    toeplitz_rows,
)
from oset.ecg.denoising.optimal_smoothness_factor import optimal_smoothness_factor


def _nan(v):
    """NaN for a missing (None) cost."""
    return np.nan if v is None else v


def ecg_den_seg_wise_smoother_adaptive(x, SmoothnessFactor, mode=None, FilterParam=None, KnotsParam=None,
                                       ACCURACY=None, MAX_ITERATION=None, FORGETTING_FACTOR=None,
                                       LCurveSweepLength=None, LCurveSweepFactor=None, legacy=False):
    """Segment-wise smoothness-prior ECG denoiser with an optimized smoothness factor per segment.

    The signal is divided into segments between knots. Each segment x is smoothed by Tikhonov
    regularization with a finite-difference smoothness prior D,

        y = argmin ||x - y||^2 + lambda * ||D y + b||^2 = (I + lambda D'D)^-1 (x - lambda D'b),

    where the smoothness factor lambda of each segment is chosen by optimal_smoothness_factor
    according to mode (fixed, constrained by a target smoothness or noise level, adapted to the
    segment energy, or L-curve based). The factor selection works in the SVD coordinates of D,
    where the costs of any lambda are closed-form sums. Two rounds are run: the first on segments
    between the mid-points of the knots, without boundary conditions (b = 0), and the second on
    the segments between the knots, whose borders therefore lie inside the first-round segments;
    there, the L - 1 samples on each side (L: filter length) are fixed to the first-round output
    and enter through b, which removes the discontinuities at the segment borders.
    ecg_den_seg_wise_smoother is the fixed-lambda version and ecg_den_seg_wise_smoother_filtfilt
    the variant with a zero-phase IIR filter per segment.

    Parameters
    ----------
    x : array_like
        Noisy signal (channels x samples, or a vector; any amplitude unit).
    SmoothnessFactor : float
        Smoothness factor; its meaning and unit depend on mode: dimensionless in modes 0, 1, 4 and
        5 (lambda or gamma, for a finite-difference D), (units of x)^2 in modes 2, 3, 6 and 7
        (epsilon^2 or sigma^2; mode 2 and 6: units of D*x squared for another D).
    mode : int, optional
        Smoothness factor selection, see optimal_smoothness_factor. Default 0.

        - 0: fixed smoothness penalty lambda.
        - 1: fixed MSE penalty gamma (lambda = 1/gamma).
        - 2: fixed smoothness, ||D y + b||^2 = SmoothnessFactor (epsilon^2).
        - 3: fixed noise variance, ||x - y||^2 = N * SmoothnessFactor (sigma^2).
        - 4: as 0, with naive lambda adaptation (signal RMS over segment RMS).
        - 5: as 1, with naive gamma adaptation (gamma proportional to the segment RMS).
        - 6, 7: as 2, 3, then L-curve based selection (need LCurveSweepLength >= 1).
    FilterParam : int or array_like, optional
        Difference order of the prior, or the impulse response of D. Default 2.
    KnotsParam : int or array_like, optional
        Segment length (samples), or 0-based knot sample indexes. Default: 10 segments. Segments
        must not be shorter than the filter.
    ACCURACY : float, optional
        Bisection accuracy. Default 1e-8.
    MAX_ITERATION : int, optional
        Maximum bisection iterations. Default 250.
    FORGETTING_FACTOR : float, optional
        Forgetting factor of the smoothness factor between consecutive segments (1: no memory).
        Default 1.
    LCurveSweepLength : int, optional
        L-curve points per segment (0: none; modes 6 and 7 need at least 1). Default 0.
    LCurveSweepFactor : float, optional
        Range factor of the L-curve sweep. Default 25.
    legacy : bool, optional
        True keeps the implementation before 2026: the mode 5 factor (gamma used as lambda; see
        optimal_smoothness_factor), the segment mean for an infinite first-round factor, and, for
        multichannel x, one smoothness factor carried from channel to channel with the matrix
        2-norm of x as the reference RMS. Default False.

    Returns
    -------
    x_smoothed1, x_smoothed2 : ndarray
        First-round (discontinuous at the segment borders) and second-round (final) outputs (units
        of x).
    optim_lambdas1, optim_lambdas2 : ndarray
        Smoothness factor of each sample, first and second rounds (channels x samples).
    cc1, ee1, cc2, ee2 : ndarray
        Costs of each segment (channels x segments): cc is the smoothness cost and ee the
        fidelity cost in the lambda modes (0, 2, 4, 6); cc is the fidelity cost per sample and ee
        the smoothness cost in the gamma modes (1, 3, 5, 7); see optimal_smoothness_factor. All in
        (units of x)^2.
    L_curveC1, L_curveE1, L_curveC2, L_curveE2 : ndarray
        L-curves of each segment (channels x segments x LCurveSweepLength; (units of x)^2).
    knots0, knots : ndarray
        0-based knots of the first and second rounds (the last one is the number of samples).

    Notes
    -----
    Channels are smoothed independently. The reference RMS of modes 4 and 5 is that of each
    channel, norm(x[ch])/sqrt(N), and each channel carries its own smoothness factor from one
    segment to the next (and from the last first-round segment to the second round), for the
    forgetting factor and the bisection bracket of modes 2, 3, 6 and 7. legacy = True keeps the
    former coupling (one factor carried from channel to channel and the matrix 2-norm of the
    multichannel x).

    Zero energy: an all-zero channel is returned as zeros, with zero costs, in every mode (in
    modes 4 and 5 the ratio of the signal RMS to the segment RMS, 0/0, is taken as 1; see
    optimal_smoothness_factor). An all-zero segment of a nonzero channel gets an infinite factor
    in modes 4 and 5 (the limit below); with FORGETTING_FACTOR = 0 the previous factor is kept.

    An infinite factor (lambda = inf: mode 0 with SmoothnessFactor = inf, mode 3 when even maximal
    smoothing stays within the noise level, modes 4 and 5 on an all-zero segment) gives the limit
    of the finite-lambda solution as lambda -> inf. In the SVD D = U S V', the solution has the
    components (x~_i - lambda s_i b~_i)/(1 + lambda s_i^2) on the nonzero singular values s_i
    (x~ = V'x, b~ = U'b) and x~_i on the null space of D; as lambda -> inf the first tend to
    -b~_i/s_i and the second are unchanged. In the first round (b = 0, D with a null space of
    dimension L - 1) the limit is the projection of x onto the null space of D: for a difference
    prior, the least-squares polynomial of degree DiffOrder - 1 (the mean for DiffOrder = 1, a
    line for 2, a parabola for 3). In the second round D has full column rank (the guards add
    L - 1 rows) and the limit is the least-squares solution of D y = -b, the smoothest segment
    that joins the first-round boundary samples. Large finite factors approach these limits
    continuously; inf is computed in closed form only because inf*D'D cannot be evaluated.
    Singular values below the rank tolerance max(D.shape)*eps(max(s)) (as in MATLAB rank and pinv)
    count as zero.

    References
    ----------
    Sameni, R. (2017). Online filtering using piecewise smoothness priors: Application to normal
    and abnormal electrocardiogram denoising. Signal Processing, 133, 52-63.
    https://doi.org/10.1016/j.sigpro.2016.10.019

    Examples
    --------
    Smooth a noisy ECG with a second-order prior in 0.5 s segments, with the factor set by a
    known noise variance (mode 3):

    >>> y = ecg_den_seg_wise_smoother_adaptive(x, noise_var, 3, 2, round(0.5 * fs))[1]  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    x2 = np.atleast_2d(x)
    mode = 0 if empty(mode) else mode
    ACCURACY = 1e-8 if empty(ACCURACY) else ACCURACY
    MAX_ITERATION = 250 if empty(MAX_ITERATION) else MAX_ITERATION
    FORGETTING_FACTOR = 1.0 if empty(FORGETTING_FACTOR) else FORGETTING_FACTOR
    LCurveSweepLength = 0 if empty(LCurveSweepLength) else int(LCurveSweepLength)
    LCurveSweepFactor = 25 if empty(LCurveSweepFactor) else LCurveSweepFactor
    # User knots are 0-based; the knot helpers work with MATLAB (1-based) sample numbers
    if not empty(KnotsParam) and np.size(KnotsParam) > 1:
        KnotsParam = np.asarray(KnotsParam) + 1
    h = diff_filter(FilterParam)
    M, N = x2.shape
    L = len(h)
    guard = L - 1  # the difference filter reaches L - 1 samples across a segment border
    wlen, knots, knots0 = knot_sequences(KnotsParam, N)
    # Difference matrices of full-length segments, reused for every segment of that length
    D0 = toeplitz_rows(h, wlen) if wlen else None
    D1 = toeplitz_rows(h, wlen + 2 * guard) if wlen else None
    # Reference RMS of modes 4 and 5 and the factor carried from segment to segment: per channel
    # (legacy: one factor carried from channel to channel, and the matrix 2-norm of x)
    if legacy:
        signorm = np.full(M, np.linalg.norm(x2, 2) / np.sqrt(N))
    else:
        signorm = np.array([np.linalg.norm(x2[ch:ch + 1], 2) / np.sqrt(N) for ch in range(M)])
    lams = np.zeros(M)
    args = (ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, LCurveSweepLength, LCurveSweepFactor)
    s1 = np.zeros((M, N))
    s2 = np.zeros((M, N))

    # First round, without boundary conditions
    lam = 0.0
    n0 = len(knots0) - 1
    lam1, cc1, ee1 = np.zeros((M, N)), np.zeros((M, n0)), np.zeros((M, n0))
    LC1, LE1 = np.zeros((M, n0, LCurveSweepLength)), np.zeros((M, n0, LCurveSweepLength))
    Dd_pre = None
    for k in range(n0):
        idx = first_round_indexes(knots0, k, L) - 1
        Nk = len(idx)
        Dd = D0 if Nk == wlen else toeplitz_rows(h, Nk)
        for ch in range(M):
            xx = x2[ch, idx]
            mn = np.mean(xx)  # the segment is not mean-removed: that causes border discontinuities
            # SVD of D (recomputed only when the segment length changes); the factor selection
            # works in its coordinates, with the previous factor carried for the forgetting factor
            if Dd_pre is None or Dd.shape != Dd_pre.shape or not np.array_equal(Dd, Dd_pre):
                _, S, V = svd_full(Dd)
                Dd_pre = Dd
            lam0 = lam if legacy else lams[ch]  # legacy: the last factor, of the previous channel or segment
            lam, cc, ee, lc, le = optimal_smoothness_factor(V.T @ xx, np.zeros(Dd.shape[0]), S, mode, SmoothnessFactor,
                                                            lam0, signorm[ch], *args, legacy=legacy)
            lams[ch] = lam
            lam1[ch, idx] = lam
            cc1[ch, k], ee1[ch, k] = _nan(cc), _nan(ee)
            if lc is not None:
                LC1[ch, k], LE1[ch, k] = lc, le
            # (I + lambda D'D) y = x; for lambda = inf, its limit (the projection of x onto the null
            # space of D; legacy: the segment mean)
            if np.isinf(lam):
                s1[ch, idx] = mn if legacy else infinite_factor_limit(V.T @ xx, S, V, Dd.shape)
            else:
                s1[ch, idx] = np.linalg.solve(np.eye(Nk) + lam * (Dd.T @ Dd), xx)

    # Second round, with the boundary conditions of the first round
    n2 = len(knots) - 1
    lam2, cc2, ee2 = np.zeros((M, N)), np.zeros((M, n2)), np.zeros((M, n2))
    LC2, LE2 = np.zeros((M, n2, LCurveSweepLength)), np.zeros((M, n2, LCurveSweepLength))
    D_pre = None
    for k in range(n2):
        idx1 = np.arange(knots[k], knots[k + 1])
        Nk = len(idx1)
        Dd = D1 if Nk == wlen else toeplitz_rows(h, Nk + 2 * guard)
        # Columns acting on the left guard, the segment and the right guard
        D_l, D, D_r = Dd[:, :guard], Dd[:, guard:Dd.shape[1] - guard], Dd[:, Dd.shape[1] - guard:]
        il, ir = guard_indexes(idx1, guard, N)
        idx = idx1 - 1
        for ch in range(M):
            xx = x2[ch, idx]
            # Boundary term from the first-round output on the guard samples
            b = D_l @ s1[ch, il - 1] + D_r @ s1[ch, ir - 1]
            if D_pre is None or D.shape != D_pre.shape or not np.array_equal(D, D_pre):
                U, S, V = svd_full(D)
                D_pre = D
            lam0 = lam if legacy else lams[ch]
            lam, cc, ee, lc, le = optimal_smoothness_factor(V.T @ xx, U.T @ b, S, mode, SmoothnessFactor, lam0,
                                                            signorm[ch], *args, legacy=legacy)
            lams[ch] = lam
            lam2[ch, idx] = lam
            cc2[ch, k], ee2[ch, k] = _nan(cc), _nan(ee)
            if lc is not None:
                LC2[ch, k], LE2[ch, k] = lc, le
            # (I + lambda D'D) y = x - lambda D'b; for lambda = inf, its limit: D has full column
            # rank (the guards add L - 1 rows), so the least-squares solution of D y = -b
            if np.isinf(lam):
                s2[ch, idx] = -np.linalg.lstsq(D, b, rcond=None)[0]
            else:
                s2[ch, idx] = np.linalg.solve(np.eye(Nk) + lam * (D.T @ D), xx - lam * (D.T @ b))
    if x.ndim == 1:
        s1, s2 = s1[0], s2[0]
    return s1, s2, lam1, lam2, cc1, ee1, cc2, ee2, LC1, LE1, LC2, LE2, knots0 - 1, knots - 1
