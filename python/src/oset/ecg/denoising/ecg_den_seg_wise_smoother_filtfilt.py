"""
ecg_den_seg_wise_smoother_filtfilt - Segment-wise (block-wise) ECG denoising with smoothness priors,
with the segment-wise solution and its equivalent forward-backward recursive filter.

Revision History:
    2015: First release (MATLAB, ECGSmoothnessPriorsDenoiserBWFiltFilt)
    2026: Renamed from ECGSmoothnessPriorsDenoiserBWFiltFilt; Python port. Modes 0 to 5 (modes 6
        and 7 need an L-curve sweep and raise a clear error of optimal_smoothness_factor). An
        infinite smoothness factor gives the limits of ecg_den_seg_wise_smoother_adaptive
        (segment mean in the first round, the least-squares solution of D*y = -b in the second)
        and the recursive filter output in x_smoothed3; the unfiltered segment was returned. Mode
        5 uses lambda = 1/gamma. New keyword legacy (default False; True keeps both former
        behaviors). An infinite first-round factor gives the limit of the finite-factor solution as
        lambda -> Inf, the projection onto the null space of D (the segment mean before, the limit
        for DiffOrder = 1 only).
    2026: Multichannel x: the channels are independent, each with its own carried smoothness
        factor (1 x M) and reference RMS norm(x(ch,:))/sqrt(N); a channel's factor depended on the
        other channels (with FORGETTING_FACTOR < 1, in modes 4 and 5, and through the bisection
        bracket of modes 2 and 3). Single-channel results are unchanged; legacy = True keeps the
        former coupling.
    2026 (v5.1.0): In mode 2 the second-round factor is selected with the complete smoothness cost
        (the boundary residual was omitted by optimal_smoothness_factor, so the cost reached was
        above the target): x_smoothed2 and x_smoothed3 change in this mode. An all-zero channel
        in modes 4 and 5 is returned as zeros (it was NaN).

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


def _poly(r):
    """Polynomial with the given roots (MATLAB poly); real coefficients when the roots come in
    conjugate pairs (imaginary parts below round-off are dropped)."""
    c = np.poly(r)
    return c.real if np.all(np.abs(np.imag(c)) <= 1e-12 * np.maximum(1, np.abs(c))) else c


def _recursive_pass(p, init, xx):
    """One pass of the all-pole filter sum(p)/p(z) (unit DC gain) over xx.

    y(m) = (sum(p)*xx(m) - sum_{q>1} p(q)*y(m - q + 1)) / p(1), with the past outputs
    initialized by ``init`` (the first-round boundary samples, oldest first).
    """
    y = np.concatenate([init, np.zeros(len(xx))])
    n0 = len(init)
    sp = np.sum(p)
    for m in range(len(xx)):
        acc = 0.0
        for q in range(1, len(p)):
            acc -= p[q] * y[m + n0 - q]
        y[m + n0] = (acc + sp * xx[m]) / p[0]
    return y[n0:]


def ecg_den_seg_wise_smoother_filtfilt(x, SmoothnessFactor, mode=None, FilterParam=None, KnotsParam=None,
                                       ACCURACY=None, MAX_ITERATION=None, FORGETTING_FACTOR=None,
                                       legacy=False):
    """Segment-wise smoothness-prior ECG smoother, in matrix and recursive (filtfilt) forms.

    Same two-round segment-wise smoother as ecg_den_seg_wise_smoother_adaptive: each segment x is
    smoothed by Tikhonov regularization with a finite-difference smoothness prior D,

        y = argmin ||x - y||^2 + lambda * ||D y + b||^2,

    with the factor lambda of each segment selected by optimal_smoothness_factor; the first round
    (segments between the knot mid-points, b = 0) provides the boundary samples b of the second
    round (segments between the knots). The second round is computed both by the matrix solution
    (x_smoothed2) and by a recursive filter (x_smoothed3): for a long segment, the solution tends
    to the LTI filter 1 / (1 + lambda*D(z)D(1/z)) (see ecg_den_lti_smoother), whose stable causal
    factor p(z) (the roots inside the unit circle) is run forward and then backward over the
    segment, with the filter states initialized by the first-round samples on each side. This is
    a low-cost, streaming-friendly approximation of the matrix solution.

    Parameters
    ----------
    x : array_like
        Noisy signal (channels x samples, or a vector; any amplitude unit).
    SmoothnessFactor : float
        Smoothness factor; its meaning and unit depend on mode (see optimal_smoothness_factor;
        modes 0 to 5): dimensionless in modes 0, 1, 4 and 5, (units of x)^2 in modes 2 and 3. The recursive filter of x_smoothed3 is designed with SmoothnessFactor as a fixed
        lambda.
    mode : int, optional
        Smoothness factor selection, 0 to 5. Default 0. The L-curve modes 6 and 7 are not
        available here (no L-curve sweep is computed: ValueError); use
        ecg_den_seg_wise_smoother_adaptive for them.
    FilterParam : int or array_like, optional
        Difference order of the prior, or the impulse response of D. Default 2.
    KnotsParam : int or array_like, optional
        Segment length (samples), or 0-based knot sample indexes. Default: 10 segments.
    ACCURACY, MAX_ITERATION, FORGETTING_FACTOR : optional
        Bisection accuracy (default 1e-8), maximum bisection iterations (250) and forgetting factor
        of the smoothness factor between segments (1: no memory).
    legacy : bool, optional
        True keeps the implementation before 2026: an infinite factor leaves the segment unfiltered
        in all three outputs, mode 5 uses gamma as lambda (see optimal_smoothness_factor), and, for
        multichannel x, one smoothness factor is carried from channel to channel with the matrix
        2-norm of x as the reference RMS. Default False.

    Returns
    -------
    x_smoothed1 : ndarray
        First-round output (discontinuous at the segment borders; units of x).
    x_smoothed2 : ndarray
        Second-round output (matrix solution; units of x).
    x_smoothed3 : ndarray
        Second-round output (forward-backward recursive filter; units of x).
    optim_gammas1, optim_gammas2 : ndarray
        Smoothness factor (the lambda returned by optimal_smoothness_factor; dimensionless) of each
        sample, first and second rounds (channels x samples).

    Notes
    -----
    An infinite smoothness factor (mode 3 when even maximal smoothing stays within the requested
    noise level; modes 4 and 5 on an all-zero segment) means maximum smoothing; as in
    ecg_den_seg_wise_smoother_adaptive, both rounds then give the limit of the finite-factor
    solution as lambda -> inf, which large finite factors approach continuously (inf is computed
    in closed form only because inf*D'D cannot be evaluated): the projection of the segment onto
    the null space of D in the first round (for a difference prior, the least-squares polynomial
    of degree DiffOrder - 1: the mean for 1, a line for 2, a parabola for 3), and the
    least-squares solution of D*y = -b in the second round (D has full column rank there: the
    smoothest segment that joins the first-round boundary samples). See
    ecg_den_seg_wise_smoother_adaptive for the derivation. The factor carried to
    the next segment is then reset to 0.
    x_smoothed3 does not depend on the per-segment factor (its filter is designed for
    SmoothnessFactor) and is computed as for any segment; it is meaningful as the counterpart of
    x_smoothed2 in mode 0, where SmoothnessFactor is lambda.

    Channels are smoothed independently. The reference RMS of modes 4 and 5 is that of each
    channel, norm(x[ch])/sqrt(N), and each channel carries its own smoothness factor from one
    segment to the next (and from the last first-round segment to the second round), for the
    forgetting factor and the bisection bracket of modes 2 and 3. legacy = True keeps the former
    coupling (one factor carried from channel to channel and the matrix 2-norm of the
    multichannel x).

    References
    ----------
    Sameni, R. (2017). Online filtering using piecewise smoothness priors: Application to normal
    and abnormal electrocardiogram denoising. Signal Processing, 133, 52-63.
    https://doi.org/10.1016/j.sigpro.2016.10.019

    Examples
    --------
    Second-order prior, fixed lambda = 10, 1 s segments at fs Hz:

    >>> _, y_matrix, y_recursive, _, _ = ecg_den_seg_wise_smoother_filtfilt(x, 10, 0, 2, round(fs))  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    x2 = np.atleast_2d(x)
    mode = 0 if empty(mode) else mode
    ACCURACY = 1e-8 if empty(ACCURACY) else ACCURACY
    MAX_ITERATION = 250 if empty(MAX_ITERATION) else MAX_ITERATION
    FORGETTING_FACTOR = 1.0 if empty(FORGETTING_FACTOR) else FORGETTING_FACTOR
    # User knots are 0-based; the knot helpers work with MATLAB (1-based) sample numbers
    if not empty(KnotsParam) and np.size(KnotsParam) > 1:
        KnotsParam = np.asarray(KnotsParam) + 1
    h = diff_filter(FilterParam)
    # Recursive form for the fixed factor SmoothnessFactor: the roots of 1 + lambda*D(z)D(1/z)
    # inside the unit circle give the stable causal factor p_causal
    phi = np.convolve(h, h[::-1])
    gg = phi * SmoothnessFactor
    gg[(len(phi) - 1) // 2] += 1
    r = np.roots(gg)
    p_causal = _poly(r[np.abs(r) < 1])

    M, N = x2.shape
    L = len(h)
    guard = L - 1  # reach of the difference filter across a border (and recursive filter order)
    wlen, knots, knots0 = knot_sequences(KnotsParam, N)
    D0 = toeplitz_rows(h, wlen) if wlen else None
    D1 = toeplitz_rows(h, wlen + 2 * guard) if wlen else None
    # Reference RMS of modes 4 and 5 and the factor carried from segment to segment: per channel
    # (legacy: one factor carried from channel to channel, and the matrix 2-norm of x)
    if legacy:
        signorm = np.full(M, np.linalg.norm(x2, 2) / np.sqrt(N))
    else:
        signorm = np.array([np.linalg.norm(x2[ch:ch + 1], 2) / np.sqrt(N) for ch in range(M)])
    gammas = np.zeros(M)
    args = (ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, 0, 25)
    s1, s2, s3 = np.zeros((M, N)), np.zeros((M, N)), np.zeros((M, N))
    g1, g2 = np.zeros((M, N)), np.zeros((M, N))

    # First round, without boundary conditions
    gamma = 0.0
    Dd_pre = None
    for k in range(len(knots0) - 1):
        idx = first_round_indexes(knots0, k, L) - 1
        Nk = len(idx)
        Dd = D0 if Nk == wlen else toeplitz_rows(h, Nk)
        for ch in range(M):
            xx = x2[ch, idx]
            if Dd_pre is None or Dd.shape != Dd_pre.shape or not np.array_equal(Dd, Dd_pre):
                _, S, V = svd_full(Dd)
                Dd_pre = Dd
            if not legacy:  # this channel's factor (legacy: the last one, of the previous channel or segment)
                gamma = gammas[ch]
            gamma = optimal_smoothness_factor(V.T @ xx, np.zeros(Dd.shape[0]), S, mode, SmoothnessFactor, gamma,
                                              signorm[ch], *args, legacy=legacy)[0]
            g1[ch, idx] = gamma
            if np.isinf(gamma):
                # limit for lambda -> inf: projection onto the null space of D (as the adaptive
                # smoother); legacy: unfiltered
                s1[ch, idx] = xx if legacy else infinite_factor_limit(V.T @ xx, S, V, Dd.shape)
                gamma = 0.0
            else:
                s1[ch, idx] = np.linalg.solve(np.eye(Nk) + gamma * (Dd.T @ Dd), xx)
            gammas[ch] = gamma  # carried to the next segment of this channel

    # Second round, with the boundary conditions of the first round
    D_pre = None
    for k in range(len(knots) - 1):
        idx1 = np.arange(knots[k], knots[k + 1])
        Nk = len(idx1)
        Dd = D1 if Nk == wlen else toeplitz_rows(h, Nk + 2 * guard)
        D_l, D, D_r = Dd[:, :guard], Dd[:, guard:Dd.shape[1] - guard], Dd[:, Dd.shape[1] - guard:]
        il, ir = guard_indexes(idx1, guard, N)
        idx = idx1 - 1
        for ch in range(M):
            xx = x2[ch, idx]
            lv, rv = s1[ch, il - 1], s1[ch, ir - 1]
            b = D_l @ lv + D_r @ rv
            if D_pre is None or D.shape != D_pre.shape or not np.array_equal(D, D_pre):
                U, S, V = svd_full(D)
                D_pre = D
            if not legacy:
                gamma = gammas[ch]
            gamma = optimal_smoothness_factor(V.T @ xx, U.T @ b, S, mode, SmoothnessFactor, gamma, signorm[ch],
                                              *args, legacy=legacy)[0]
            g2[ch, idx] = gamma
            if np.isinf(gamma) and legacy:  # before 2026: unfiltered
                s2[ch, idx] = xx
                s3[ch, idx] = xx
                gamma = 0.0
                gammas[ch] = gamma
                continue
            if np.isinf(gamma):  # limit for lambda -> inf (D has full column rank): least squares of D y = -b
                s2[ch, idx] = -np.linalg.lstsq(D, b, rcond=None)[0]
                gamma = 0.0
            else:
                s2[ch, idx] = np.linalg.solve(np.eye(Nk) + gamma * (D.T @ D), xx - gamma * (D.T @ b))
            # Recursive filter of the fixed factor SmoothnessFactor: forward pass initialized by the
            # left boundary samples, backward pass (on the reversed output) by the right ones
            forward = _recursive_pass(p_causal, lv, xx)[::-1]
            s3[ch, idx] = _recursive_pass(p_causal, rv[::-1], forward)[::-1]
            gammas[ch] = gamma  # carried to the next segment of this channel
    if x.ndim == 1:
        s1, s2, s3 = s1[0], s2[0], s3[0]
    return s1, s2, s3, g1, g2
