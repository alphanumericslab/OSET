"""
optimal_smoothness_factor - Smoothness factor selection for the piece-wise Tikhonov regularization
ECG filter (fixed, bisection, naive adaptive and L-curve modes).

Revision History:
    2015: First release
    2023: Documented and renamed from deprecated version OptimalSmoothnessFactor
    2026: Python port. The L-curve modes (6, 7) minimize L_curveC + L_curveE (they minimized
        L_curveC + L_curveC; fix by the maintainer) and raise a clear error when
        LCurveSweepLength < 1. Modes 4 and 5 return cc, ee (the costs at the returned factor) and
        zero L-curves (they returned None). Mode 1 evaluates cc and ee at the returned factor
        (gamma and lambda were interchanged); the factor is unchanged. Mode 5 returns
        lambda = 1/gamma, as the other gamma modes (1, 3, 7) do (it returned gamma, so that a
        segment with more energy was smoothed more, the opposite of mode 4), and modes 4 and 5
        apply the forgetting factor only when penalty_factor0 is finite (an infinite previous
        factor gave NaN for all later segments); new keyword legacy (default False) keeps the
        former behavior of both.
        A zero singular value in ss (a component in the null space of D, e.g. the DC term of a
        DCT basis) no longer makes the fidelity cost NaN at gamma = 0 (0/0): it contributes 0, so
        the bisection of modes 3 and 7 converges to the discrepancy factor (with a NaN it
        returned gamma = 1, lambda = 1, whatever the noise level).
    2026 (v5.1.0): The smoothness cost includes the components of bb beyond the singular values
        (the part of b outside the range of a tall D, as in the second round of the segment-wise
        smoothers): it was omitted, so that cc/ee and the L-curves were too small and modes 2 and
        6 stopped at a factor whose true cost exceeded the target. The smoothness cost at
        lambda = inf is the finite limit (it was NaN with a zero singular value). A target of
        modes 2 and 6 that no factor can reach (not above the irreducible cost) is applied to the
        reducible part of the cost, and the bracket expansion is limited to MAX_ITERATION
        decades. The trailing arguments have
        defaults (they were declared optional but failed when omitted); signorm is required in
        modes 4 and 5 (named error); LCurveSweepFator is renamed LCurveSweepFactor (the former
        keyword is kept as an alias). Zero-energy convention of modes 4 and 5 (the ratio was
        0/0 = NaN); the forgetting factor no longer gives NaN (0*inf) for an infinite new factor.

Authors:
    Reza Sameni, 2015-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import empty, linspace


def _trim(x, b, s):
    """Common leading part of the three vectors (the components that the costs depend on)."""
    n = min(len(x), len(b), len(s))
    return x[:n], b[:n], s[:n]


def _cost_gamma(x, b, s, sigma2, gamma):
    """Fidelity cost ||x - y||^2 at gamma = 1/lambda in the SVD coordinates of D, minus sigma2.

    A zero singular value (a component in the null space of D, not penalized) contributes 0 at
    gamma = 0 (x - y = 0 there), instead of 0/0; gamma = inf (lambda = 0, y = x) gives 0.
    """
    x, b, s = _trim(x, b, s)
    if np.isinf(gamma):
        return 0.0 - sigma2
    num, den = s**2 * x + s * b, gamma + s**2
    r = np.divide(num, den, out=np.zeros_like(num, dtype=float), where=den != 0)
    return np.sum(r**2) - sigma2


def _cost_lambda(x, b_full, s, epsilon2, lam):
    """Smoothness cost ||D y + b||^2 at lambda in the SVD coordinates of D, minus epsilon2.

    The paired components contribute ((s*x + b)/(1 + lambda*s^2))^2: b^2 for a zero singular value
    (whatever lambda), and 0 at lambda = inf for a nonzero one. The entries of b beyond the paired
    ones (the part of b outside the range of a tall D, which no y can cancel) add their squared
    norm, a constant: the boundary residual.
    """
    x, b, s = _trim(x, b_full, s)
    den = np.ones(len(s))
    nz = s != 0
    den[nz] = 1 + lam * s[nz] ** 2
    return np.sum(((s * x + b) / den) ** 2) + np.sum(b_full[len(s):] ** 2) - epsilon2


def _bisect(cost, target, p0, accuracy, max_iter):
    """Root of the decreasing cost(target, p) in p >= 0 (modes 2, 3, 6, 7).

    When the target cannot be reached (the cost is still non-negative in the limit p -> inf: the
    target is not above the irreducible cost), the target is applied to the reducible part of the
    cost (the cost minus the irreducible cost); inf for a target <= 0. Returns 0 when the cost is
    already non-positive at p = 0; otherwise the bracket starts at [0, p0] (or [0, 1] when p0 is infinite or below the
    accuracy), is expanded by decades (at most max_iter times; inf if the root is still not
    bracketed) and is bisected to the accuracy or the iteration limit.
    """
    c_inf = cost(target, np.inf)
    if c_inf >= 0:
        if target <= 0:
            return np.float64(np.inf)
        full, irreducible = cost, c_inf + target
        cost = lambda t, p: full(t, p) - irreducible  # the target applies to the reducible part
    if cost(target, 0) <= 0:
        return np.float64(0.0)  # 1/0 -> inf downstream, as in MATLAB
    lo = 0.0
    hi = 1.0 if np.isinf(p0) or p0 < accuracy else p0
    it = 0
    while cost(target, hi) > 0:
        if it >= max_iter:
            return np.float64(np.inf)
        lo, hi = hi, 10 * hi
        it += 1
    it = 0
    while abs(hi - lo) > accuracy and it < max_iter:
        mid = (lo + hi) / 2
        if cost(target, lo) * cost(target, mid) <= 0:
            hi = mid
        else:
            lo = mid
        it += 1
    return np.float64((lo + hi) / 2)


def optimal_smoothness_factor(xx, bb, ss, mode, SmoothnessFactor, penalty_factor0=None,
                              signorm=None, ACCURACY=None, MAX_ITERATION=None,
                              FORGETTING_FACTOR=None, LCurveSweepLength=None,
                              LCurveSweepFactor=None, legacy=False, LCurveSweepFator=None):
    """Optimal smoothness factor of a piece-wise Tikhonov regularization (smoothness-prior) filter.

    Used by the segment-wise smoothness-prior ECG denoisers (ecg_den_seg_wise_smoother_adaptive,
    ecg_den_seg_wise_smoother_filtfilt) to select, segment by segment, the factor lambda of

        y = argmin ||x - y||^2 + lambda * ||D y + b||^2,

    where D is a finite-difference (smoothness) matrix and b carries the boundary conditions from
    the neighboring segments. With the SVD D = U S V', the problem is diagonal in the rotated
    coordinates xx = V'x, bb = U'b and the singular values ss of D: for any lambda
    (gamma = 1/lambda) the smoothness and fidelity costs are the sums

        ||D y + b||^2 = sum(((ss*xx + bb) / (1 + lambda*ss^2))^2) + sum(bb_r^2),
        ||x - y||^2   = sum(((ss^2*xx + ss*bb) / (gamma + ss^2))^2),

    over the paired components, where bb_r are the entries of bb beyond the singular values (the
    part of b outside the range of a tall D, e.g. the second round of the segment-wise smoothers,
    where the guard samples add rows to D): no y can cancel them, so their squared norm, the
    boundary residual, is a constant part of the smoothness cost. The costs are thus evaluated
    without solving the linear system. The factor is chosen according to
    mode: fixed factor (modes 0, 1); constrained least squares (modes 2, 3), the factor for which
    the smoothness cost equals SmoothnessFactor (mode 2) or the fidelity cost equals
    N*SmoothnessFactor, i.e. a known noise variance per sample (mode 3, discrepancy principle),
    found by bisection since both costs are monotonic in the factor; naive adaptation (modes 4,
    5), the factor scaled by the ratio of the signal RMS (signorm) to the segment RMS, so
    high-energy segments (e.g. QRS complexes) are smoothed less; L-curve (modes 6, 7), starting
    from the bisection solution of mode 2 or 3, the factor that minimizes the sum of the two costs
    on a linear sweep around it. A forgetting factor blends the new factor with the previous
    segment's factor (penalty_factor0), which limits abrupt changes between segments.

    Parameters
    ----------
    xx : array_like
        Segment rotated by the right singular vectors of D (V'x, vector; any amplitude unit, the
        units of x).
    bb : array_like
        Boundary term rotated by the left singular vectors of D (U'b with the full U, vector;
        zeros without boundary conditions). For a tall D it is longer than ss: its entries beyond
        the singular values are the boundary residual of the smoothness cost.
    ss : array_like
        Singular values of D (vector; zero values allowed: the components in the null space of D
        are not smoothed).
    mode : int
        Mode of operation (0 to 7); SmoothnessFactor means:

        - 0: lambda (fixed smoothness penalty).
        - 1: gamma (fixed fidelity penalty); lambda = 1/gamma.
        - 2: epsilon^2, the target smoothness cost ||D y + b||^2 (bisection on lambda).
        - 3: sigma^2, the noise variance per sample; target fidelity cost ||x - y||^2 = N*sigma^2
          (bisection on gamma).
        - 4: naive lambda adaptation: lambda = SmoothnessFactor * signorm / rms(xx) (a segment
          with more energy is smoothed less).
        - 5: naive gamma adaptation: gamma = SmoothnessFactor * rms(xx) / signorm and
          lambda = 1/gamma (as mode 1, SmoothnessFactor is gamma; mode 5 with SmoothnessFactor = g
          equals mode 4 with SmoothnessFactor = 1/g).
        - 6: as mode 2, then the lambda minimizing the sum of the costs on a sweep of
          LCurveSweepLength points over [lambda/LCurveSweepFactor, LCurveSweepFactor*lambda].
        - 7: as mode 3, then the same sweep on gamma.
    SmoothnessFactor : float
        The user-specified smoothness factor (see mode): dimensionless in modes 0, 1, 4 and 5
        (for a finite-difference D), (units of x)^2 in modes 2, 3, 6 and 7 (mode 2 and 6: units of
        D*x squared for another D).
    penalty_factor0 : float, optional
        Factor of the previous segment (None or inf if none); used by the forgetting factor and
        as the initial bisection bracket. Default inf.
    signorm : float, optional
        RMS level of the whole signal (units of x), the reference of modes 4 and 5; required in
        these modes (ValueError when missing), not used in the others.
    ACCURACY : float, optional
        Convergence accuracy of the bisection (on the factor). Default 1e-8.
    MAX_ITERATION : int, optional
        Maximum number of bisection iterations, and of decades of the bracket expansion.
        Default 250.
    FORGETTING_FACTOR : float, optional
        Forgetting factor, 0 to 1 (1: no memory; 0: the previous factor is kept): the returned
        factor is FORGETTING_FACTOR*factor + (1 - FORGETTING_FACTOR)*penalty_factor0 when
        penalty_factor0 is finite (not applied in modes 0 and 1). Default 1.
    LCurveSweepLength : int, optional
        Number of points of the L-curve sweep (modes 6 and 7 need >= 1). Default 0 (no sweep:
        empty L-curves).
    LCurveSweepFactor : float, optional
        Range factor of the L-curve sweep (> 1). Default 25.
    legacy : bool, optional
        True returns, in mode 5, gamma itself as the factor (the implementation before 2026:
        lambda = SmoothnessFactor * rms(xx) / signorm, which smooths a segment with more energy
        more), and, in modes 4 and 5, applies the forgetting factor also when penalty_factor0 is
        infinite (NaN for FORGETTING_FACTOR = 1). Other modes are not affected. Default False.
    LCurveSweepFator : float, optional
        Former (misspelt) name of LCurveSweepFactor, kept as a keyword alias; give only one.

    Returns
    -------
    penalty_factor : float
        Selected penalty factor; the segment-wise smoothers use it in all modes as the lambda of
        y = argmin ||x - y||^2 + lambda*||D*y + b||^2. Inf means maximal smoothing (gamma = 0).
        Dimensionless (for a finite-difference D).
    cc, ee : float
        Lambda modes (0, 2, 4, 6): cc is the smoothness cost |D*y + b|^2 and ee the fidelity cost
        |x - y|^2. Gamma modes (1, 3, 5, 7): cc is the fidelity cost per sample |x - y|^2/N and ee
        the smoothness cost. They are evaluated at the returned factor in modes 0, 1, 4 and 5, and
        at the bisection solution (before the forgetting factor and the L-curve selection) in
        modes 2, 3, 6 and 7. cc and ee are in (units of x)^2.
    L_curveC, L_curveE : ndarray
        The costs cc and ee along the L-curve sweep (LCurveSweepLength values, empty for
        LCurveSweepLength = 0; zeros in modes 0, 1, 4 and 5).

    Raises
    ------
    ValueError
        Modes 6 and 7 with LCurveSweepLength < 1 (the factor is selected on the sweep), modes 4
        and 5 without signorm, or an invalid mode.

    Notes
    -----
    In modes 2 and 6, a segment already smoother than the target gives lambda = 0 (no smoothing).
    A target that no factor can reach, i.e. not above the irreducible smoothness cost (the
    boundary residual plus bb^2 on the zero singular values, the value of the cost at
    lambda = inf), is applied to the reducible part of the cost instead: the factor for which
    the smoothness cost minus the irreducible cost equals SmoothnessFactor (the factor selected
    before v5.1.0, which keeps a segment between steep boundary samples, e.g. a QRS complex,
    from being smoothed maximally); the returned cc is the complete cost, above the target. A
    target <= 0 gives lambda = inf. In modes 3 and 7, a segment whose maximal smoothing already meets the noise
    target gives gamma = 0 (lambda = inf), and a zero noise target gives gamma = inf (lambda = 0).
    A root beyond MAX_ITERATION decades of the initial bracket is also returned as inf.

    At lambda = inf the costs are the limits of the finite-lambda costs: the smoothness cost is
    the irreducible cost above (the components on the nonzero singular values vanish) and the
    fidelity cost is evaluated at gamma = 0. With a sweep centered on an infinite factor, all the
    sweep points are inf.

    Zero-energy convention of modes 4 and 5: for a segment of zero energy (norm(xx) = 0) the
    ratio signorm/rms(xx) is infinite, i.e. lambda = inf (maximal smoothing); when signorm is
    also zero (an all-zero signal) the ratio is taken as 1, i.e. lambda = SmoothnessFactor in
    mode 4 and 1/SmoothnessFactor in mode 5 (the smoothers return a zero waveform and zero costs
    for it, whatever the factor). With the forgetting factor, an infinite new factor stays
    infinite for FORGETTING_FACTOR > 0 and the previous factor is kept for FORGETTING_FACTOR = 0.

    References
    ----------
    Sameni, R. (2017). Online filtering using piecewise smoothness priors: Application to normal
    and abnormal electrocardiogram denoising. Signal Processing, 133, 52-63.
    https://doi.org/10.1016/j.sigpro.2016.10.019
    """
    if LCurveSweepFator is not None:
        if LCurveSweepFactor is not None:
            raise ValueError("Give LCurveSweepFactor or its former name LCurveSweepFator, not both")
        LCurveSweepFactor = LCurveSweepFator
    ACCURACY = 1e-8 if empty(ACCURACY) else ACCURACY
    MAX_ITERATION = 250 if empty(MAX_ITERATION) else MAX_ITERATION
    FORGETTING_FACTOR = 1.0 if empty(FORGETTING_FACTOR) else FORGETTING_FACTOR
    LCurveSweepLength = 0 if empty(LCurveSweepLength) else int(LCurveSweepLength)
    LCurveSweepFactor = 25 if empty(LCurveSweepFactor) else LCurveSweepFactor
    if mode in (4, 5) and empty(signorm):
        raise ValueError("Modes 4 and 5 need signorm (the RMS level of the whole signal)")
    with np.errstate(divide="ignore", invalid="ignore"):
        return _osf(np.asarray(xx, dtype=float).ravel(), np.asarray(bb, dtype=float).ravel(),
                    np.asarray(ss, dtype=float).ravel(), mode, SmoothnessFactor,
                    np.float64(np.inf if empty(penalty_factor0) else penalty_factor0), signorm,
                    ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, LCurveSweepLength,
                    LCurveSweepFactor, bool(legacy))


def _osf(xx, bb, ss, mode, SmoothnessFactor, penalty_factor0, signorm, ACCURACY,
         MAX_ITERATION, FORGETTING_FACTOR, LCurveSweepLength, LCurveSweepFactor, legacy):
    """Mode dispatch of optimal_smoothness_factor on 1-D float inputs (inf for no previous factor).

    Returns (penalty_factor, cc, ee, L_curveC, L_curveE) as documented in the public function.
    """
    p0, ff, n = penalty_factor0, FORGETTING_FACTOR, len(xx)
    zeros = np.zeros(LCurveSweepLength)
    lam_cost = lambda e2, lam: _cost_lambda(xx, bb, ss, e2, lam)
    gam_cost = lambda s2, gam: _cost_gamma(xx, bb, ss, s2, gam)

    def sweep_points(c):
        # Linear sweep around the factor c; all points inf for an infinite factor
        if np.isinf(c):
            return np.full(LCurveSweepLength, np.inf)
        return linspace(c / LCurveSweepFactor, LCurveSweepFactor * c, LCurveSweepLength)

    def sweep_lambda(lam):
        sw = sweep_points(lam)
        return sw, np.array([lam_cost(0, v) for v in sw]), np.array([gam_cost(0, 1 / v) for v in sw])

    def sweep_gamma(gam):
        sw = sweep_points(gam)
        return sw, np.array([gam_cost(0, v) / n for v in sw]), np.array([lam_cost(0, 1 / v) for v in sw])

    # Forgetting factor: blend with the previous segment's factor when it is finite (ff = 0 keeps
    # the previous factor, also for an infinite new one: not 0*inf)
    def forget(p, always=False):
        if np.isinf(p0) and not always:
            return p
        if always:  # legacy: the plain blend (NaN for inf - inf or 0*inf)
            return np.float64(ff * p + (1 - ff) * p0)
        return np.float64(p0 if ff == 0 else ff * p + (1 - ff) * p0)

    if mode == 0:
        pf = np.float64(SmoothnessFactor)
        return pf, lam_cost(0, pf), gam_cost(0, 1 / pf), zeros, zeros.copy()
    if mode == 1:
        pf = 1 / np.float64(SmoothnessFactor)
        # Costs at the returned factor: gamma = SmoothnessFactor, lambda = pf
        return pf, gam_cost(0, SmoothnessFactor) / n, lam_cost(0, pf), zeros, zeros.copy()
    if mode in (6, 7) and LCurveSweepLength < 1:
        raise ValueError("Modes 6 and 7 need LCurveSweepLength >= 1")
    # Bisection on lambda (smoothness cost = SmoothnessFactor); mode 6 then takes the factor of the
    # sweep with the smallest total (smoothness + fidelity) cost
    if mode in (2, 6):
        lam = _bisect(lam_cost, SmoothnessFactor, p0, ACCURACY, MAX_ITERATION)
        sw, LC, LE = sweep_lambda(lam)
        if mode == 2:
            pf = forget(lam)
        else:
            pf = forget(sw[int(np.argmin(LC + LE))])
        return pf, lam_cost(0, lam), gam_cost(0, 1 / lam), LC, LE
    # Bisection on gamma (fidelity cost = N * SmoothnessFactor); mode 7 then sweeps gamma
    if mode in (3, 7):
        gam = _bisect(gam_cost, n * SmoothnessFactor, p0, ACCURACY, MAX_ITERATION)
        sw, LC, LE = sweep_gamma(gam)
        pf = forget(1 / gam) if mode == 3 else forget(1 / sw[int(np.argmin(LC + LE))])
        return pf, gam_cost(0, gam) / n, lam_cost(0, 1 / gam), LC, LE
    # Naive adaptation: lambda scaled by signorm / rms(xx) (mode 4), gamma by rms(xx) / signorm
    # (mode 5). Zero-energy convention: a ratio of 1 when both the segment and the signal are zero
    # (0/0); a zero segment of a nonzero signal gives lambda = inf
    if mode in (4, 5):
        nrm = np.linalg.norm(xx)
        zero_energy = (nrm == 0 and signorm == 0) and not legacy
    if mode == 4:
        pf = np.float64(SmoothnessFactor) if zero_energy else signorm * np.sqrt(n) / nrm * SmoothnessFactor
        pf = forget(pf, always=legacy)  # legacy: also with an infinite previous factor (NaN)
        return pf, lam_cost(0, pf), gam_cost(0, 1 / pf), zeros, zeros.copy()
    if mode == 5:
        # gamma0 * rms / signorm
        gam = np.float64(SmoothnessFactor) if zero_energy else 1 / signorm * np.sqrt(1 / n) * nrm * SmoothnessFactor
        pf = gam if legacy else 1 / np.float64(gam)  # legacy: gamma itself used as lambda
        pf = forget(pf, always=legacy)  # legacy: also with an infinite previous factor (NaN)
        return pf, gam_cost(0, 1 / pf) / n, lam_cost(0, pf), zeros, zeros.copy()
    raise ValueError("Invalid mode")
