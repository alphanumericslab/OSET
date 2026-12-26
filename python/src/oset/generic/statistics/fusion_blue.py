"""
fusion_blue - Bias-corrected, non-negative minimum-variance (BLUE) fusion of several methods' estimates of one
quantity, with an optional outlier gate.

Method k gives the estimate x_k of a quantity whose true value is t, with error e_k = x_k - t of bias b_k and error
covariance S (between the methods), both learned on training data by fusion_blue_fit. The bias-corrected estimates
y_k = x_k - b_k are fused as y = sum_k w_k y_k with the minimum-variance weights w = S^-1 1 / (1' S^-1 1), of fused
variance 1 / (1' S^-1 1): the best linear unbiased estimate (BLUE; Aitken 1936; for correlated estimates of one
physical quantity, Lyons et al. 1988). This closed form holds for a nonsingular S; a singular S is solved as a
constrained problem (step 3 below). With a diagonal S (all cross-covariances zero) these are the inverse-variance
weights w_k = (1 / var_k) / sum_j (1 / var_j). There is no prior on t, hence the name; with Gaussian errors and a flat prior on t, the BLUE is also the Bayesian posterior mean of t, which is why the ECG
wrapper built on it (oset.ecg.delineation.ecg_delineate_fusion_bayes) keeps the name "bayes" for API stability.

Per observation (one row of values):

1. Present methods: those with a finite value, a finite bias and a usable variance (finite and > 0; a zero
   variance has no finite inverse-variance weight and a NaN one no weight at all). With none, the quantity is not
   estimated (NaN).
2. Outlier gate (optional, before the weights): when at least `gate_min_methods` methods are present, a method
   whose corrected estimate y_k lies farther than `gate` from the median of the corrected estimates is left out
   (a median of fewer methods cannot single out an outlier). When the gate leaves out every method, the quantity
   is not estimated (NaN) and the event "all methods gated out" is recorded. With gate_min_methods = 2 and two
   methods present the median is their midpoint, so the gate is all or nothing: both are kept or both are left
   out (e.g. corrected estimates 0 and 100 with gate 5).
3. Non-negative weights over the methods left: every subset of them is tried (2^m - 1 subsets; at most 12
   methods, 4095 subsets), each solved by np.linalg.solve (LU factorization with partial pivoting, LAPACK gesv; the
   MATLAB port uses linsolve, also LU), and the subset whose minimum-variance weights (min w' S w subject to
   sum(w) = 1) are all >= -WEIGHT_EPS (unitless) with the smallest fused variance
   wins, so that a method strongly correlated with another does not get a negative, extrapolating weight. A subset
   whose covariance is singular (positive semidefinite only, e.g. two methods of errors e and -e) is solved through
   the bordered (KKT) system of that problem with a pseudo-inverse, its variance recomputed from the weights as
   w' S w; so a feasible zero-variance combination is found (weights 0.5 and 0.5, variance 0, for e and -e). Ties:
   a subset replaces the best so far only when its variance is below best * (1 - WEIGHT_EPS) (WEIGHT_EPS = 1e-12,
   a relative tolerance, so the weights do not depend on the units of the values: the same data in s and in ms
   give the same weights), so within it the first subset of the enumeration wins: smaller subsets first, and
   within a size the lexicographic order of the method positions (itertools.combinations over the methods left,
   in calibration order). The methods left that are not in the winning subset get weight 0.
4. Degenerate fallback: when no subset qualifies (non-finite weights from both solves), the single method of
   smallest variance gets weight 1 (the first on a tie). With every present method of usable variance a single
   method always qualifies (a variance so small that 1 / variance overflows is solved through the scaled bordered
   system), so this branch is a safeguard.

The estimate is accumulated method by method in calibration order, est = sum_k w_k y_k, over the methods left by
the gate (weight 0 included), so that it is reproducible bit for bit.

Revision History:
    2026: First release (ecg-diagnosis project: the fusion of ecg_delineate_fusion_bayes made generic); the tie
          test of the subset search is relative to the best variance, so the weights are unit-free
    2026-12-24: A singular (positive semidefinite) subset covariance is solved through the bordered (KKT) system
          with a pseudo-inverse instead of being skipped, so a feasible zero-variance combination is found

    2026 (v5.1.0): Help: the closed-form weights are stated for a nonsingular covariance.

Authors:
    Reza Sameni, 2026

References:
    Aitken AC. On least squares and linear combination of observations. Proc R Soc Edinb 1936;55:42-48.
    doi:10.1017/S0370164600014346
    Lyons L, Gibaut D, Clifford P. How to combine correlated estimates of a single physical quantity. Nucl Instrum
    Methods Phys Res A 1988;270(1):110-117. doi:10.1016/0168-9002(88)90018-6

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np

from ._fusion_blue_common import MAX_METHODS, _blue_weights, _runtime_parts, _usable_variance

#: the event recorded when the outlier gate leaves out every method of an observation
GATED_OUT_EVENT = "all methods gated out"


def fusion_blue(values, calibration, gate=None, gate_min_methods=3):
    """Bias-corrected, non-negative minimum-variance fusion of several methods' estimates, vectorized.

    Parameters
    ----------
    values : array_like
        The methods' estimates, in the units of the calibration; NaN (or a non-finite value) where a method gives
        nothing. A 1-D array is one observation over the methods (m,); a 2-D array is observations x methods
        (n, m) (with one method, pass (n, 1)). The columns are matched to the calibration's method_names by
        position. At most 12 methods (ValueError above: 2^m - 1 subsets are searched).
    calibration : dict
        A calibration of the schema of fusion_blue_fit (from fusion_blue_fit or fusion_blue_load). Only
        method_names, bias and cov are used here (null is NaN); they are checked, with a symmetric cov that is
        finite between any two methods of usable variance (oset.generic.statistics.FusionCalibrationError, a
        ValueError, otherwise). A method with a non-finite bias or a variance that is not finite and > 0 is never
        used.
    gate : float or None, default None
        Outlier gate (units of the values, finite and > 0): a method farther than this from the median of the
        bias-corrected estimates is left out. None: no gate.
    gate_min_methods : int, default 3
        Fewest present methods (count, >= 1) for the gate to apply (2: all or nothing, see the module docstring).

    Returns
    -------
    estimate : float or ndarray
        The fused value (units of the values), NaN when nothing is estimated (no present method, or every method
        gated out); a float for a vector `values`, an (n,) array for a matrix.
    weights : ndarray
        The weights, of the shape of `values`; 0 for the methods not used. The weights of an estimated observation
        are non-negative and sum to 1 (up to rounding).
    info : dict
        Per observation (arrays of the shape of `values`, or (n,) / lists of n entries; for a vector `values` the
        entries of the one observation):
        "present" (bool): the method gives a value and has a finite bias and a usable variance;
        "gated" (bool): the method is present and left out by the gate;
        "used" (bool): the methods the weights are computed over (present, not gated; a used method may get
        weight 0 when the non-negative subset leaves it out);
        "variance" (float): the fused variance (units^2), NaN when not estimated;
        "events" (list of str): the gate events ("all methods gated out").

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026
    """
    _names, bias, S = _runtime_parts(calibration)
    m = bias.size
    x = np.asarray(values, dtype=float)
    vector = x.ndim == 1
    X = x[None, :] if vector else x
    if X.ndim != 2 or X.shape[1] != m:
        raise ValueError(f"values: {m} methods (columns) expected by the calibration, got shape {x.shape}")
    if m > MAX_METHODS:
        raise ValueError(f"calibration: {m} methods, at most {MAX_METHODS} (2^m - 1 subsets are searched)")
    if gate is not None and (not isinstance(gate, numbers.Real) or isinstance(gate, bool)):
        raise TypeError(f"gate: {gate!r} is not a number or None")
    if gate is not None and not (np.isfinite(gate) and gate > 0):
        raise ValueError(f"gate: {gate!r} is not finite and > 0")
    if not isinstance(gate_min_methods, numbers.Integral) or isinstance(gate_min_methods, bool):
        raise TypeError(f"gate_min_methods: {gate_min_methods!r} is not an integer")
    if gate_min_methods < 1:
        raise ValueError(f"gate_min_methods: {gate_min_methods!r} is not >= 1")
    n = X.shape[0]
    # Step 1: the methods the calibration can weight (finite bias, usable variance), then those giving a value.
    calibrated = np.isfinite(bias) & np.array([_usable_variance(S[j, j]) for j in range(m)], dtype=bool)
    present = np.isfinite(X) & calibrated
    Y = X - bias                                     # bias-corrected estimates (NaN where absent)
    gated = np.zeros_like(present)
    events = [[] for _ in range(n)]
    # Step 2: the outlier gate, row by row, around the median of the present corrected estimates.
    if gate is not None:
        for i in range(n):
            if present[i].sum() >= gate_min_methods:
                med = float(np.median(Y[i, present[i]]))
                gated[i] = present[i] & ~(np.abs(Y[i] - med) <= gate)
                if not np.any(present[i] & ~gated[i]):
                    events[i].append(GATED_OUT_EVENT)
    used = present & ~gated
    # Step 3: the non-negative BLUE weights depend only on the set of methods used: one search per distinct set.
    W = np.zeros((n, m))
    var = np.full(n, np.nan)
    cache = {}
    for i in range(n):
        idx = tuple(np.flatnonzero(used[i]))
        if not idx:
            continue
        if idx not in cache:
            cache[idx] = _blue_weights(S, idx)
        w, v = cache[idx]
        W[i, list(idx)] = [w[j] for j in idx]
        var[i] = v
    # The estimate, accumulated in calibration order over the methods used (x + 0.0 leaves x unchanged).
    est = np.zeros(n)
    for j in range(m):
        est = est + np.where(used[:, j], W[:, j] * np.where(used[:, j], Y[:, j], 0.0), 0.0)
    est[~used.any(axis=1)] = np.nan                 # nothing estimated
    info = {"present": present, "gated": gated, "used": used, "variance": var, "events": events}
    if vector:
        return float(est[0]), W[0], {k: (v[0] if k != "variance" else float(v[0])) for k, v in info.items()}
    return est, W, info

