"""
_fusion_blue_common - Shared parts of fusion_blue, fusion_blue_fit and fusion_blue_load: the calibration schema and
its checks, the usable-variance rule and the non-negative minimum-variance (BLUE) weights.

The calibration schema (version 1) is one plain JSON object per quantity, holding aggregate values only:

    schema_version  1
    quantity        str or None: what is fused (e.g. "qrs_onset")
    units           str or None: the units of the values and errors (e.g. "ms"); variances are in units^2
    reference       str or None: free text naming who or what the errors are measured against
    method_names    list of m distinct str: the methods, in the order of the columns of the values and errors
    bias            list of m numbers or null: the robust bias (median error) of each method (units)
    sd              list of m numbers or null: the robust SD of each method (units)
    cov             m lists of m numbers or null: the error covariance between the methods (units^2)
    mode            "covariance" (cov estimated from the complete records) or "univariate" (cov diagonal)
    n_records       list of m int: the records where each method gives a value
    n_covariance    int: the complete records left after the trimming (those the covariance uses)
    n_needed        int: the complete records needed for the covariance mode
    trim_sd         number: the trimming threshold of the fit (robust SDs)
    sd_floor        number or None: the floor of every SD in the fit (units), None when not floored
    provenance      {"dataset", "split", "oset_commit"}: str or None each

null stands for a value that could not be estimated (a method without any training value); it is read as NaN.

Revision History:
    2026: First release (ecg-diagnosis project: the fusion of ecg_delineate_fusion_bayes made generic); the tie test
          of the subset search is relative to the best variance; clearer wording of the univariate-calibration error
    2026-12-24: A subset whose covariance is singular (or whose solve is not finite and positive) is solved through
          the bordered (KKT) system of min w' S w subject to sum(w) = 1 with a pseudo-inverse, its variance
          recomputed as w' S w, instead of being skipped: a positive semidefinite covariance with a feasible
          zero-variance combination (two methods of errors e and -e) gets its minimum-variance weights (pre-release
          review, item 04)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import itertools
import numbers

import numpy as np

#: the version of the calibration schema written by fusion_blue_fit and read by fusion_blue and fusion_blue_load
SCHEMA_VERSION = 1
#: unitless numerical epsilon, used twice: in the weight test (a weight >= -WEIGHT_EPS counts as non-negative;
#: weights are unitless) and as a relative tolerance in the tie test (a subset replaces the best so far only when its
#: variance is below best * (1 - WEIGHT_EPS)), so that neither test depends on the units of the values
WEIGHT_EPS = 1e-12
#: count: the most methods of an exhaustive subset search (2^12 - 1 = 4095 subsets)
MAX_METHODS = 12
#: unitless: the most negative eigenvalue of a calibration's covariance (between the methods of usable variance),
#: relative to its largest variance, still taken as positive semidefinite (rounding of the stored entries)
PSD_RTOL = 1e-9
#: unitless: relative tolerance of the symmetry check of a calibration's covariance
SYMMETRY_RTOL = 1e-9
#: unitless: the largest |sum(w) - 1| accepted from the pseudo-inverse solve of a singular subset (the constraint
#: is then enforced exactly by dividing the weights by their sum); the same order as PSD_RTOL, the rounding that a
#: singular covariance carries
CONSTRAINT_RTOL = 1e-9
#: the modes of a calibration
MODES = ("covariance", "univariate")
#: the keys of a calibration and of its provenance
KEYS = ("schema_version", "quantity", "units", "reference", "method_names", "bias", "sd", "cov", "mode",
        "n_records", "n_covariance", "n_needed", "trim_sd", "sd_floor", "provenance")
PROVENANCE_KEYS = ("dataset", "split", "oset_commit")


class FusionCalibrationError(ValueError):
    """A calibration of fusion_blue that does not follow the schema (a ValueError)."""


def _usable_variance(v):
    """A variance the fusion can weight: finite and > 0 (a zero variance has no finite inverse-variance weight)."""
    return bool(np.isfinite(v) and v > 0)


def _blue_weights(S, idx=None):
    """Non-negative minimum-variance weights over the methods `idx` (indices into the covariance S): (weights over
    the methods of idx of usable variance as {index: weight}, fused variance); ({}, NaN) when none has a usable
    variance (finite and > 0).

    Every subset of those methods is tried; a subset counts when its minimum-variance weights (min w' S_sub w
    subject to sum(w) = 1) are all >= -WEIGHT_EPS (unitless) and its variance is finite and >= 0. Each subset is
    solved by np.linalg.solve (LU factorisation with partial pivoting, LAPACK gesv; the MATLAB port uses linsolve,
    also LU): w = S_sub^-1 1 / (1' S_sub^-1 1), variance 1 / (1' S_sub^-1 1). When that solve fails (a singular
    S_sub: the covariance is only positive semidefinite), 1' S_sub^-1 1 is not finite and positive, or the variance
    w' S_sub w recomputed from the weights differs from 1 / (1' S_sub^-1 1) by more than CONSTRAINT_RTOL times the
    largest variance of the subset (the LU solve of a numerically singular S_sub), the subset is
    solved through the bordered (KKT) system [S_sub / s, 1; 1', 0] [w; lambda] = [0; 1] with s the largest variance
    of the subset (unit-free) and the pseudo-inverse of the bordered matrix (its SVD, singular values up to
    (k + 1) eps times the largest set to zero: the minimum-norm solution, a minimiser of the convex problem); the
    constraint is checked (|sum(w) - 1| <= CONSTRAINT_RTOL, then w / sum(w)) and the variance recomputed from the
    weights as w' S_sub w (0 when rounding makes it negative). So two methods of errors e and -e get weights
    (0.5, 0.5) and variance 0. Ties: a subset replaces the best so far only when its variance is below
    best * (1 - WEIGHT_EPS), a relative tolerance, so the choice is the same in any units; within it the earlier
    subset of the enumeration wins: smaller subsets first, and within a size the lexicographic order of the
    positions in idx (itertools.combinations). When no subset counts (non-finite weights from both solves), the
    single method of smallest variance gets weight 1 (the first in idx on a tie). At most MAX_METHODS methods
    (ValueError above).

    Discarding the subsets with a negative weight keeps the fused estimate an interpolation of the methods'
    estimates: with two strongly correlated methods the unconstrained BLUE extrapolates beyond them, which amplifies
    any error of the calibration."""
    S = np.asarray(S, dtype=float)
    idx = list(range(S.shape[0])) if idx is None else list(idx)
    idx = [i for i in idx if _usable_variance(S[i, i])]
    if not idx:                 # nothing to weight
        return {}, float("nan")
    if len(idx) > MAX_METHODS:
        raise ValueError(f"fusion: {len(idx)} methods, at most {MAX_METHODS} (2^m - 1 subsets are searched)")
    # Exhaustive search over the subsets (2^m - 1; m is small): the BLUE of a subset is w = S_sub^-1 1 / (1' S_sub^-1
    # 1), with variance 1 / (1' S_sub^-1 1); the best subset with no negative weight wins, so that two strongly
    # correlated methods do not get an extrapolating negative weight.
    best = None
    for r in range(1, len(idx) + 1):
        for sub in itertools.combinations(idx, r):
            solved = _subset_weights(S[np.ix_(sub, sub)])
            if solved is None:
                continue
            w, var = solved
            if np.any(w < -WEIGHT_EPS):
                continue
            # Only a variance smaller by more than the relative WEIGHT_EPS replaces the best so far (the tie order
            # above); a relative tolerance keeps the choice independent of the units of the values.
            if best is None or var < best[1] * (1.0 - WEIGHT_EPS):
                best = (dict(zip(sub, w)), var)
    if best is None:            # degenerate S: the method of smallest variance (all of idx are finite)
        k = min(idx, key=lambda i: S[i, i])
        return {i: (1.0 if i == k else 0.0) for i in idx}, float(S[k, k])
    return {i: float(best[0].get(i, 0.0)) for i in idx}, float(best[1])


def _subset_weights(Ss):
    """(weights, variance) minimising w' Ss w subject to sum(w) = 1 for the covariance Ss of a subset (positive
    variances on its diagonal), or None when no finite solution is found; see _blue_weights."""
    k = Ss.shape[0]
    scale = float(np.max(np.diag(Ss)))
    try:
        a = np.linalg.solve(Ss, np.ones(k))
        tot = float(a.sum())
        # 1' S_sub^-1 1 must be finite and positive for a variance; the weights must be finite; and the variance
        # w' S_sub w recomputed from the weights must agree with 1 / tot (it does not when the LU solve of a
        # numerically singular S_sub returned rounding noise).
        if np.isfinite(tot) and tot > 0 and np.all(np.isfinite(a)):
            w = a / tot
            if abs(float(w @ Ss @ w) - 1.0 / tot) <= CONSTRAINT_RTOL * scale:
                return w, 1.0 / tot
    except np.linalg.LinAlgError:
        pass
    # Singular (positive semidefinite) Ss: the bordered system of the constrained problem, scaled to unit-free
    # entries, solved with its pseudo-inverse (minimum-norm solution).
    K = np.zeros((k + 1, k + 1))
    K[:k, :k] = Ss / scale
    K[:k, k] = 1.0
    K[k, :k] = 1.0
    b = np.zeros(k + 1)
    b[k] = 1.0
    U, sv, Vt = np.linalg.svd(K)
    keep = sv > (k + 1) * np.finfo(float).eps * sv[0]
    sol = Vt[keep].T @ ((U[:, keep].T @ b) / sv[keep])
    w = sol[:k]
    tot = float(w.sum())
    if not np.all(np.isfinite(w)) or abs(tot - 1.0) > CONSTRAINT_RTOL:
        return None
    w = w / tot
    var = float(w @ Ss @ w)
    if not np.isfinite(var):
        return None
    return w, max(var, 0.0)


def _is_number(x):
    """A real number (int or float, not bool)."""
    return isinstance(x, numbers.Real) and not isinstance(x, bool)


def _as_float(x):
    """A number of the schema as float; null (None) is NaN."""
    return np.nan if x is None else float(x)


def _numbers(v, m, what):
    """The list v of m numbers or nulls, as a float array (FusionCalibrationError otherwise)."""
    if not isinstance(v, (list, tuple)) or len(v) != m or not all(x is None or _is_number(x) for x in v):
        raise FusionCalibrationError(f"calibration: {what} must be a list of {m} numbers or null")
    return np.array([_as_float(x) for x in v], dtype=float)


def _runtime_parts(cal):
    """(method names, bias as float array (m,), covariance as float array (m, m)) of a calibration: the parts
    fusion_blue uses, checked (FusionCalibrationError otherwise). The other keys are not needed to fuse and are
    checked by fusion_blue_load."""
    if not isinstance(cal, dict):
        raise FusionCalibrationError(f"calibration: a dict expected, got {type(cal).__name__}")
    missing = [k for k in ("method_names", "bias", "cov") if k not in cal]
    if missing:
        raise FusionCalibrationError(f"calibration: missing {missing}")
    names = cal["method_names"]
    if (not isinstance(names, (list, tuple)) or not names or not all(isinstance(n, str) for n in names)
            or len(set(names)) != len(names)):
        raise FusionCalibrationError("calibration: method_names must be a non-empty list of distinct strings")
    m = len(names)
    bias = _numbers(cal["bias"], m, "bias")
    cov = cal["cov"]
    if not isinstance(cov, (list, tuple)) or len(cov) != m:
        raise FusionCalibrationError(f"calibration: cov must be {m} lists of {m} numbers or null")
    S = np.vstack([_numbers(row, m, "every row of cov") for row in cov])
    _check_cov(S)
    return list(names), bias, S


def _check_cov(S):
    """The checks of a covariance that fusion_blue relies on (FusionCalibrationError otherwise): symmetric (NaN
    entries compared as equal; within SYMMETRY_RTOL, for the rounding of a sample covariance) and finite between any
    two methods of usable variance (the fit never writes a NaN there: in covariance mode every entry comes from the
    complete records, in univariate mode the off-diagonal is 0)."""
    fin = np.isfinite(S) & np.isfinite(S.T)
    if not np.array_equal(np.isfinite(S), np.isfinite(S.T)) or np.any(
            np.abs(S[fin] - S.T[fin]) > SYMMETRY_RTOL * np.maximum(np.abs(S[fin]), np.abs(S.T[fin]))):
        raise FusionCalibrationError("calibration: cov must be symmetric")
    usable = np.array([_usable_variance(S[j, j]) for j in range(S.shape[0])], dtype=bool)
    if np.any(~np.isfinite(S[np.ix_(usable, usable)])):
        raise FusionCalibrationError("calibration: cov is not finite between two methods of usable variance")


def _check_schema(cal):
    """Check every key of a calibration against the schema (FusionCalibrationError at the first violation)."""
    _names, _bias, S = _runtime_parts(cal)
    m = S.shape[0]
    keys = set(cal)
    if keys != set(KEYS):
        raise FusionCalibrationError(f"calibration: missing keys {sorted(set(KEYS) - keys)}, unknown keys "
                                     f"{sorted(keys - set(KEYS))}")
    v = cal["schema_version"]
    if v != SCHEMA_VERSION or isinstance(v, bool):
        raise FusionCalibrationError(f"calibration: schema_version {v!r}, this OSET reads {SCHEMA_VERSION}")
    for k in ("quantity", "units", "reference"):
        if cal[k] is not None and not isinstance(cal[k], str):
            raise FusionCalibrationError(f"calibration: {k} must be a string or null")
    sd = _numbers(cal["sd"], m, "sd")
    if np.any(sd[np.isfinite(sd)] < 0):
        raise FusionCalibrationError("calibration: sd must not be negative")
    d = np.diag(S)
    if np.any(d[np.isfinite(d)] < 0):
        raise FusionCalibrationError("calibration: the variances (diagonal of cov) must not be negative")
    # Positive semidefinite between the methods of usable variance (symmetry and finiteness: _runtime_parts).
    usable = np.array([_usable_variance(S[j, j]) for j in range(m)], dtype=bool)
    if usable.any():
        Su = S[np.ix_(usable, usable)]
        if np.linalg.eigvalsh(Su).min() < -PSD_RTOL * np.max(np.diag(Su)):
            raise FusionCalibrationError("calibration: cov is not positive semidefinite")
    if cal["mode"] not in MODES:
        raise FusionCalibrationError(f"calibration: mode {cal['mode']!r} is not one of {list(MODES)}")
    if cal["mode"] == "univariate" and np.any(S[~np.eye(m, dtype=bool)] != 0):
        raise FusionCalibrationError("calibration: a univariate calibration must have a diagonal cov")
    n = cal["n_records"]
    if (not isinstance(n, (list, tuple)) or len(n) != m
            or not all(isinstance(x, numbers.Integral) and not isinstance(x, bool) and x >= 0 for x in n)):
        raise FusionCalibrationError(f"calibration: n_records must be a list of {m} non-negative integers")
    for k in ("n_covariance", "n_needed"):
        x = cal[k]
        if not isinstance(x, numbers.Integral) or isinstance(x, bool) or x < 0:
            raise FusionCalibrationError(f"calibration: {k} must be a non-negative integer")
    # The mode follows from the counts, as fusion_blue_fit chooses it.
    if (cal["mode"] == "covariance") != (m > 1 and cal["n_covariance"] >= max(cal["n_needed"], m + 1)):
        raise FusionCalibrationError(f"calibration: mode {cal['mode']!r} does not follow from n_covariance "
                                     f"{cal['n_covariance']} and n_needed {cal['n_needed']} ({m} methods)")
    if not _is_number(cal["trim_sd"]) or not (np.isfinite(cal["trim_sd"]) and cal["trim_sd"] > 0):
        raise FusionCalibrationError("calibration: trim_sd must be a finite positive number")
    if cal["sd_floor"] is not None and (not _is_number(cal["sd_floor"])
                                        or not (np.isfinite(cal["sd_floor"]) and cal["sd_floor"] >= 0)):
        raise FusionCalibrationError("calibration: sd_floor must be a finite non-negative number or null")
    p = cal["provenance"]
    if not isinstance(p, dict) or set(p) != set(PROVENANCE_KEYS) or not all(
            x is None or isinstance(x, str) for x in p.values()):
        raise FusionCalibrationError(f"calibration: provenance must hold exactly {list(PROVENANCE_KEYS)}, "
                                     "each a string or null")
