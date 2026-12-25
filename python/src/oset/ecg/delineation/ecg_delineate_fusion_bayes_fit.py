"""
ecg_delineate_fusion_bayes_fit - Calibration of one fiducial point of the Bayesian fusion of delineators
(ecg_delineate_fusion_bayes) from the training errors of its methods.

The fit is the generic fusion_blue_fit (oset.generic.statistics), with the ECG floor of the SDs: robust bias
(median) and SD (1.4826 x the median absolute deviation) of each method over its own records, each SD at least
2 / sqrt(6) ms (the sampling floor of a point against a reference quantized at 500 Hz); the error covariance of
the records where all methods give the point and whose errors lie within `trim_sd` SDs of their medians, its
diagonal floored at the squared floor, when there are at least `per_entry` such records per entry of the
covariance; otherwise the robust variances alone. This function puts the result in the layout of the calibration
files of ecg_delineate_fusion_bayes (by method name, ms, rounded to 3 decimals), with, for information, the
correlations, the non-negative minimum-variance weights of all methods together and their fused SD. The method
and the details of the fit are in the docstrings of ecg_delineate_fusion_bayes and fusion_blue_fit.

Revision History:
    2026: First release (ecg-diagnosis project); moved to OSET, in its own module
    2026: Rebuilt on the generic fusion_blue_fit (oset.generic.statistics); outputs bitwise unchanged
    2026: Every method is a key of the stored weights (0 without a usable variance); it was left out

Authors:
    Reza Sameni, 2026

References:
    Aitken AC. On least squares and linear combination of observations. Proc R Soc Edinb 1936;55:42-48.
    doi:10.1017/S0370164600014346

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.delineation.ecg_delineate_fusion_bayes import PER_ENTRY, SD_FLOOR_MS, TRIM_SD
from oset.generic.statistics import fusion_blue_fit
from oset.generic.statistics._fusion_blue_common import _blue_weights, _usable_variance

#: decimals of the stored bias, SD, covariance and correlation (ms, ms^2, unitless) and of the stored weights
DECIMALS = 3
WEIGHT_DECIMALS = 4


def _float(v):
    """A value of the generic calibration as float (null is NaN)."""
    return np.nan if v is None else float(v)


def _information_weights(S):
    """(weights {index: weight}, fused variance) of all methods together, for information: the non-negative BLUE
    weights of fusion_blue; when no method has a usable variance (no training records, or an unfloored SD of 0),
    the method of smallest variance gets weight 1 (the first non-NaN one; the first when all are NaN), as the
    calibration files have always stored it."""
    if any(_usable_variance(S[i, i]) for i in range(S.shape[0])):
        return _blue_weights(S)
    d = np.diag(S)
    k = int(np.nanargmin(d)) if np.isfinite(d).any() else 0
    return {i: (1.0 if i == k else 0.0) for i in range(S.shape[0])}, float(S[k, k])


def ecg_delineate_fusion_bayes_fit(errors, methods, per_entry=PER_ENTRY, trim_sd=TRIM_SD, sd_floor_ms=SD_FLOOR_MS):
    """Calibration of one fiducial point of the Bayesian fusion from training errors.

    Fits, for each method, the bias (median error) and the robust SD, and the error covariance between the methods
    (or the robust variances alone, with too few records); returns them with the non-negative minimum-variance
    weights and the fused SD. The method is described in the module docstring.

    Parameters
    ----------
    errors : dict
        {method: array over the training records of the method's error against the reference (ms), NaN where
        the method gives no point}; flattened, all of the same length, aligned by record (ValueError otherwise).
    methods : sequence of str
        The methods fused, in order (the rows and columns of the covariance).
    per_entry : int, default 10
        Minimum number of trimmed records per entry of the covariance matrix (count); below it, S is diagonal.
    trim_sd : float, default 3.0
        Records whose errors lie farther than this many robust SDs from their medians are left out of the
        covariance (unitless, in robust SDs).
    sd_floor_ms : float, default 2 / sqrt(6)
        Floor of every robust SD (ms): the sampling floor of a point against a reference quantized at 500 Hz
        (a robust SD of 0, when most errors are equal, would make the covariance singular).

    Returns
    -------
    cal : dict
        methods, mode ("covariance" or "univariate"), n_records (per method), n_all_methods, n_covariance,
        n_needed_for_covariance, bias_ms, sd_ms, cov_ms2 (list of lists), corr, weights (of all methods together,
        every method a key: 0 for a method without a usable variance), fused_sd_ms. Aggregate values only.

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026
    """
    # Errors as a records x methods matrix, one column per method in the order given.
    cols = [np.asarray(errors[m], dtype=float).ravel() for m in methods]
    if len({c.size for c in cols}) > 1:
        raise ValueError(f"errors: the methods have different numbers of records {[c.size for c in cols]}")
    E = np.column_stack(cols)        # records x methods
    # Robust bias and SD per method, and the trimmed error covariance (or the robust variances alone).
    g = fusion_blue_fit(E, list(methods), trim_sd=trim_sd, sd_floor=sd_floor_ms, min_records_per_entry=per_entry,
                        units="ms")
    bias, sd = [_float(v) for v in g["bias"]], [_float(v) for v in g["sd"]]
    S = np.array([[_float(v) for v in row] for row in g["cov"]])
    # Weights and fused SD of all methods together, stored for information (the run time recomputes them from the
    # rounded covariance). Every method has a weight: 0 for a method without a usable variance (no records).
    w, var = _information_weights(S)
    # Correlations, for information only.
    corr = S / np.sqrt(np.outer(np.diag(S), np.diag(S)))
    # Python's round is correctly rounded on the binary value (2.675 is stored as 2.67499... and gives 2.67), the
    # same in every Python; the MATLAB port must round the same way, not half away from zero on the decimal digits.
    return {"methods": list(methods), "mode": g["mode"],
            "n_records": {mm: g["n_records"][j] for j, mm in enumerate(methods)},
            "n_all_methods": int(np.all(np.isfinite(E), axis=1).sum()), "n_covariance": g["n_covariance"],
            "n_needed_for_covariance": g["n_needed"],
            "bias_ms": {mm: round(bias[j], DECIMALS) for j, mm in enumerate(methods)},
            "sd_ms": {mm: round(sd[j], DECIMALS) for j, mm in enumerate(methods)},
            "cov_ms2": [[round(float(v), DECIMALS) for v in row] for row in S],
            "corr": [[round(float(v), DECIMALS) for v in row] for row in corr],
            "weights": {mm: round(w.get(j, 0.0), WEIGHT_DECIMALS) for j, mm in enumerate(methods)},
            "fused_sd_ms": round(float(np.sqrt(var)), DECIMALS)}
