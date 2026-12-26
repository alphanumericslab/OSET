"""
fusion_blue_fit - Calibration of the BLUE fusion (fusion_blue) of several methods' estimates of one quantity, from
their training errors: robust bias and SD of each method and the error covariance between the methods.

The errors e_k = x_k - reference of every method k on every training record are given as a records x methods
matrix (NaN where a method has no estimate). The fit uses robust estimators (the median and the scaled median
absolute deviation, MAD):

1. Bias and SD of each method, over the records where it gives a value (its own records): the bias is the median
   of the errors, the SD the median absolute deviation scaled by 1.4826 (the consistent estimate of a Gaussian
   SD, 1 / Phi^-1(3/4)). With `sd_floor` given, every SD is at least `sd_floor` (for instance the quantization floor
   of a reference sampled on a grid: a robust SD of 0, when most errors are equal, would make the covariance
   singular). Without a floor, a method of robust SD 0 has variance 0 in univariate mode, which fusion_blue cannot
   weight: it is left out of the fusion although it may be the best method (a UserWarning says so; set sd_floor).
2. Trimming: the covariance uses the complete records (every method gives a value) whose errors all lie within
   `trim_sd` SDs of their biases (a method of SD 0 trims nothing).
3. Covariance: the sample covariance (np.cov, n - 1 normalization) of the trimmed complete records, its diagonal
   floored at sd_floor^2 when sd_floor is given ("covariance" mode). It needs at least min_records_per_entry
   records per free entry of the m x m symmetric matrix (min_records_per_entry * m (m + 1) / 2 records, and never
   fewer than m + 1); with fewer, or with one method, the covariance is diagonal with the robust variances of step 1
   ("univariate" mode). The trimmed covariance is centered on the mean of the kept errors (the bias is their median)
   and is slightly biased low by the trimming: for Gaussian errors of variance 4, trim_sd 3 gives about 3.89 (a
   normal truncated at 3 SD keeps 97.3 % of its variance).

The bias of a method and its SD (step 1) come from its own records, while the covariance (step 3) comes from the
trimmed complete records: the two use different record sets, and in covariance mode `sd` is not the square root of
the diagonal of `cov` (fusion_blue weights with `cov`).

The result is a calibration of one quantity in the schema below, aggregate values only (no training record is
kept), ready for fusion_blue and for json.dump(calibration, fh, allow_nan=False) (plain JSON: no NaN, null instead);
fusion_blue_load reads it back and checks it.

    schema_version 1; quantity, units, reference (free text naming who or what the errors are measured
    against): str or None; method_names; bias, sd (lists of m), cov (m lists of m): numbers, null where a method
    has no training value; mode ("covariance" or "univariate"); n_records (list of m int), n_covariance (the
    trimmed complete records), n_needed (the records needed for the covariance mode): int; trim_sd; sd_floor
    (None when not floored); provenance: {"dataset", "split", "oset_commit"}, str or None each.

Revision History:
    2026: First release (ecg-diagnosis project: the fit of ecg_delineate_fusion_bayes_fit made generic); trim_sd
          and sd_floor refuse a bool (True passed as 1), as fusion_blue_load does
    2026: With one method, errors may be a vector in any orientation, as in MATLAB (a 1-D vector was
          rejected)
    2026 (v5.1.0): Help: the robust estimators are named at first use; "has no estimate" for a missing value.

Authors:
    Reza Sameni, 2026

References:
    Aitken AC. On least squares and linear combination of observations. Proc R Soc Edinb 1936;55:42-48.
    doi:10.1017/S0370164600014346
    Lyons L, Gibaut D, Clifford P. How to combine correlated estimates of a single physical quantity. Nucl Instrum
    Methods Phys Res A 1988;270(1):110-117. doi:10.1016/0168-9002(88)90018-6
    Rousseeuw PJ, Croux C. Alternatives to the median absolute deviation. J Am Stat Assoc 1993;88(424):1273-1283.
    doi:10.1080/01621459.1993.10476408 (the MAD and its consistency factor 1.4826 for the Gaussian SD)

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers
import warnings

import numpy as np

from ._fusion_blue_common import PROVENANCE_KEYS, SCHEMA_VERSION

#: unitless: the consistency factor of the median absolute deviation for a Gaussian SD (1 / Phi^-1(3/4))
MAD_TO_SD = 1.4826


def _robust_stats(e):
    """(median, robust SD = 1.4826 MAD) of the finite values of e; (None, None) when there are none."""
    e = np.asarray(e, dtype=float)
    e = e[np.isfinite(e)]
    if e.size == 0:
        return None, None
    m = float(np.median(e))
    return m, float(MAD_TO_SD * np.median(np.abs(e - m)))


def _json_number(v):
    """A float of the calibration; null (None) when not finite (plain JSON has no NaN)."""
    v = float(v)
    return v if np.isfinite(v) else None


def fusion_blue_fit(errors, method_names, trim_sd=3.0, sd_floor=None, min_records_per_entry=10, *, quantity=None,
                    units=None, reference=None, provenance=None):
    """Calibration of the BLUE fusion of one quantity from the methods' training errors.

    Parameters
    ----------
    errors : array_like
        Records x methods matrix of the errors of each method against the reference (units of the quantity), NaN
        where a method has no estimate; one column per method of `method_names`, in order (with one
        method, a vector in any orientation).
    method_names : sequence of str
        The methods, distinct, in the order of the columns.
    trim_sd : float, default 3.0
        Records with an error farther than this many SDs from its method's bias are left out of the covariance
        (unitless, in robust SDs; finite and > 0).
    sd_floor : float or None, default None
        Floor of every SD and of the variances of the covariance (units of the quantity; finite and >= 0). None: no
        floor (a method of robust SD 0 is then left out of the fusion, with a UserWarning).
    min_records_per_entry : int, default 10
        Fewest trimmed complete records (count, >= 1) per free entry of the covariance, m (m + 1) / 2 for m
        methods; below it (or below m + 1 records) the covariance is diagonal ("univariate").
    quantity, units, reference : str, optional
        Stored in the calibration: what is fused, its units, and who or what the errors are measured against.
    provenance : dict, optional
        {"dataset", "split", "oset_commit"} (str or None each; missing keys are None), stored in the calibration.

    Returns
    -------
    calibration : dict
        The calibration of the schema of the module docstring (floats at full precision, null where not
        estimable).

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026
    """
    E = np.asarray(errors, dtype=float)
    names = list(method_names)
    if len(names) == 1 and (E.ndim == 1 or (E.ndim == 2 and min(E.shape) == 1)):
        E = E.reshape(-1, 1)  # one method: a vector in any orientation (as MATLAB)
    if E.ndim != 2 or E.shape[1] != len(names) or not names:
        raise ValueError(f"errors: a records x methods matrix with {len(names)} columns expected, got shape "
                         f"{E.shape}")
    if not all(isinstance(n, str) for n in names) or len(set(names)) != len(names):
        raise ValueError("method_names: distinct strings expected")
    # numbers, not bools (a bool is a numbers.Real: True would pass as 1), as fusion_blue_load reads them
    if isinstance(trim_sd, bool) or not isinstance(trim_sd, numbers.Real) or not (np.isfinite(trim_sd) and trim_sd > 0):
        raise ValueError(f"trim_sd: {trim_sd!r} is not a finite positive number")
    if sd_floor is not None and (isinstance(sd_floor, bool) or not isinstance(sd_floor, numbers.Real)
                                 or not (np.isfinite(sd_floor) and sd_floor >= 0)):
        raise ValueError(f"sd_floor: {sd_floor!r} is not a finite non-negative number or None")
    if isinstance(min_records_per_entry, bool) or not isinstance(min_records_per_entry, numbers.Integral) \
            or min_records_per_entry < 1:
        raise ValueError(f"min_records_per_entry: {min_records_per_entry!r} is not an integer >= 1")
    prov = dict.fromkeys(PROVENANCE_KEYS)
    prov.update(provenance or {})
    if set(prov) != set(PROVENANCE_KEYS):
        raise ValueError(f"provenance: only the keys {list(PROVENANCE_KEYS)}")
    m = len(names)
    # Step 1: robust bias (median) and SD (1.4826 MAD) of each method over its own records, the SD floored.
    stats = [_robust_stats(E[:, j]) for j in range(m)]
    bias = np.array([s[0] if s[0] is not None else np.nan for s in stats])
    sd = np.array([(s[1] if sd_floor is None else max(s[1], sd_floor)) if s[1] is not None else np.nan
                   for s in stats])
    # A robust SD of 0 (most errors equal, no floor) gives a variance the fusion cannot weight.
    for j in np.flatnonzero(sd == 0):
        warnings.warn(f"method {names[j]}: robust SD 0; it will be left out of the fusion; set sd_floor",
                      UserWarning, stacklevel=2)
    # Step 2: the complete records, without those beyond trim_sd SDs (an SD of 0 or NaN trims nothing).
    full = np.all(np.isfinite(E), axis=1)
    keep = full & np.all(np.abs(E - bias) <= trim_sd * np.where(sd > 0, sd, np.inf), axis=1)
    # Step 3: the full covariance only with enough records per free entry (m (m + 1) / 2), and at least m + 1 (a
    # sample covariance of fewer records is singular or undefined); otherwise diagonal.
    need = min_records_per_entry * m * (m + 1) // 2
    if keep.sum() >= max(need, m + 1) and m > 1:
        S = np.cov(E[keep].T)
        if sd_floor is not None:
            S[np.diag_indices(m)] = np.maximum(np.diag(S), sd_floor ** 2)
        mode = "covariance"
    else:
        S = np.diag(sd ** 2)
        mode = "univariate"
    S = np.atleast_2d(S)
    return {"schema_version": SCHEMA_VERSION, "quantity": quantity, "units": units, "reference": reference,
            "method_names": names,
            "bias": [_json_number(v) for v in bias], "sd": [_json_number(v) for v in sd],
            "cov": [[_json_number(v) for v in row] for row in S], "mode": mode,
            "n_records": [int(np.isfinite(E[:, j]).sum()) for j in range(m)], "n_covariance": int(keep.sum()),
            "n_needed": int(need), "trim_sd": float(trim_sd), "sd_floor": None if sd_floor is None else float(sd_floor),
            "provenance": prov}
