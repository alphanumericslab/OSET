"""
ecg_svd_features - Normalized singular values (%) of the stacked ECG beats.

Revision History:
    2026: First release (Python port of the MATLAB version)
    2026: Any failure of the computation (not only ValueError, IndexError and LinAlgError) gives NaN
        features, as MATLAB's catch; the R-peaks are converted inside the try
    2026 (v5.1.0): feature_info gives the unit "%" (it was "scalar", the label of unitless ratios,
        for values in percent); values unchanged

Authors:
    Seyedeh Somayyeh Mousavi, Sajjad Karimi, Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import mround, round_digits
from oset.generic.events.event_stacker import event_stacker


def ecg_svd_features(data, R_peak_indexes, number_eigenvalues):
    """Normalized singular values of the stacked ECG beats (beat-to-beat morphology variability).

    The beats are stacked around the R-peaks into a matrix with one beat per row
    (``event_stacker``), each in a window centered on its R-peak and as wide as the median RR
    interval (made odd so that the R-peak is the center sample; beats cut by the record edges
    are zero-padded). The singular values of this matrix are normalized to their sum and the
    first ``number_eigenvalues`` of them are returned in percent.

    For a stable rhythm with a constant beat morphology the beat matrix is close to rank one
    and the first singular value dominates; morphological variability (e.g. ectopic beats,
    noise, respiration-induced changes) spreads the energy over the next singular values.

    Parameters
    ----------
    data : array_like
        Single-lead ECG (vector, microvolts).
    R_peak_indexes : array_like of int
        R-peak sample indexes (0-based).
    number_eigenvalues : int
        Number of singular values in the feature vector (rounded; values below 1 or empty are
        replaced by 1 with a warning).

    Returns
    -------
    feature_vec : ndarray, shape (number_eigenvalues,)
        Normalized singular values in percent, rounded to 3 decimals; zero-padded when the
        beat matrix has fewer singular values. All NaN when the features cannot be computed
        (fewer than 2 R-peaks, a NaN R-peak, or any other failure, e.g. non-numeric data).
    feature_info : dict
        'names' (svd1, svd2, ...), 'units' ("%") and 'description' lists.

    Examples
    --------
    First 5 normalized singular values of the beats of an ECG at 500 Hz:

    >>> _, r_peaks, _, _ = peak_det_likelihood(ecg, 500)  # doctest: +SKIP
    >>> f, info = ecg_svd_features(ecg, r_peaks, 5)  # doctest: +SKIP
    """
    # The number of singular values must be a positive integer
    if number_eigenvalues is None or np.size(number_eigenvalues) == 0 or number_eigenvalues < 1:
        number_eigenvalues = 1
        warnings.warn("number_eigenvalues must be >= 1. Defaulting to 1.", stacklevel=2)
    n = mround(number_eigenvalues)
    try:
        # Inside the try, as MATLAB's diff of the R-peaks: non-numeric R-peaks give NaN features too
        R = np.asarray(R_peak_indexes, dtype=float).ravel()
        rr = np.diff(R)
        if len(R) < 2 or rr.size == 0 or np.all(np.isnan(rr)):
            raise ValueError("Need at least 2 valid R-peaks to compute RR intervals.")
        if np.any(np.isnan(R)):
            raise ValueError("NaN R-peak index.")  # MATLAB: the indexing fails, NaN features
        # Window as wide as the median RR, made odd so the R-peak is the center sample
        width = mround(np.median(rr))
        if width % 2 == 0:
            width += 1
        stacked, _ = event_stacker(data, R.astype(int), width)
        sv = np.linalg.svd(stacked, compute_uv=False)
        # Normalize to their sum; keep the first n, zero-padded when there are fewer
        sv = sv / np.sum(sv)
        sv = sv[:n] if len(sv) >= n else np.concatenate([sv, np.zeros(n - len(sv))])
        vec = round_digits(sv * 100, 3)
        vec[np.isinf(vec)] = np.nan
    except Exception:  # noqa: BLE001 - any failure gives NaN features (as MATLAB's catch)
        vec = np.full(n, np.nan)
    info = {"names": [f"svd{k}" for k in range(1, n + 1)], "units": ["%"] * n,
            "description": [f"Normalized SVD value {k} (%)" for k in range(1, n + 1)]}
    return vec, info
