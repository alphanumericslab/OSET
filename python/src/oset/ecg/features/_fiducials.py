"""
_fiducials - Private helpers of the ECG feature functions for fiducial-point dictionaries.

A fiducial-point dictionary (e.g. from ecg_delineate_lsim) holds, per key Pon, P, Poff, QRSon, R, QRSoff, Ton, T and
Toff, one 0-based sample index per beat, NaN where the point was not detected. These helpers read the vectors, select
the beats whose points are usable, and compute the beat statistics with the conventions of the MATLAB versions
(MATLAB indexing errors, N - 1 standard deviation, NaNs ignored).

Revision History:
    2026: First release (Python ports of the ECG feature functions)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

FIELDS = ("Pon", "P", "Poff", "QRSon", "R", "QRSoff", "Ton", "T", "Toff")


def field(position, name):
    """Fiducial vector as float (NaN for missing beats)."""
    return np.asarray(position[name], dtype=float).ravel()


def take(data, idx):
    """data[idx] with MATLAB semantics: an index outside [0, len(data) - 1] raises IndexError (as MATLAB's
    "Index exceeds the number of array elements") instead of wrapping around as a negative NumPy index."""
    idx = np.asarray(idx)
    if idx.size and (np.any(idx < 0) or np.any(idx >= len(data))):
        raise IndexError("Index exceeds the number of array elements.")
    return data[idx.astype(int)]


def valid(n, *vectors):
    """Boolean mask of the beats whose fiducials (one vector per point type) are all present (not NaN) and
    inside a signal of n samples, i.e. within [0, n - 1]."""
    ok = np.ones(len(vectors[0]), dtype=bool)
    for v in vectors:
        with np.errstate(invalid="ignore"):
            ok &= ~np.isnan(v) & (v >= 0) & (v <= n - 1)
    return ok


def stats(v):
    """Mean, standard deviation and median of the beat values, ignoring NaNs.

    The standard deviation is normalized by N - 1, and is 0 for a single value (as MATLAB ``std``); an empty or
    all-NaN input gives three NaNs."""
    v = np.asarray(v, dtype=float)
    v = v[~np.isnan(v)]
    if v.size == 0:
        return np.nan, np.nan, np.nan
    sd = 0.0 if v.size == 1 else float(np.std(v, ddof=1))
    return float(np.mean(v)), sd, float(np.median(v))


def finite_inf_to_nan(v):
    """v as a float array with infinite values (e.g. ratios with a zero denominator) set to NaN; a float ndarray
    input is modified in place."""
    v = np.asarray(v, dtype=float)
    v[np.isinf(v)] = np.nan
    return v

