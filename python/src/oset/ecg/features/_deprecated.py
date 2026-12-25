"""
_deprecated - Deprecated ECG feature functions, kept so that earlier results can be reproduced.

    heart_rate_fragmentation0 -> oset.ecg.features.hrf

heart_rate_fragmentation0 is the earlier OSET implementation of the heart rate fragmentation (HRF)
indexes of an NN-interval series (PIP, IALS, PSS and PAS; formerly heart_rate_fragmentation). It
is importable from oset.ecg.features and oset.ecg, issues a DeprecationWarning attributed to the
caller's line, and computes what it computed before; new code should call hrf.

Revision History:
    2026: First release (ECG feature extraction), as heart_rate_fragmentation
    2026: Renamed heart_rate_fragmentation0 and deprecated (use hrf); code unchanged, a
        deprecation warning added

Authors:
    Sajjad Karimi, Seyedeh Somayyeh Mousavi, Reza Sameni, 2026

Reference:
    Costa, M. D., Davis, R. B., & Goldberger, A. L. (2017). Heart Rate Fragmentation:
    A New Approach to the Analysis of Cardiac Interbeat Interval Dynamics. Frontiers
    in Physiology, 8, 1-13.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import movsum


def _hrf(rr, r):
    N = len(rr)
    d = np.diff(rr)
    d = np.concatenate([[3 * r * np.sign(d[0])], d])
    d[(d < r) & (d > -r)] = 0
    iz = np.flatnonzero(d == 0)
    iz = iz[iz != 0]
    ip = np.concatenate([d[:-1] * d[1:], [1.0]]) < 0
    ip[iz] = True
    ip[iz - 1] = True
    pip = np.sum(ip) / N
    ip_idx = np.flatnonzero(ip) + 1  # MATLAB sample numbers
    common = np.isin(iz + 1, ip_idx)
    seg = np.concatenate([[ip_idx[0]], np.diff(ip_idx)])
    if len(common) > len(seg) and np.any(common[len(seg):]):
        raise IndexError("Index exceeds the number of array elements.")
    mask = np.zeros(len(seg), dtype=bool)
    mask[:len(common)] = common[:len(seg)]
    seg = seg[~mask]
    ials = 1 / np.mean(seg)
    pnn_ss = np.sum(seg[seg < 3]) / N
    dp = np.sign(d)
    cand = (movsum(dp, [3, 0]) == 0) & (movsum(np.abs(dp), [3, 0]) == 4)
    alt = np.flatnonzero(cand)
    for k in (1, 2, 3):
        if np.any(alt - k < 0):
            raise IndexError("Index must be positive.")
        cand[alt - k] = True
    pnn_as = np.sum(cand[alt - 1]) / N
    return pip, ials, pnn_ss, pnn_as


def heart_rate_fragmentation0(rrn_interval, fs=None):
    """Deprecated: use hrf instead. Heart rate fragmentation metrics of an NN-interval series.

    The earlier OSET implementation of the heart rate fragmentation indexes (formerly
    heart_rate_fragmentation). It does not follow the published algorithm: the percentages are
    divided by the number of intervals instead of the counted points, its inflection and segment
    rules are its own, NN intervals in s are guessed from a median below 5 and converted to ms, and
    fs defaults to 250 Hz. It is kept, unchanged, so that earlier results can be reproduced; hrf
    implements the published definitions with explicit units (beat times in s). Issues a
    DeprecationWarning.

    Parameters
    ----------
    rrn_interval : array_like
        NN-interval durations (ms; values in seconds are detected and converted, with a warning).
    fs : float, optional
        ECG sampling frequency (Hz); successive differences below 1000/fs ms are treated as zero.
        Default: 250 Hz (4 ms).

    Returns
    -------
    pip : float
        Percentage of inflection points (fraction, 0 to 1).
    ials : float
        Inverse average length of the acceleration/deceleration segments (1 / number of
        intervals).
    pnn_ss : float
        Percentage of NN intervals in short segments (fraction, 0 to 1).
    pnn_as : float
        Percentage of NN intervals in alternation segments of at least 3 intervals (fraction,
        0 to 1).

    All four are NaN when the indexes cannot be computed (e.g. too few intervals).
    """
    warnings.warn("heart_rate_fragmentation0 has been deprecated. Use hrf instead.", DeprecationWarning,
                  stacklevel=2)
    rr = np.asarray(rrn_interval, dtype=float).ravel()
    if np.median(rr) < 5:
        rr = 1000 * rr
        warnings.warn("input should be in millisecond unit, automaticlly changed from second to "
                      "millisecond", stacklevel=2)
    r = 1000 / fs if fs is not None and np.size(fs) > 0 else 4.0
    try:
        with np.errstate(all="ignore"):
            return _hrf(rr, r)
    except (IndexError, ValueError, ZeroDivisionError):
        return np.nan, np.nan, np.nan, np.nan
