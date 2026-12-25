"""
ecg_amp_to_int_ratio_features - Amplitude-to-interval ratio (average slope) features of a single ECG lead.

For every beat, the amplitude difference between the R-peak and another fiducial point (P, QRS onset, QRS offset,
T) is divided by the time between the two points (ms): the average slope of the ECG on that segment, summarized by
its mean, standard deviation and median over the beats (12 features).

Revision History:
    2026: First release (ECG feature extraction, MATLAB)
    2026: Python implementation
    2026: Beats whose fiducial points lie outside the signal are skipped (they raised an indexing error), as in the
        other feature functions

Authors:
    Seyedeh Somayyeh Mousavi, Sajjad Karimi, Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import round_digits
from oset.ecg.features._fiducials import field, stats, take, valid

# Feature prefix and the fiducial point paired with the R-peak, in output order.
_PAIRS = (("pr", "P"), ("qr", "QRSon"), ("rs", "QRSoff"), ("rt", "T"))


def ecg_amp_to_int_ratio_features(data, position, fs):
    """Amplitude-to-interval ratio (average slope) features of a single ECG lead.

    For every beat, with x the ECG and the intervals in ms (1000/fs per sample):

    - PR: (x[R] - x[P]) / (R - P), P-wave peak to R-peak;
    - QR: (x[R] - x[QRSon]) / (R - QRSon), the QRS upstroke;
    - RS: (x[R] - x[QRSoff]) / (QRSoff - R), the QRS downstroke;
    - RT: (x[R] - x[T]) / (T - R), R-peak to T-wave peak.

    The mean, standard deviation (N - 1 normalization; 0 for a single beat) and median of each ratio over the
    beats give 12 features. Steep QRS slopes are typical of a fast, synchronous ventricular depolarization;
    slurred upstrokes or downstrokes (e.g. conduction delay, delta waves) lower the QR and RS ratios.

    Parameters
    ----------
    data : array_like
        Single-lead ECG (vector, microvolts).
    position : dict
        Fiducial points of the beats: 0-based sample indexes (one entry per beat, NaN when missing) under the keys
        'P', 'QRSon', 'R', 'QRSoff' and 'T', e.g. from ecg_delineate_lsim.
    fs : float
        Sampling frequency (Hz).

    Returns
    -------
    feature_vec : ndarray
        12 values (uV/ms): mean, std and median of the PR, QR, RS and RT ratios, in this order, rounded to 3
        decimals; NaN for a ratio with no valid beat.
    feature_info : dict
        'names', 'units' and 'description': lists of 12 strings.

    Notes
    -----
    Beats whose two fiducial points are not both present and inside the signal (0..len(data) - 1) are skipped,
    as are ratios that are not finite (e.g. coinciding points).

    Examples
    --------
    Slope features of lead II of a delineated 12-lead record (data in uV):

    >>> f, info = ecg_amp_to_int_ratio_features(data[1], position, fs)  # doctest: +SKIP
    >>> dict(zip(info["names"], f))["mean_qr_ratios"]  # doctest: +SKIP
    """
    data = np.asarray(data, dtype=float).ravel()
    r = field(position, "R")
    vec, names, desc = [], [], []
    for key, other in _PAIRS:
        o = field(position, other)
        # Time between the point and the R-peak (ms), positive for a normal wave order.
        interval = 1000 * ((o - r) if key in ("rs", "rt") else (r - o)) / fs
        amp = np.full(r.shape, np.nan)
        ok = valid(len(data), r, o)  # present and within the signal
        amp[ok] = take(data, r[ok]) - take(data, o[ok])
        # Average slope; non-finite ratios (missing beats, coinciding points) are left out of the statistics.
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = amp / interval
        vec.extend(stats(ratio[np.isfinite(ratio)]))
        K = key.upper()
        names += [f"mean_{key}_ratios", f"std_{key}_ratios", f"median_{key}_ratios"]
        desc += [f"Mean of {K} amplitude-to-interval ratios",
                 f"Standard deviation of {K} amplitude-to-interval ratios",
                 f"Median of {K} amplitude-to-interval ratios"]
    vec = round_digits(vec, 3)
    vec[np.isinf(vec)] = np.nan
    return vec, {"names": names, "units": ["uv/ms"] * len(names), "description": desc}
