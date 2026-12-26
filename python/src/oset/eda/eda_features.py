"""
eda_features - Rising and falling segment features of an electrodermal activity (EDA) signal.

Revision History:
    2024: First release (MATLAB script that also wrote the features to a file)
    2026 (v5.1.0): First version in OSET, in MATLAB and Python: the file output is dropped; a
        segment starts at the last extremum before its end (two successive troughs without a
        peak between them gave overlapping segments); the unfinished segment at the end of the
        record is not measured (its duration was that of the truncated part); the features
        are measured on the smoothed signal; the feature series are held, not extrapolated,
        outside the first and last segments; the segments are returned as a table.

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.peak_detection.peak_det_simple import peak_det_simple
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase

_KEYS = ("amp", "width", "avg", "median")


def _segments(x, fs, onsets, offsets):
    """First and last samples of the segments (2 x segments) and their four features (4 x segments)."""
    bounds = []
    values = []
    previous = -1
    for b in offsets:
        # The segment starts at the last onset after the previous offset: the extremum it leaves
        a = onsets[(onsets > previous) & (onsets < b)]
        previous = b
        if a.size == 0:
            continue
        a = a[-1]
        s = x[a:b + 1]
        bounds.append((a, b))
        values.append((abs(x[b] - x[a]), (b - a) / fs, s.mean(), np.median(s)))
    return np.array(bounds, dtype=int).reshape(-1, 2).T, np.array(values, dtype=float).reshape(-1, 4).T


def eda_features(eda, fs, f_smooth, f_peaks=1.0):
    """Rising and falling segment features of an electrodermal activity (EDA) signal.

    A skin conductance response is a fast rise of the conductance followed by a slow recovery.
    The EDA is smoothed (zero-phase lowpass at ``f_smooth``) and divided at its local maxima
    and minima, found in a sliding window of 1/``f_peaks`` seconds (``peak_det_simple``). Each
    rising segment (from a trough to the next peak) and each falling segment (from a peak to
    the next trough) is described by its level change, its duration, and the mean and the
    median of the smoothed EDA over it. The features are returned per segment and as time
    series of the length of the signal: the value of a segment is held over its samples, the
    samples between the segments are interpolated linearly (the first and last values are held
    at the ends) and the series is smoothed with the same lowpass filter.

    Parameters
    ----------
    eda : array_like
        EDA signal (skin conductance), a vector in any orientation, in uS (or any unit: the
        amplitude outputs are in the unit of ``eda``), without NaN.
    fs : float
        Sampling frequency in Hz (any positive real value).
    f_smooth : float
        Cut-off frequency in Hz of the smoothing of the EDA and of the feature series, below
        fs/2. A response lasts seconds, so about 1 Hz removes the measurement noise only.
    f_peaks : float, optional
        Maximum rate of the responses in Hz: one maximum and one minimum are kept per window of
        1/``f_peaks`` seconds. Default 1.0.

    Returns
    -------
    features : dict
        'eda_lp': the smoothed EDA; 'rise_amp', 'rise_width', 'rise_avg', 'rise_median' and
        'fall_amp', 'fall_width', 'fall_avg', 'fall_median': time series of the length of
        ``eda`` (amp: absolute level change, avg and median in the unit of ``eda``; width in
        s), all NaN when the record has no segment of that kind; 'peak_indexes' and
        'nadir_indexes': sample indexes (0-based) of the maxima and minima; 'rise_segments' and
        'fall_segments': dicts with the per-segment values 'onset' and 'offset' (sample
        indexes, 0-based), 'amp', 'width', 'avg' and 'median'.

    Raises
    ------
    ValueError
        For an input that is not a vector, has NaN, or a frequency out of range.

    Notes
    -----
    The segments describe the signal as it is, tonic level included: no decomposition into
    tonic and phasic components is made, and a slow drift is measured as a long segment.
    Extrema at the first and last samples of the record are not used.

    References
    ----------
    Boucsein W. Electrodermal Activity (2nd ed.). New York, NY: Springer, 2012,
    doi:10.1007/978-1-4614-1126-0 (amplitude, rise time and recovery of the skin conductance
    response).

    Examples
    --------
    >>> import numpy as np
    >>> fs = 50.0
    >>> t = np.arange(0, 100, 1 / fs)
    >>> eda = 5 + np.interp(t % 10, [0, 2, 10], [0, 1, 0])  # 2 s rises and 8 s recoveries of 1 uS
    >>> f = eda_features(eda, fs, 5.0)
    >>> round(float(np.median(f["rise_segments"]["width"])), 1)
    2.0
    """
    eda = np.asarray(eda, dtype=float)
    if eda.ndim > 2 or eda.size != max(eda.shape, default=0) or eda.size < 3:
        raise ValueError("eda must be a vector of at least 3 samples")
    eda = eda.ravel()
    if not np.all(np.isfinite(eda)):
        raise ValueError("eda must not contain NaN or infinite samples")
    if not (np.isfinite(fs) and fs > 0):
        raise ValueError("fs must be a positive finite sampling frequency (Hz)")
    if not 0 < f_smooth < fs / 2:
        raise ValueError("f_smooth must be between 0 and fs/2 (Hz)")
    if not 0 < f_peaks < fs / 2:
        raise ValueError("f_peaks must be between 0 and fs/2 (Hz)")

    # Smooth before the extremum search: a response lasts seconds, faster changes are noise
    lp = np.ravel(lp_filter_zero_phase(eda, f_smooth / fs))

    # One extremum per window: a flat segment would otherwise be a run of extrema.
    # The first and last samples are extrema of their windows without being turning points.
    def extrema(flag):
        idx = np.asarray(peak_det_simple(lp, f_peaks / fs, flag, True)[1], dtype=int).ravel()
        return idx[(idx > 0) & (idx < lp.size - 1)]

    peaks = extrema(1)
    nadirs = extrema(0)
    out = {"eda_lp": lp, "peak_indexes": peaks, "nadir_indexes": nadirs}

    # A rise runs from a trough to the next peak, a recovery from a peak to the next trough
    samples = np.arange(lp.size)
    for name, on, off in (("rise", nadirs, peaks), ("fall", peaks, nadirs)):
        bounds, values = _segments(lp, fs, on, off)
        table = {"onset": bounds[0], "offset": bounds[1]}
        for k, key in enumerate(_KEYS):
            table[key] = values[k]

            # Piecewise constant over the segments, made continuous by interpolation and smoothing
            series = np.full(lp.size, np.nan)
            for (a, b), v in zip(bounds.T, values[k], strict=True):
                series[a:b + 1] = v
            known = np.flatnonzero(~np.isnan(series))
            if known.size:
                series = np.interp(samples, known, series[known])  # the end values are held
                series = np.ravel(lp_filter_zero_phase(series, f_smooth / fs))
            out[f"{name}_{key}"] = series
        out[f"{name}_segments"] = table
    return out
