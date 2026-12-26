"""
bp_features - Systolic, diastolic, mean and pulse pressure trends of a continuous blood pressure waveform.

Revision History:
    2024: First release (MATLAB script that also wrote the features to a file)
    2026 (v5.1.0): First version in OSET, in MATLAB and Python: the file output is dropped; the
        envelopes are held at the first and last beats (the spline diverged outside them); an
        extremum at the first or last sample of the record, which is not a beat extremum, is
        not used; the beat values are returned; the inputs are checked.

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.interpolate import CubicSpline

from oset.ecg.peak_detection.peak_det_simple import peak_det_simple
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase


def bp_features(bp, fs, f_pulse, f_trend=0.05, valid_range=None):
    """Systolic, diastolic, mean and pulse pressure trends of a continuous blood pressure waveform.

    The slow trend of the waveform (zero-phase lowpass at ``f_trend``) is removed, and the
    systolic peaks and diastolic troughs of the beats are the maxima and minima of the result in
    a sliding window of one expected pulse period (``peak_det_simple``). The beat values are
    interpolated between the beats (cubic spline, held before the first and after the last
    beat), the trend is added back and the two envelopes are smoothed with the same lowpass
    filter, which gives the systolic and diastolic pressures as time series of the length of the
    waveform. The mean arterial pressure is the usual approximation from the two,
    MAP = SBP/3 + 2 DBP/3 (the diastole lasts about two thirds of a beat at rest), not the time
    average of the waveform, which is returned as ``avg``; the pulse pressure is SBP - DBP.

    Parameters
    ----------
    bp : array_like
        Continuous blood pressure waveform (arterial line or volume clamp), a vector in any
        orientation, in mmHg (or any pressure unit: the outputs are in the unit of ``bp``),
        without NaN.
    fs : float
        Sampling frequency in Hz (any positive real value).
    f_pulse : float
        Expected pulse rate in Hz (e.g. 1.2 for 72 beats/min); it sets the width of the window
        of the extremum search, so beats faster than about twice this rate are missed.
    f_trend : float, optional
        Cut-off frequency in Hz of the trend and of the smoothing of the envelopes, below
        ``f_pulse``. Default 0.05 (variations slower than 20 s), below the respiratory
        modulation of the pressure.
    valid_range : (float, float), optional
        Acceptable range of the waveform [min, max], in the unit of ``bp``; the time series are
        NaN where ``bp`` is outside (line flushes, disconnections). Default (None): no range.

    Returns
    -------
    features : dict
        'sbp', 'dbp', 'map', 'pp' and 'avg' (the lowpass trend): 1-D arrays of the length of
        ``bp``, in the unit of ``bp``; 'sbp_indexes' and 'dbp_indexes': sample indexes (0-based)
        of the systolic peaks and diastolic troughs; 'sbp_beats' and 'dbp_beats': the pressure
        at these indexes (unit of ``bp``).

    Raises
    ------
    ValueError
        For an input that is not a vector, has NaN, or a frequency out of range, and when fewer
        than two systolic peaks or diastolic troughs are found.

    Notes
    -----
    The envelopes follow the changes slower than ``f_trend``; the beat-to-beat values are in
    'sbp_beats' and 'dbp_beats'. The first and last 1/``f_trend`` seconds are affected by the
    edges of the lowpass filter.

    Examples
    --------
    >>> import numpy as np
    >>> fs = 100.0
    >>> t = np.arange(0, 120, 1 / fs)
    >>> f = bp_features(100 + 20 * np.sin(2 * np.pi * 1.2 * t), fs, 1.2)
    >>> bool(abs(f["sbp"][6000] - 120) < 0.5 and abs(f["dbp"][6000] - 80) < 0.5)
    True
    """
    bp = np.asarray(bp, dtype=float)
    if bp.ndim > 2 or bp.size != max(bp.shape, default=0) or bp.size < 3:
        raise ValueError("bp must be a vector of at least 3 samples")
    bp = bp.ravel()
    if not np.all(np.isfinite(bp)):
        raise ValueError("bp must not contain NaN or infinite samples")
    if not (np.isfinite(fs) and fs > 0):
        raise ValueError("fs must be a positive finite sampling frequency (Hz)")
    if not 0 < f_pulse < fs / 2:
        raise ValueError("f_pulse must be between 0 and fs/2 (Hz)")
    if not 0 < f_trend < f_pulse:
        raise ValueError("f_trend must be between 0 and f_pulse (Hz)")
    if valid_range is not None and (np.size(valid_range) != 2 or not valid_range[0] < valid_range[1]):
        raise ValueError("valid_range must be [min, max] with min < max")

    # Slow pressure trend, removed so that the beat extrema are searched on a flat baseline
    avg = np.ravel(lp_filter_zero_phase(bp, f_trend / fs))
    detrended = bp - avg
    n = np.arange(bp.size)

    def envelope(flag):
        # One extremum per beat: of two equal samples of a flat top, the later is kept
        idx = np.asarray(peak_det_simple(detrended, f_pulse / fs, flag, True)[1], dtype=int).ravel()

        # The first and last samples are extrema of their windows without being beat extrema
        idx = idx[(idx > 0) & (idx < bp.size - 1)]
        if idx.size < 2:
            raise ValueError("fewer than two pressure pulses were found; check f_pulse")

        # Hold the first and last beats: a spline diverges outside its knots
        env = CubicSpline(idx, detrended[idx])(np.clip(n, idx[0], idx[-1]))
        return np.ravel(lp_filter_zero_phase(env + avg, f_trend / fs)), idx

    # Systolic (maxima) and diastolic (minima) envelopes, with the trend restored
    sbp, sbp_indexes = envelope(1)
    dbp, dbp_indexes = envelope(0)

    # MAP weights the diastole twice, as it lasts about two thirds of the beat at rest
    out = {"sbp": sbp, "dbp": dbp, "map": sbp / 3 + 2 * dbp / 3, "pp": sbp - dbp, "avg": avg.copy()}

    # Mask artifacts such as line flushes and transducer disconnections
    if valid_range is not None:
        bad = (bp < valid_range[0]) | (bp > valid_range[1])
        for v in out.values():
            v[bad] = np.nan
    out["sbp_indexes"] = sbp_indexes
    out["dbp_indexes"] = dbp_indexes
    out["sbp_beats"] = bp[sbp_indexes]
    out["dbp_beats"] = bp[dbp_indexes]
    return out
