"""
ecg_features_time_domain - Time-domain average beats, beat covariance matrices and per-beat quality indexes of a
multichannel ECG.

Revision History:
    2022: First release (MATLAB)
    2023: Renamed from deprecated version TimeDomainECGFeatures
    2026: Python implementation
    2026: params['window'] = 0 or empty selects the rectangular window, as MATLAB's isequal(window, false) (only
        None and False did)
    2026 (v5.1.0): ECG_cov is NaN with a single beat, without the NumPy warnings (MATLAB returned the variance of
        that beat over its samples)

Authors:
    Reza Sameni, 2022-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np
from scipy.signal.windows import hamming

from oset.generic.events.event_stacker import event_stacker
from oset.generic.events.robust_weighted_average import robust_weighted_average

# params["BEAT_AVG_METHOD"] -> position of the average beat in (mean, median, robust mean, robust median).
_AVG = {"MEAN": 0, "MEDIAN": 1, "ROBUST_MEAN": 2, "ROBUST_MEDIAN": 3}


def ecg_features_time_domain(data, peaks, params):
    """Time-domain average beats, beat covariance matrices and per-beat quality indexes of a multichannel ECG.

    The beats of every channel are stacked in a beats x width matrix, each beat centered on its R-peak
    (event_stacker; beats near the record ends are zero-padded). Over the beats, the function computes the
    sample-wise mean and median beats, the robust weighted mean and median beats of robust_weighted_average (each
    beat weighted by the inverse of its residual variance around the mean or median beat, so that noisy beats count
    less), and the width x width covariance matrix of the (optionally Hamming-windowed) beats. The signal quality
    index of a beat is the absolute correlation coefficient between the beat and the average beat selected by
    ``params['BEAT_AVG_METHOD']`` (both windowed): close to 1 for a beat of the dominant morphology, low for noisy
    or ectopic beats.

    Parameters
    ----------
    data : array_like
        Multichannel ECG, channels x samples (a vector is one channel; any amplitude unit).
    peaks : array_like
        R-peak impulse train (length of the signal, nonzero at the R-peaks), not the peak indexes; at least two
        R-peaks when 'width' is not given.
    params : dict
        'BEAT_AVG_METHOD' (required): average beat used for the SQI, 'MEAN', 'MEDIAN', 'ROBUST_MEAN' or
        'ROBUST_MEDIAN'. 'width' (optional): beat length in samples, odd (default: the maximum RR interval, made
        odd; an even value is increased by one with a warning). 'window' (optional): True (or any nonempty value
        other than False/0) for a Hamming window on the covariance and SQI; False, 0, empty or absent for a
        rectangular window.

    Returns
    -------
    ECG_mean, ECG_median : ndarray
        Mean and median beats, width x channels (units of data).
    ECG_cov : ndarray
        Beat covariance matrices, width x width x channels ((units of data)^2). The covariance over the beats
        needs at least two beats: NaN with one.
    ECG_mean_robust, ECG_median_robust : ndarray
        Robust weighted mean and median beats, width x channels (units of data).
    stacked_beats : ndarray
        Stacked beats, beats x width x channels (units of data).
    beats_sqi : ndarray
        Signal quality index of each beat, beats x channels (unitless, 0 to 1): absolute correlation coefficient between the
        (windowed) beat and the (windowed) average beat, as beats_sqi of ecg_features_phase_domain (which is
        unwindowed).

    Examples
    --------
    Average beats and beat quality of a 12-lead ECG with R-peaks from peak_det_likelihood:

    >>> peaks = np.zeros(data.shape[1]); peaks[r_peak_indexes] = 1  # doctest: +SKIP
    >>> params = {"BEAT_AVG_METHOD": "ROBUST_MEDIAN", "width": 2 * round(0.35 * fs) + 1}  # doctest: +SKIP
    >>> mn, md, C, mn_r, md_r, beats, sqi = ecg_features_time_domain(data, peaks, params)  # doctest: +SKIP
    """
    data = np.atleast_2d(np.asarray(data, dtype=float))
    I = np.flatnonzero(np.asarray(peaks).ravel())
    nb, nch = len(I), data.shape[0]
    # Beat width: by default the longest RR interval (one cardiac cycle around each R-peak); odd so that the
    # R-peak is the center sample.
    width = params.get("width")
    if width is None or np.size(width) == 0:
        width = int(np.max(np.diff(I)))
        width += 1 - width % 2
    elif width % 2 == 0:
        width += 1
        warnings.warn("event_width must be odd valued. Automatically modified to the closest "
                      "greater odd value.", stacklevel=2)
    width = int(width)
    # Window applied to the beats for the covariance and the SQI (tapers the beat edges, which hold the
    # neighboring beats): rectangular for an absent, empty, False or 0 value (MATLAB: isempty or
    # isequal(window, false)).
    win = params.get("window")
    rect = win is None or np.size(win) == 0 or (
        np.ndim(win) == 0 and not isinstance(win, str) and not win)
    window = np.ones(width) if rect else hamming(width)
    if params.get("BEAT_AVG_METHOD") not in _AVG:
        raise ValueError("unknown averaging method")
    mn, md, mnr, mdr = (np.zeros((width, nch)) for _ in range(4))
    cov = np.zeros((width, width, nch))
    sqi = np.zeros((nb, nch))
    stacked = np.zeros((nb, width, nch))
    # Per channel: stack the beats, then average them and measure each beat against the average.
    for ch in range(nch):
        sb = event_stacker(data[ch], I, width)[0]
        stacked[:, :, ch] = sb
        mn[:, ch], md[:, ch] = np.mean(sb, axis=0), np.median(sb, axis=0)
        # One beat: the covariance over the beats is undefined.
        cov[:, :, ch] = np.cov(sb * window, rowvar=False) if nb > 1 else np.nan
        # Robust averages: beats weighted by the inverse of their residual variance (noisy beats count less).
        mnr[:, ch], _, mdr[:, ch], _ = robust_weighted_average(sb)[:4]
        # Beat SQI: absolute correlation of each (windowed) beat with the (windowed) average beat.
        avg = (mn, md, mnr, mdr)[_AVG[params["BEAT_AVG_METHOD"]]][:, ch]
        for k in range(nb):
            sqi[k, ch] = abs(np.corrcoef(sb[k] * window, avg * window)[0, 1])
    return mn, md, cov, mnr, mdr, stacked, sqi
