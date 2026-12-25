"""
ecg_snr_features - Beat signal-to-noise ratio (SNR) features of a single-lead ECG: the median and
mean of the per-beat SNRs (dB) against the median and mean beat templates.

Revision History:
    2026: First release
    2026: NaN features and an empty mean beat when the beat length is unknown (fewer than two
        R-peaks), which raised an error
    2026: The NaN mean beat of the failure path has the length of a computed one
        (ceil(Pre_Rpeak_segment*L) + ceil(Post_Rpeak_segment*L) + 1 samples; it had L samples)

Authors:
    Seyedeh Somayyeh Mousavi, Sajjad Karimi, Reza Sameni, 2026
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import mround, round_digits
from oset.generic.events.event_snr import event_snr

INFO = {"names": ["snr_median", "snr_mean"], "units": ["dB", "dB"],
        "description": ["Median beat SNR", "Mean beat SNR"]}


def ecg_snr_features(data, R_peaks_indexes, increasing_beat_length, Pre_Rpeak_segment,
                     Post_Rpeak_segment):
    """Beat signal-to-noise ratio (SNR) features of a single-lead ECG.

    Measures how reproducible the beat morphology is. The beats are cut around the R-peaks with a
    window adapted to the heart rate and stacked (event_snr, event_stacker). Each beat is compared
    with a robust weighted mean and median template of all beats (robust_weighted_average): the SNR
    of a beat is 10 log10 of the variance of the template over the variance of the
    beat-minus-template residual. The features are the median of the per-beat SNRs against the
    median template and the mean of the per-beat SNRs against the mean template (non-finite SNRs are
    ignored). A clean, stable recording gives high SNRs; noise, artifacts and beat-to-beat
    morphology changes lower them.

    Beat window: L = round(increasing_beat_length x median RR) samples (MATLAB rounding), made odd,
    split into ceil(Pre_Rpeak_segment x L) samples before and ceil(Post_Rpeak_segment x L) samples
    after the R-peak.

    Parameters
    ----------
    data : array_like
        Single-lead ECG (vector, microvolts).
    R_peaks_indexes : array_like of int
        R-peak sample indexes (0-based), at least two.
    increasing_beat_length : float
        Beat length as a multiple of the median RR interval (e.g. 1.2 to cover a whole beat).
    Pre_Rpeak_segment, Post_Rpeak_segment : float
        Fractions of the beat length before and after the R-peak (e.g. 0.3 and 0.7).

    Returns
    -------
    feature_vec : ndarray
        [median SNR, mean SNR] (dB), rounded to 3 decimals; infinite values are set to NaN.
    feature_info : dict
        'names', 'units' and 'description' lists of 2 strings.
    mean_beat : ndarray
        Robust weighted mean beat (ceil(Pre_Rpeak_segment x L) + ceil(Post_Rpeak_segment x L) + 1
        samples). When the SNR cannot be computed, feature_vec is [NaN, NaN] and mean_beat is a NaN
        vector of the same length as on success, or empty when L is unknown (fewer than two
        R-peaks).

    Examples
    --------
    Beat SNR of lead II: beats of 1.2 RR, 30% of them before the R-peak:

    >>> feature_vec, feature_info, mean_beat = ecg_snr_features(ecg_uv[1], r_peaks, 1.2, 0.3, 0.7)  # doctest: +SKIP
    """
    R = np.asarray(R_peaks_indexes).ravel()
    beat_length = None
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            # Beat length from the median RR interval, made odd so the window has a centre sample
            beat_length = mround(increasing_beat_length * np.median(np.diff(R)))
            if not np.isfinite(beat_length):  # fewer than two R-peaks: no RR interval
                raise ValueError("no RR interval")
            if beat_length % 2 == 0:
                beat_length += 1
            # Samples before and after the R-peak
            bounds = np.ceil([Pre_Rpeak_segment * beat_length, Post_Rpeak_segment * beat_length])
            # Per-beat SNRs (dB) against the median and mean templates; median and mean over the beats,
            # ignoring non-finite SNRs
            snr_md, snr_mn, mean_beat = event_snr(data, R.astype(int), bounds.astype(int))[:3]
            vec = np.array([np.nanmedian(snr_md[np.isfinite(snr_md)]),
                            np.nanmean(snr_mn[np.isfinite(snr_mn)])])
        vec = round_digits(vec, 3)
        vec[np.isinf(vec)] = np.nan
    except (ValueError, IndexError, TypeError):
        # SNR not computable: NaN features; a NaN beat of the length of a computed mean beat when
        # the beat length is known
        vec = np.array([np.nan, np.nan])
        known = beat_length is not None and np.isfinite(beat_length) and beat_length >= 1
        if known:
            n = np.ceil(Pre_Rpeak_segment * beat_length) + np.ceil(Post_Rpeak_segment * beat_length)
            mean_beat = np.full(int(n) + 1, np.nan)
        else:
            mean_beat = np.zeros(0)  # no beat length (fewer than two R-peaks)
    return vec, {k: list(v) for k, v in INFO.items()}, mean_beat
