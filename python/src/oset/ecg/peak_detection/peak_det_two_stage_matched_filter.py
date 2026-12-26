"""
peak_det_two_stage_matched_filter - Two-stage (wide and narrow template) matched-filter R-peak
detector with rule-based correction of the R-peaks.

Revision History:
    2018: First release
    2026: Renamed from TwoStageSMFPeakDetectorRuleBasedCorrecction; Python port (0-based
        indexes). PP_diff_wlen is limited to the number of RR intervals, as in
        peak_det_matched_filter_pwr_env (trimmed_filter raised an error otherwise)
    2026 (v5.1.0): With fewer than two detected peaks the RR outputs are empty and the corrected
        peaks are the detected ones (it raised "Window length must be greater than 0.").

Authors:
    Fahimeh Jamshidian Tehrani, Reza Sameni, 2018
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np

from oset._compat import mround
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search
from oset.ecg.peak_detection.peak_det_matched_filter_pwr_env import peak_det_matched_filter_pwr_env
from oset.generic.filters.trimmed_filter import trimmed_filter


def _matlab_std(v):
    """Sample standard deviation (N - 1 normalization, as MATLAB's std); 0 for fewer than two values."""
    return float(np.std(v, ddof=1)) if len(v) > 1 else 0.0


def _correct(peak_location, x, flg_dbg):
    """Rule-based R-peak correction from the RR variation.

    Applies in turn the misplaced-, extra- and missing-peak rules described in
    :func:`peak_det_two_stage_matched_filter` to ``peak_location``, given as
    1-based sample numbers so that the rounding and index arithmetic are those
    of the MATLAB version. Returns the 1-based corrected peaks; ``x`` is only
    used for the debug plots (``flg_dbg``).
    """
    c = peak_location.astype(float).copy()
    T = np.mean(np.diff(peak_location))  # mean RR interval (samples)
    # Misplaced R-peaks: a displaced peak gives second differences of
    # alternating sign; their product, normalized to the scale of the second
    # differences, flags it, and it is moved to the midpoint of its neighbors
    d2 = np.diff(c, 2)
    pw = d2[:-1] * np.abs(d2[1:])
    pp = pw[:-1] * pw[1:]
    normal_pp = pp * _matlab_std(d2) / _matlab_std(pp)
    err = np.flatnonzero(normal_pp < -T / 8)
    c[err + 2] = mround((c[err + 1] + c[err + 3]) / 2)
    pl_c = c.copy()
    # Extra R-peaks: incoming RR shorter than the previous one by more than T/5
    # and outgoing RR below 0.8*T (T updated to the mean RR after the first rule)
    d2 = np.diff(c, 2)
    ind_2 = np.flatnonzero(d2 < -T / 5) + 2
    d1 = np.diff(c)
    T = np.mean(d1)
    ind_1 = np.flatnonzero(d1 < T - 0.2 * T)
    c = np.delete(c, ind_2[np.isin(ind_2, ind_1)])
    pl_cd = c.copy()
    # Missing R-peaks: incoming RR longer than the previous one by more than
    # T/2.5 and outgoing RR above 1.2*T; the peak is replaced by two peaks at
    # one and two thirds of the span between its neighbors
    d2 = np.diff(c, 2)
    ind_2 = np.flatnonzero(d2 > T / 2.5) + 2
    d1 = np.diff(c)
    ind_1 = np.flatnonzero(d1 > T + 0.2 * T)
    ins = ind_2[np.isin(ind_2, ind_1)]
    dif = c[ins + 1] - c[ins - 1]
    first = mround(c[ins - 1] + dif / 3)
    second = mround(c[ins - 1] + dif * 2 / 3)
    c = np.sort(np.concatenate([np.delete(c, ins), first, second]))
    if flg_dbg:
        plt.figure()
        for v, lab in ((peak_location, "RR intervals of the detected peaks"),
                       (pl_c, "RR after correcting misplaced R-peaks"),
                       (pl_cd, "RR after deleting extra R-peaks"),
                       (c, "RR after inserting missing R-peaks")):
            plt.plot(np.diff(v), label=lab)
        plt.xlabel("beat number")
        plt.ylabel("RR interval (samples)")
        plt.legend()
        plt.figure()
        plt.plot(x, label="ECG data")
        for v, sty, lab in ((peak_location, "ro", "peak location (PL)"),
                            (pl_c, "gs", "PL after correcting misplaced R-peaks"),
                            (pl_cd, "m*", "PL after deleting extra R-peaks"),
                            (c, "kd", "PL after inserting missing R-peaks")):
            i = v.astype(int) - 1
            plt.plot(i, x[i], sty, label=lab)
        plt.xlabel("sample")
        plt.ylabel("ECG (units of x)")
        plt.legend()
    return c.astype(int)


def peak_det_two_stage_matched_filter(x, wide_template, narrow_template, type, wide_wlen, narrow_wlen,
                                      PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs, flgDbg=0):
    """Two-stage (wide and narrow template) matched-filter R-peak detector with rule-based correction of the R-peaks.

    1. Detection: the ECG is passed through two matched filters
       (``peak_det_matched_filter_pwr_env``, causal mode), one with a wide
       template (e.g. the whole QRS complex) and one with a narrow template
       (e.g. the R-wave), and the power envelope of each output is formed.
       The product of the two envelopes is large only where both templates
       match, which sharpens the beats and suppresses waves that resemble
       only one of them. The R-peaks are the local maxima of the product
       found by ``peak_det_local_search`` at the expected rate
       ``average_peak_det_rate``.
    2. RR smoothing: the RR intervals are smoothed by a sliding
       ``trimmed_filter`` of ``type`` over ``PP_diff_wlen`` beats, and every
       interval that deviates from its smoothed value by more than
       ``PP_diff_th`` samples is replaced by the smoothed value
       (``rr_corrected``).
    3. Rule-based R-peak correction, with T the mean RR interval and the rules
       applied in turn on the second differences of the peak times (the
       change of RR from one beat to the next):

       - misplaced peaks: a large alternating pattern of the second
         differences (normalized product of successive values below -T/8)
         marks a peak displaced between two correct ones; it is moved to the
         midpoint of its neighbors;
       - extra peaks: a peak whose incoming RR is shorter than the previous
         RR by more than T/5 and whose outgoing RR is below 0.8*T is deleted;
       - missing peaks: a peak whose incoming RR is longer than the previous
         RR by more than T/2.5 and whose outgoing RR is above 1.2*T is
         replaced by two peaks at one and two thirds of the span between its
         neighbors, which gives three equal RR intervals.

    Parameters
    ----------
    x : array_like
        ECG signal, 1-D of length N (any amplitude unit).
    wide_template, narrow_template : array_like
        Impulse responses of the wide and narrow matched filters
        (time-reversed templates, see ``peak_det_matched_filter_pwr_env``; any unit, usually that
        of x).
    type : str
        RR smoothing mode of ``trimmed_filter``, e.g. ``'mean'`` (moving
        average) or ``'median'`` (moving median).
    wide_wlen, narrow_wlen : int
        Power envelope window lengths (samples) of the wide and narrow
        matched filters.
    PP_diff_wlen : int
        RR smoothing window, in beats (limited to the number of RR intervals).
    PP_diff_th : float
        Maximum deviation (samples) of an RR interval from its smoothed value;
        larger deviations are replaced.
    average_peak_det_rate : float
        Expected heart rate in Hz.
    fs : float
        Sampling frequency in Hz.
    flgDbg : int, optional
        1 plots the RR series and the R-peaks after each correction rule.
        Default 0.

    Returns
    -------
    peak_indexes : ndarray of int
        0-based R-peak sample indexes of the two-stage matched filter (K
        peaks).
    rr_corrected : ndarray
        RR intervals (samples) with the outliers replaced by their smoothed
        values, length K-1.
    peak_indexes_corrected : ndarray of int
        0-based R-peak sample indexes after the rule-based correction.
    rr_corrected_rule : ndarray
        RR intervals (samples) of the corrected R-peaks.

    Notes
    -----
    ``rr_corrected`` and ``peak_indexes_corrected`` are computed
    independently: the RR smoothing does not move the peaks. The correction
    rules assume a regular rhythm (thresholds relative to the mean RR); in
    irregular rhythms such as atrial fibrillation they can move, delete or
    insert correct beats. With fewer than two detected peaks the RR outputs
    are empty and ``peak_indexes_corrected`` equals ``peak_indexes``.

    Examples
    --------
    ECG at 500 Hz: wide (QRS, 100 ms) and narrow (R-wave, 30 ms)
    time-reversed templates, heart rate ~1.2 Hz:

    >>> idx, rr, idx_c, _ = peak_det_two_stage_matched_filter(
    ...     ecg, qrs[::-1], rwave[::-1], "median", 50, 15, 5, 50, 1.2, 500)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float).ravel()
    *_, env_wide = peak_det_matched_filter_pwr_env(x, wide_template, type, wide_wlen, PP_diff_wlen, PP_diff_th,
                                                   average_peak_det_rate, fs)
    *_, env_narrow = peak_det_matched_filter_pwr_env(x, narrow_template, type, narrow_wlen, PP_diff_wlen, PP_diff_th,
                                                     average_peak_det_rate, fs)
    # R-peaks: local maxima of the product of the two power envelopes
    _, peak_indexes = peak_det_local_search(env_wide * env_narrow, average_peak_det_rate / fs, 1)
    # RR smoothing: outliers replaced by their trimmed-filter value
    rr = np.diff(peak_indexes).astype(float)
    if len(rr) == 0:  # fewer than two peaks: no RR interval and nothing to correct
        return peak_indexes, rr, peak_indexes.copy(), rr.copy()
    PP_diff_wlen = min(int(PP_diff_wlen), len(rr))
    rr_smoothed = np.ravel(trimmed_filter(rr, type, PP_diff_wlen))
    rr_corrected = rr.copy()
    bad = np.abs(rr - rr_smoothed) > PP_diff_th
    rr_corrected[bad] = rr_smoothed[bad]
    corrected = _correct(peak_indexes + 1, x, flgDbg) - 1  # rules on 1-based indexes, as MATLAB
    return peak_indexes, rr_corrected, corrected, np.diff(corrected).astype(float)
