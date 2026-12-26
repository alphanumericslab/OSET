"""
ecg_hrv_features - Heart rate variability (HRV) and heart rate fragmentation features.

Revision History:
    2026: First release (Python port of the MATLAB version)
    2026: When the RR bounds reject every RR interval, the features are NaN and n_beats is 1,
        as in MATLAB
    2026: Rejected RR intervals are masked instead of deleted: RMSSD over adjacent kept pairs,
        heart_rate_fragmentation on the contiguous series with beat types
    2026: Any failure of the computation (not only ValueError and IndexError) gives NaN features with a
        warning, as MATLAB's catch
    2026: The fragmentation indexes come from hrf (beat times in s, time step 1 / fs, the beat
        that ends each rejected interval marked non-sinus), divided by 100 so that they stay
        fractions; values unchanged. A duplicate or unsorted R-peak is left out of the
        fragmentation indexes and the next beat is marked non-sinus
    2026: The fragmentation indexes use the new hrf default NN bounds, (0.3, 1.8) s, those of the
        authors' AWK program, instead of (0.3, 1.5) s; stored reference values unchanged

Authors:
    Seyedeh Somayyeh Mousavi, Sajjad Karimi, Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import prctile, round_digits, std
from oset.ecg.features.hrf import hrf

NAMES = ["ECG_len", "n_beats", "rmssd", "sdnn", "hr_median", "hr_mean", "hr_upper_5",
         "hr_lower_5", "hrf_pip", "hrf_ials", "hrf_pnn_ss", "hrf_pnn_as"]
UNITS = ["s", "scalar", "ms", "ms", "bpm", "bpm", "bpm", "bpm", "scalar", "scalar", "scalar",
         "scalar"]
DESCRIPTION = [
    "ECG length", "Number of ECG beats", "Root Mean Square of Successive Differences for HRV",
    "Standard Deviation of Normal-to-Normal Intervals", "Median heart-rate", "Mean heart-rate",
    "95% heart-rate", "5% heart-rate",
    "Heart rate fragmentation: Percentage of inflection points",
    "Heart rate fragmentation: Inverse average length of the acceleration/deceleration segments",
    "Heart rate fragmentation: Percentage of short segments",
    "Heart rate fragmentation: Percentage of NN intervals in alternation segments"]


def _opt(v, default):
    # An omitted (None) or empty optional input selects its default, as [] does in MATLAB.
    return default if v is None or np.size(v) == 0 else v


def ecg_hrv_features(data, R_peaks_indexes, fs, MinRPeaks=None, MinRRFactor=None,
                     MaxRRFactor=None, MinRRSeconds=None, MaxRRSeconds=None,
                     MinRRPercentile=None, MaxRRPercentile=None, MinHRPercentile=None,
                     MaxHRPercentile=None):
    """Heart rate variability (HRV) and heart rate fragmentation features.

    Computes 12 rhythm features of an ECG record from its R-peaks: the record length, the
    number of beats, the time-domain HRV indexes RMSSD and SDNN, heart rate statistics and the
    four heart rate fragmentation (HRF) indexes.

    Method:

    1. The RR intervals are the differences of successive R-peaks (s).
    2. Outlier rejection (ectopic beats, missed or extra detections): an RR interval is kept
       when it lies within the physiological bounds
       ``[max(MinRRFactor * median RR, MinRRSeconds), min(MaxRRFactor * median RR, MaxRRSeconds)]``
       and within the ``MinRRPercentile``-``MaxRRPercentile`` percentiles of the in-bounds
       intervals. The rejected intervals are masked, not deleted, so the RR series keeps its
       time order.
    3. The distribution features use the kept intervals only: the number of beats (kept
       intervals + 1), SDNN (standard deviation of the NN intervals) and the heart rate
       60 / RR (bpm), trimmed to its ``MinHRPercentile``-``MaxHRPercentile`` percentiles, of
       which the median, mean, 95th and 5th percentiles are reported.
    4. RMSSD (root mean square of successive differences) uses the differences of the pairs
       of adjacent RR intervals that are both kept; no difference is taken across a rejected
       interval, since splicing non-adjacent intervals would create spurious differences.
    5. The fragmentation indexes are computed by ``hrf`` on all the R-peak times
       (``R_peaks_indexes / fs``, s, with ``time_step = 1 / fs``), with the beat that ends each
       rejected interval marked as non-sinus, so the segments that contain a rejected interval
       are excluded by its own rules (which also exclude NN intervals out of (0.3, 1.8) s). They
       are reported as fractions (the percentages of ``hrf`` divided by 100). A duplicate or
       unsorted R-peak (not later than all the beats before it) is left out of these indexes,
       and the beat after it is marked as non-sinus.

    Parameters
    ----------
    data : array_like
        Single-lead ECG (vector, any orientation); only its length is used (record length =
        ``len(data) / fs``).
    R_peaks_indexes : array_like of int
        R-peak sample indexes (0-based, increasing; only their differences are used).
    fs : float
        Sampling frequency (Hz).
    MinRPeaks : int, optional
        Minimum number of R-peaks; with fewer, all features except the record length and the
        number of R-peaks are NaN (default 4).
    MinRRFactor, MaxRRFactor : float, optional
        RR bounds as fractions of the median RR interval (defaults 0.5, 2).
    MinRRSeconds, MaxRRSeconds : float, optional
        Absolute RR bounds (defaults 0.2 s, 2 s: heart rates of 300 and 30 bpm).
    MinRRPercentile, MaxRRPercentile : float, optional
        Percentile bounds of the in-bounds RR intervals (defaults 2.5, 97.5).
    MinHRPercentile, MaxHRPercentile : float, optional
        Percentile bounds of the heart rate (defaults 2.5, 97.5).

    ``None`` or an empty input selects the default.

    Returns
    -------
    feature_vec : ndarray, shape (12,)
        [record length (s), number of beats, RMSSD (ms), SDNN (ms), median, mean, upper (95th
        percentile) and lower (5th percentile) heart rate (bpm), and the fragmentation indexes
        PIP, IALS, PSS, PAS (PIP, PSS and PAS as fractions, IALS in 1 / NN interval; see
        ``hrf``)], in the order of
        ``feature_info['names']``. The values are rounded (3 decimals; 2 for the heart rates)
        and Inf is replaced by NaN.
    feature_info : dict
        'names', 'units' and 'description' lists.

    Notes
    -----
    When the RR bounds reject every interval (e.g. R-peaks 3 s apart), the number of beats is
    1 and the HRV and HRF features are NaN. Any failure in the computation (any exception, e.g.
    a non-numeric parameter) is turned into a warning, as MATLAB's warning
    ``ecg_hrv_features:computationFailed``; the features other than the record length and the
    number of R-peaks are then NaN.

    This function gives a feature vector of a record, with a rejection of the outliers by
    percentiles. For the complete set of HRV measures (time and frequency domains, entropies, DFA,
    turbulence) of a series of beats, with beat labels and sliding windows, see hrv.

    References
    ----------
    Task Force of the European Society of Cardiology and the North American Society of Pacing
    and Electrophysiology. Heart rate variability: standards of measurement, physiological
    interpretation and clinical use. Circulation, 93(5):1043-1065, 1996,
    doi:10.1161/01.CIR.93.5.1043.

    Costa MD, Davis RB, Goldberger AL. Heart rate fragmentation: a new approach to the analysis
    of cardiac interbeat interval dynamics. Frontiers in Physiology, 8:255, 2017.
    doi:10.3389/fphys.2017.00255

    Examples
    --------
    HRV features of a single-lead ECG sampled at 500 Hz with detected R-peaks:

    >>> fs = 500
    >>> _, r_peaks, _, _ = peak_det_likelihood(ecg, fs)  # doctest: +SKIP
    >>> f, info = ecg_hrv_features(ecg, r_peaks, fs)  # doctest: +SKIP
    """
    MinRPeaks = _opt(MinRPeaks, 4)
    MinRRFactor = _opt(MinRRFactor, 0.5)
    MaxRRFactor = _opt(MaxRRFactor, 2)
    MinRRSeconds = _opt(MinRRSeconds, 0.2)
    MaxRRSeconds = _opt(MaxRRSeconds, 2)
    MinRRPercentile = _opt(MinRRPercentile, 2.5)
    MaxRRPercentile = _opt(MaxRRPercentile, 97.5)
    MinHRPercentile = _opt(MinHRPercentile, 2.5)
    MaxHRPercentile = _opt(MaxHRPercentile, 97.5)
    R = np.asarray(R_peaks_indexes, dtype=float).ravel()
    f = dict.fromkeys(NAMES, np.nan)
    f["ECG_len"] = len(np.ravel(data)) / fs
    f["n_beats"] = len(R)
    if len(R) >= MinRPeaks:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                rr_all = np.diff(R) / fs
                med = np.median(rr_all)
                # Physiological bounds, relative to the median RR (robust to ectopic beats) and
                # absolute. Rejected intervals are masked, not deleted: the series keeps its order.
                in_bounds = ((rr_all >= max(MinRRFactor * med, MinRRSeconds))
                             & (rr_all <= min(MaxRRFactor * med, MaxRRSeconds)))
                rr_b = rr_all[in_bounds]
                # MATLAB's prctile of an empty vector is NaN (no error): no RR interval left
                lo, hi = prctile(rr_b, [MinRRPercentile, MaxRRPercentile]) if rr_b.size else (np.nan, np.nan)
                kept = in_bounds & (rr_all >= lo) & (rr_all <= hi)
                rr = rr_all[kept]
                # Heart rate of the kept intervals, trimmed to its percentile bounds
                hr = 60 / rr
                lo, hi = prctile(hr, [MinHRPercentile, MaxHRPercentile]) if hr.size else (np.nan, np.nan)
                hr = hr[(hr >= lo) & (hr <= hi)]
                # RMSSD: successive differences of adjacent pairs that are both kept (none across a
                # rejected interval)
                d_rr = np.diff(rr_all)[kept[:-1] & kept[1:]]
                rmssd = np.sqrt(np.mean(d_rr ** 2)) * 1000
                sdnn = std(rr) * 1000 if rr.size else np.nan
                hr_upper_5, hr_lower_5 = (prctile(hr, 95), prctile(hr, 5)) if hr.size else (np.nan, np.nan)
                # HRF of all the beats (s, on the sampling grid); the beat that ends each rejected
                # interval (beat k + 1 ends interval k) is marked non-sinus, so its segments are
                # excluded. A beat that is not later than all the beats before it (duplicate or
                # unsorted R-peak, whose interval is rejected) is left out, since hrf needs
                # increasing times, and the next beat is marked non-sinus. Percentages to fractions.
                is_sinus = np.ones(rr_all.size + 1, dtype=bool)
                is_sinus[1:][~kept] = False
                increasing = R > np.concatenate([[-np.inf], np.maximum.accumulate(R[:-1])])
                is_sinus[1:][~increasing[:-1]] = False
                pip, ials, pss, pas, _ = hrf(R[increasing] / fs, is_sinus[increasing], None, None,
                                             1 / fs)
                pip, pss, pas = pip / 100, pss / 100, pas / 100
                # stored together after the last step, as in MATLAB
                f.update(n_beats=len(rr) + 1, rmssd=rmssd, sdnn=sdnn, hr_median=np.median(hr),
                         hr_mean=np.mean(hr), hr_upper_5=hr_upper_5, hr_lower_5=hr_lower_5,
                         hrf_pip=pip, hrf_ials=ials, hrf_pnn_ss=pss, hrf_pnn_as=pas)
        except Exception as err:  # noqa: BLE001 - any failure gives NaN features (as MATLAB's catch)
            warnings.warn(str(err), stacklevel=2)
    digits = [3, None, 3, 3, 2, 2, 2, 2, 3, 3, 3, 3]
    vec = np.array([f[n] if d is None else round_digits(f[n], d) for n, d in zip(NAMES, digits)],
                   dtype=float)
    vec[np.isinf(vec)] = np.nan
    return vec, {"names": list(NAMES), "units": list(UNITS), "description": list(DESCRIPTION)}
