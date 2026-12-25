"""
ppg_interval_features - Photoplethysmogram (PPG) pulse timing features: mean, RMSSD and SD of the beat-wise PPG intervals.

Revision History:
    2025: First release (MATLAB ppg_feature_extraction, staging branch)
    2026: Renamed ppg_interval_features and rewritten for the toolbox: single channel (the
        multichannel loop, lead names and flattening are left to the caller); the 'RMSSD'
        and 'SDNN' features were sqrt(0.5)*std(diff(x)) and sqrt(0.5)*std(x) (Poincare SD1
        and a scaled SD) and are now the RMSSD and the SD; the fixed clipping of the
        diastole to [100, 1000] ms and the replacement of pulse intervals above 2000 ms by
        interpolation removed (missing intervals are NaN and omitted); the pulse intervals
        are no longer smoothed by em_interval_calc; the post-processing flag is an input;
        Python port.
    2026-12-24: Help example unpacks the four outputs of peak_det_likelihood (the consensus
        R-peaks are the third).

Authors:
    Sajjad Karimi, 2025
    Reza Sameni, 2026: update

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from .fiducial_det_ppg import fiducial_det_ppg

_NAMES = [
    "onset_sys_mean", "systole_mean", "diastole_mean", "pulse_interval_mean",
    "onset_sys_rmssd", "systole_rmssd", "diastole_rmssd", "pulse_interval_rmssd",
    "onset_sys_sd", "systole_sd", "diastole_sd", "pulse_interval_sd",
]
_DESCRIPTIONS = [
    "Mean onset to systolic peak interval", "Mean systolic interval",
    "Mean diastolic interval", "Mean pulse interval",
    "RMSSD of the onset to systolic peak intervals", "RMSSD of the systolic intervals",
    "RMSSD of the diastolic intervals", "RMSSD of the pulse intervals",
    "SD of the onset to systolic peak intervals", "SD of the systolic intervals",
    "SD of the diastolic intervals", "SD of the pulse intervals",
]


def ppg_interval_features(data, ecg_rpeaks_index, fs, flag_post_processing=0):
    """Pulse timing features of a PPG: mean, RMSSD and SD of four beat-wise intervals.

    Detects the PPG fiducial points of every beat with ``fiducial_det_ppg`` (the ECG
    R-peaks define the beats) and summarises four beat-wise intervals of the pulse wave:

    - onset to systolic peak (rise time): sys_peak[k] - onset[k];
    - systole: dicrotic notch minus onset, d_notch[k] - onset[k];
    - diastole: next onset minus dicrotic notch, onset[k+1] - d_notch[k];
    - pulse interval: onset[k+1] - onset[k].

    Each interval series is summarised by its mean, its root mean square of successive
    differences (RMSSD, beat-to-beat variability) and its standard deviation (SD, overall
    variability).

    Parameters
    ----------
    data : array_like
        Single-channel PPG signal, a vector (any orientation; any unit, only the timing of
        its waveform is used).
    ecg_rpeaks_index : array_like of int
        ECG R-peak sample indexes (0-based), one per heart beat, in the time base of
        ``data``.
    fs : float
        Sampling frequency in Hz (any positive real value).
    flag_post_processing : int, optional
        Passed to ``fiducial_det_ppg``: 0 (default) or 1 (regularises the distance of each
        fiducial point to the systolic peak across beats). None takes the default.

    Returns
    -------
    feature_vec : ndarray
        12 features, all in ms: [onset_sys_mean, systole_mean, diastole_mean,
        pulse_interval_mean, onset_sys_rmssd, systole_rmssd, diastole_rmssd,
        pulse_interval_rmssd, onset_sys_sd, systole_sd, diastole_sd, pulse_interval_sd].
    feature_info : dict
        'names', 'units' and 'description' of the features (lists of 12 strings).
    positions : dict
        Fiducial points of the PPG (returned by ``fiducial_det_ppg``; sample indexes,
        0-based, NaN where not detected).

    Notes
    -----
    Method:

    1. ``positions = fiducial_det_ppg(data, ecg_rpeaks_index, fs, flag_post_processing)``.
    2. The four intervals are computed beat by beat in ms (1000 / fs per sample); an
       interval is NaN when one of its fiducial points is missing. The diastole and pulse
       interval of beat k need the onset of beat k + 1 (one interval less than the number
       of beats).
    3. Over the available (non-NaN) intervals: mean; RMSSD = sqrt(mean(d**2)), where d are
       the differences of successive intervals that are both available (no difference
       across a missing beat); SD = standard deviation (N - 1 normalisation).

    A feature is NaN when it has no data: no available interval (mean), fewer than two (SD)
    or no pair of successive available intervals (RMSSD); in particular every feature is NaN
    with fewer than 3 R-peaks (``fiducial_det_ppg`` returns no fiducial point).

    No outlier rejection or clipping is applied to the intervals: a misdetected fiducial
    point enters the statistics. Screen ``positions`` (or use ``flag_post_processing=1``)
    when the PPG is noisy.

    The SD and RMSSD are those of the PPG intervals; with the pulse interval they are the
    PPG counterparts of the SDNN and RMSSD of heart rate variability (pulse rate
    variability).

    References
    ----------
    Elgendi M. On the analysis of fingertip photoplethysmogram signals. Current Cardiology
    Reviews, 2012; 8(1): 14-25, doi:10.2174/157340312801215782 (PPG fiducial points and
    intervals).

    Task Force of the European Society of Cardiology and the North American Society of
    Pacing and Electrophysiology. Heart rate variability: standards of measurement,
    physiological interpretation and clinical use. Circulation, 1996; 93(5): 1043-1065,
    doi:10.1161/01.CIR.93.5.1043 (RMSSD and SD of successive intervals).

    Examples
    --------
    Synchronous ECG and PPG sampled at fs; R-peaks from an ECG peak detector:

    >>> _, _, rpeaks, _ = peak_det_likelihood(ecg, fs)  # consensus R-peaks  # doctest: +SKIP
    >>> features, info, positions = ppg_interval_features(ppg, rpeaks, fs, 1)  # doctest: +SKIP
    >>> dict(zip(info["names"], features))  # doctest: +SKIP
    """
    if flag_post_processing is None:
        flag_post_processing = 0
    positions, _ = fiducial_det_ppg(data, ecg_rpeaks_index, fs, flag_post_processing)

    # Beat-wise intervals in ms; the diastole and pulse interval end at the next beat's onset
    onset = np.ravel(np.asarray(positions["onset"], dtype=float))
    sys_peak = np.ravel(np.asarray(positions["sys_peak"], dtype=float))
    d_notch = np.ravel(np.asarray(positions["d_notch"], dtype=float))
    to_ms = 1000 / fs
    intervals = [
        (sys_peak - onset) * to_ms,
        (d_notch - onset) * to_ms,
        (onset[1:] - d_notch[:-1]) * to_ms,
        np.diff(onset) * to_ms,
    ]

    n = len(intervals)
    mean_val = np.full(n, np.nan)
    rmssd_val = np.full(n, np.nan)
    sd_val = np.full(n, np.nan)
    for e, v in enumerate(intervals):
        ok = v[~np.isnan(v)]
        if ok.size:
            mean_val[e] = np.mean(ok)
        if ok.size > 1:
            sd_val[e] = np.std(ok, ddof=1)
        # Successive differences only between adjacent available beats
        d = np.diff(v)
        d = d[~np.isnan(d)]
        if d.size:
            rmssd_val[e] = np.sqrt(np.mean(d**2))
    feature_vec = np.concatenate([mean_val, rmssd_val, sd_val])

    feature_info = {
        "names": list(_NAMES),
        "units": ["ms"] * 12,
        "description": list(_DESCRIPTIONS),
    }
    return feature_vec, feature_info, positions
