"""
ecg_delineate_per_beat_median - Fiducial points of an average beat replaced, wave by wave, by the medians of the
points of its beats delineated one by one.

Every beat whose window (the average beat's time axis, as many samples as the average beat, with the alignment
sample at `r_index`) lies in the record is delineated on its own by ecg_delineate_avg_beat. Wave by wave (P: onset,
peak, end; QRS: onset, end; T: onset, peak, end; U), the points of the average beat become the medians over the
beats that have the whole wave, when these are at least half of the beats; otherwise the average beat's wave stands
(a QRS that a few noisy beats cannot bound keeps its average-beat bounds; a wave the average beat lacks stays absent
unless most beats show it). A merged wave out of order with its neighbours returns to the average beat's values.
The extremes over the leads (earliest onset, latest end) are rebuilt from the merged lead points. Compared with the
points of the average beat, no averaging artifact enters, but each beat carries its own noise; Li et al. (2026)
likewise take the median of per-beat estimates. The half-of-the-beats rule is an OSET design choice (not taken from
the reference).

Revision History:
    2026: First release (ecg-diagnosis project); moved to OSET from ecg_diagnosis/delineate

Authors:
    Reza Sameni, 2026

References:
    Li Q, Barnett K, Xue J, et al. Fusion-based QT interval estimation for enhanced long QT detection on a South
    African population using mobile ECG. Physiol Meas 2026;47:025011. doi:10.1088/1361-6579/ae3fe4

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import copy

import numpy as np

from oset.ecg.delineation._delineate_12lead import merge_beat_points, per_beat_outs


def ecg_delineate_per_beat_median(avg, fs, r_index, *, ecg, positions, rr_ms=None, params=None, sv_leads=None,
                                  next_ms=None, avg_delineation=None):
    """Points of an average beat as the medians of its beats' own points.

    Every beat whose window (the average beat's time axis) lies in the record is delineated alone by
    ``ecg_delineate_avg_beat``; wave by wave, the average beat's points become the medians over the beats that have
    the whole wave when these are at least half of the beats, else the average beat's wave stands (see the module
    description). The arguments follow ``ecg_delineate_avg_beat`` (avg, fs, r_index, rr_ms, params, sv_leads,
    next_ms), with the record and its beats as keyword arguments.

    Parameters
    ----------
    avg : array_like
        Average beats, leads x samples (uV), one common time axis.
    fs : float
        Sampling frequency (Hz).
    r_index : int
        Alignment sample (R peak) of the average beats (0-based, average-beat axis).
    ecg : array_like
        Filtered leads, leads x samples (uV), the signal the average beat was built from (keyword-only).
    positions : array_like of int
        Alignment samples (0-based, record axis) of the beats of the average beat (R peak plus template lag);
        every beat is cut to ``[q - r_index, q - r_index + avg.shape[1])`` (keyword-only). A row or column vector
        is flattened; non-integer values are truncated toward zero.
    rr_ms : float, optional
        Median RR interval of the beats (ms), passed to ``ecg_delineate_avg_beat``.
    params : dict, optional
        Overrides of ``ecg_delineate_avg_beat.DEFAULTS`` (the same as for the average beat).
    sv_leads : sequence of int, optional
        Leads of the multilead (global) curves, passed to ``ecg_delineate_avg_beat``.
    next_ms : float, optional
        Time from the R peak to the next beat (ms), passed to ``ecg_delineate_avg_beat``.
    avg_delineation : dict, optional
        The output of ``ecg_delineate_avg_beat`` on ``avg`` with the same arguments (not modified); computed when
        not given.

    Returns
    -------
    out : dict
        A copy of the average beat's delineation (``global``, ``global_extremes``, ``leads``, ``curves``) whose
        points (0-based samples of the average-beat axis; None = absent; a key left out = not delineated) are the
        per-beat medians, plus ``n_beats``: the number of beats delineated.

    References
    ----------
    Li Q, et al. Physiol Meas 2026;47:025011. doi:10.1088/1361-6579/ae3fe4

    Authors
    -------
    Reza Sameni, 2026
    """
    a = np.atleast_2d(np.asarray(avg, dtype=float))
    x = np.atleast_2d(np.asarray(ecg, dtype=float))
    # The average beat's own points are the fallback of every wave.
    if avg_delineation is None:
        from oset.ecg.delineation.ecg_delineate_avg_beat import ecg_delineate_avg_beat
        avg_delineation = ecg_delineate_avg_beat(a, fs, r_index, rr_ms, params, sv_leads, next_ms)
    dl = copy.deepcopy(avg_delineation)  # the caller's delineation is left unchanged
    # Each beat delineated alone on the average beat's axis, then the wave-by-wave medians.
    # Positions as a 1-D sample array, whatever the orientation. Non-integer positions (and r_index) are truncated
    # toward zero, so that MATLAB and Python cut the same beat windows.
    pos = np.asarray(positions, dtype=float).ravel().astype(int)
    outs = per_beat_outs(x, float(fs), pos, a.shape[1], int(r_index), rr_ms, next_ms,
                         params or {}, sv_leads)
    merge_beat_points(dl, list(outs.values()))
    dl["n_beats"] = len(outs)
    return dl
