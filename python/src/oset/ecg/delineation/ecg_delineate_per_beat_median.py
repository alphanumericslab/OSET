"""
ecg_delineate_per_beat_median - Fiducial points of an average beat replaced, wave by wave, by the medians of the
points of its beats delineated one by one.

Every beat whose window (the average beat's time axis, as many samples as the average beat, with the alignment
sample at `r_index`) lies in the record is delineated on its own by ecg_delineate_avg_beat. Wave by wave (P: onset,
peak, end; QRS: onset, end; T: onset, peak, end; U), the points of the average beat become the medians over the
beats that have the whole wave, when these are at least half of the beats; otherwise the average beat's wave stands
(a QRS that a few noisy beats cannot bound keeps its average-beat bounds; a wave the average beat lacks stays absent
unless most beats show it). A merged wave out of order with its neighbors returns to the average beat's values.
The extremes over the leads (earliest onset, latest end) are rebuilt from the merged lead points. Compared with the
points of the average beat, no averaging artifact enters, but each beat carries its own noise; Li et al. (2026)
likewise take the median of per-beat estimates. The half-of-the-beats rule is an OSET design choice (not taken from
the reference).

Revision History:
    2026: First release (ecg-diagnosis project); moved to OSET from ecg_diagnosis/delineate
    2026 (v5.1.0): ecg, positions and params may be given by position, in the MATLAB order (avg, fs, r_index, ecg,
        positions, params); a single lead given as a column (or 1 x n) array is one lead (it raised); a beat whose
        delineation raises counts as a beat without the waves in the half-of-the-beats rule (it was left out of
        the count); the docstring names the importable DEFAULTS
    2026 (v5.1.0): the output per_beat_points: the points of every beat before the merge (no other output changes)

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

from oset.ecg.delineation._delineate_12lead import merge_beat_points, per_beat_outs, per_beat_points


def ecg_delineate_per_beat_median(avg, fs, r_index, ecg=None, positions=None, params=None, *, rr_ms=None,
                                  sv_leads=None, next_ms=None, avg_delineation=None):
    """Points of an average beat as the medians of its beats' own points.

    Every beat whose window (the average beat's time axis) lies in the record is delineated alone by
    ``ecg_delineate_avg_beat``; wave by wave, the average beat's points become the medians over the beats that have
    the whole wave when these are at least half of the beats, else the average beat's wave stands (see the module
    description). The argument order is that of the MATLAB function: (avg, fs, r_index, ecg, positions, params),
    then the keyword-only options; ``ecg`` and ``positions`` are required (by position or by keyword).

    Parameters
    ----------
    avg : array_like
        Average beats, leads x samples (uV), one common time axis (a vector is one lead, either orientation).
    fs : float
        Sampling frequency (Hz).
    r_index : int
        Alignment sample (R peak) of the average beats (0-based, average-beat axis).
    ecg : array_like
        Filtered leads, leads x samples (uV), the signal the average beat was built from (a vector is one
        lead, either orientation). Required.
    positions : array_like of int
        Alignment samples (0-based, record axis) of the beats of the average beat (R peak plus template lag);
        every beat is cut to ``[q - r_index, q - r_index + avg.shape[1])``. Required. A row or column vector
        is flattened; non-integer values are truncated toward zero.
    params : dict, optional
        Overrides of the average-beat delineator's defaults (the same as for the average beat):
        ``from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS``.
    rr_ms : float, optional
        Median RR interval of the beats (ms), passed to ``ecg_delineate_avg_beat`` (keyword-only, as the options
        below).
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
        per-beat medians, plus ``n_beats``: the number of beats delineated. A beat whose own delineation raises
        is not among them, and counts as a beat without the waves in the half-of-the-beats rule.
        ``per_beat_points`` holds the points of every beat before the merge (dict): ``names`` (tuple of the
        point names p_onset, p_peak, p_offset, qrs_onset, qrs_offset, t_onset, t_peak, t_offset, u_onset, u_peak,
        u_offset: the last axis of the arrays), ``beats`` (1-D int array, the index in ``positions`` of each
        delineated beat: the rows), ``global`` (float array, beats x points: each beat's global points) and
        ``leads`` (float array, beats x leads x points: each beat's points per lead), both in 0-based samples of
        the average-beat axis (divide by ``fs`` for seconds), NaN = the beat does not have the point (absent or
        not delineated; the U columns of ``global`` are NaN: there is no global U wave), ``n_failed`` (count of
        the beats whose delineation raised; they have no row) and ``average`` ({"global": dict,
        "global_extremes": dict, "leads": list of dicts}: the average beat's own points before the merge, None =
        absent, a key left out = not delineated).
        The merge of the module description applied to ``per_beat_points`` gives the merged points of ``out``.

    Raises
    ------
    TypeError
        When ``ecg`` or ``positions`` is not given.

    References
    ----------
    Li Q, et al. Physiol Meas 2026;47:025011. doi:10.1088/1361-6579/ae3fe4

    Authors
    -------
    Reza Sameni, 2026
    """
    if ecg is None or positions is None:
        raise TypeError("ecg_delineate_per_beat_median: ecg and positions are required")
    # A vector (1-D, 1 x n or n x 1) is one lead, as in the MATLAB version.
    a = np.asarray(avg, dtype=float)
    a = a.reshape(1, -1) if a.ndim == 1 or 1 in a.shape else a
    x = np.asarray(ecg, dtype=float)
    x = x.reshape(1, -1) if x.ndim == 1 or 1 in x.shape else x
    # The average beat's own points are the fallback of every wave.
    if avg_delineation is None:
        from oset.ecg.delineation.ecg_delineate_avg_beat import ecg_delineate_avg_beat
        avg_delineation = ecg_delineate_avg_beat(a, fs, r_index, rr_ms, params, sv_leads, next_ms)
    dl = copy.deepcopy(avg_delineation)  # the caller's delineation is left unchanged
    # Each beat delineated alone on the average beat's axis, then the wave-by-wave medians.
    # Positions as a 1-D sample array, whatever the orientation. Non-integer positions (and r_index) are truncated
    # toward zero, so that MATLAB and Python cut the same beat windows.
    pos = np.asarray(positions, dtype=float).ravel().astype(int)
    fails = []
    outs = per_beat_outs(x, float(fs), pos, a.shape[1], int(r_index), rr_ms, next_ms,
                         params or {}, sv_leads, fails)
    # A beat whose delineation raised is a beat without the waves in the half-of-the-beats rule.
    beat_points = per_beat_points(dl, outs, len(fails))  # before the merge changes dl
    merge_beat_points(dl, list(outs.values()), len(fails))
    dl["n_beats"] = len(outs)
    dl["per_beat_points"] = beat_points
    return dl
