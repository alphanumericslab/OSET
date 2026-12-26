"""
atrial_event_select - The atrial events (P waves) of a record with discrete atrial
activity, chosen among the candidate events of an atrial peak detector: one P wave
per beat (the conducted P wave) and, beyond those, only the events that are atrial
waves by their timing or their morphology (non-conducted P waves of an AV block,
P waves of an atrial rhythm dissociated from the ventricles), not the residue of a
QRS-T complex that the cancellation left in.

1. The P wave of every beat: the candidate already matched to the beat (`beat_of`,
   e.g. the P wave of the beat's template; the last one when several are). Else,
   among the candidates not yet selected and matched to no beat whose onset lies
   after the preceding beat's QRS offset and at a PR interval within `pr_range_ms`
   before the beat's QRS onset, the latest candidate that matches the P template
   (correlation at least `corr_min`) or is clear of the preceding beat's T wave (its
   onset outside `hidden`; without `hidden`, after that beat's T offset). A beat
   without a finite QRS onset, or without such a candidate, has no P wave. 'Is there a P
   wave before every QRS ... is there a QRS after every P wave?' (Emory report,
   pp. 59-60).
2. Every other candidate is kept when it lies on the regular atrial rhythm marched
   out through the events (`on_rhythm`, e.g. oset.ecg.rhythm.
   atrial_rhythm_march, when that rhythm is faster than the ventricles: 'The hidden
   P waves can be found by measuring the regularity of the atrial rhythm (the P-P
   interval)', Emory report, p. 93) with a template correlation of at least `rhythm_corr_min`,
   or when it matches the P template (correlation at least
   `corr_min`) outside the samples where a QRS-T complex lies (`hidden`, where the
   residue of the cancellation looks like a wave), or inside them with a correlation
   of at least `hidden_corr_min`.
3. A candidate after the last beat whose QRS complex, if it were conducted, would
   not be complete within the record (its onset + the median PR of step 1 + `pr_tol_ms`
   + `qrs_ms` beyond `n_samples` - `edge_ms`) is the P wave of an incomplete beat: its AV
   relation cannot be judged and it is dropped when `drop_incomplete` (the count of
   P waves per QRS complex then is not biased by the cut).

Times are 0-based sample indices at the sampling frequency `fs` (Hz); durations are in
ms; NaN marks a point that was not delineated.

Revision History:
    2026: First release (ecg-diagnosis project, R90)
    2026: `hidden_corr_min` keeps only candidates inside `hidden` (a candidate outside it was
        kept on that lower threshold); step 1 of the description rewritten
    2026: Comments and help text
    2026: Step 3: the median PR leaves out the beats without a QRS onset (their NaN PR made the median NaN and
        silently turned step 3 off).
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2026

References:
    M. Fatemi, An Overview of Electrocardiography: Devices, Features and Diagnosis
    (Emory report, 2016), pp. 59-60 (a P wave before every QRS, a QRS after every P
    wave), pp. 93-94 (marching out the P waves).
    Kusumoto FM, Schoenfeld MH, Barrett C, et al. 2018 ACC/AHA/HRS Guideline on the
    Evaluation and Management of Patients With Bradycardia and Cardiac Conduction
    Delay. Circulation 2019;140:e382-e482. doi:10.1161/CIR.0000000000000628
    (non-conducted P waves of second-degree AV block on 'P waves with a constant rate').
    No published source gives the PR range, the correlation thresholds or the edge
    rule; they are parameters.
    Page numbers are PDF page indices.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def atrial_event_select(onsets, corr, beat_of, qrs_onset, qrs_offset, t_offset, fs, n_samples, on_rhythm=None,
                        hidden=None, corr_min=0.8, hidden_corr_min=None, rhythm_corr_min=None, pr_range_ms=(80.0, 400.0), pr_tol_ms=40.0, qrs_ms=100.0,
                        edge_ms=0.0, drop_incomplete=True):
    """Select the atrial events of a record among candidate events.

    Parameters
    ----------
    onsets : array_like of int
        0-based onsets (samples) of the candidate atrial events.
    corr : array_like of float
        Per candidate, its correlation with the P template (NaN when unknown).
    beat_of : array_like of int
        Per candidate, the index of the beat it is already matched to as that beat's P
        wave (e.g. by the beat's template), -1 when none.
    qrs_onset, qrs_offset, t_offset : array_like of float
        Per beat (increasing), QRS onset, QRS offset and T offset (samples, NaN when
        not delineated; a missing QRS offset counts as the onset).
    fs : float
        Sampling frequency (Hz).
    n_samples : int
        Length of the record (samples).
    on_rhythm : array_like of bool, optional
        Per candidate, True when it lies on an accepted regular atrial rhythm.
    hidden : array_like of bool, optional
        Per sample, True where a QRS-T complex lies.
    corr_min : float, optional
        Template correlation of a P wave. Default 0.8.
    hidden_corr_min : float, optional
        Template correlation of a P wave inside `hidden` (step 2); None: none is kept
        there by its morphology. Default None.
    rhythm_corr_min : float, optional
        Template correlation of a candidate on the atrial rhythm (step 2), so that the
        rhythm does not take in the residue it happens to cross; None: any. Default None.
    pr_range_ms : tuple of float, optional
        PR interval of a conducted P wave (ms). Default (80, 400).
    pr_tol_ms : float, optional
        Tolerance on the median PR of the incomplete-beat rule (ms). Default 40.
    qrs_ms : float, optional
        QRS duration of the incomplete-beat rule (ms), e.g. the dominant beat's. Default 100.
    edge_ms : float, optional
        Samples at the end of the record where a QRS is not detected (ms). Default 0.
    drop_incomplete : bool, optional
        Drop the P waves of an incomplete last beat (step 3). Default True.

    Returns
    -------
    keep : ndarray of bool
        Per candidate, True when it is selected.
    reason : list of str
        Per candidate: "beat" (the P wave of a beat), "rhythm" (on the atrial rhythm),
        "morphology" (a P wave by its template), "incomplete" (dropped, step 3) or
        "residue" (dropped).
    beat_p : ndarray of int
        Per beat, the index of its P wave among the candidates (-1: none).
    """
    on = np.asarray(onsets, dtype=float).ravel()
    cc = np.asarray(corr, dtype=float).ravel()
    bo = np.asarray(beat_of, dtype=int).ravel()
    q = np.asarray(qrs_onset, dtype=float).ravel()
    qo = np.asarray(qrs_offset, dtype=float).ravel()
    to = np.asarray(t_offset, dtype=float).ravel()
    # A missing QRS offset counts as the QRS onset.
    qo = np.where(np.isfinite(qo), qo, q)
    ne, nb = on.size, q.size
    rhy = np.zeros(ne, bool) if on_rhythm is None else np.asarray(on_rhythm, dtype=bool).ravel()
    hid = None if hidden is None else np.asarray(hidden, dtype=bool).ravel()
    # Candidates that match the P template; s converts ms to samples.
    good = np.isfinite(cc) & (cc >= corr_min)
    s = fs / 1000.0
    keep = np.zeros(ne, bool)
    reason = ["residue"] * ne
    beat_p = np.full(nb, -1, dtype=int)
    # Step 1: the P wave of every beat. A candidate already matched to the beat wins (the last one when several).
    for i in range(nb):
        core = np.flatnonzero(bo == i)
        if core.size:
            k = int(core[-1])
        else:
            if not np.isfinite(q[i]):
                continue
            # Unselected, unmatched candidates after the preceding QRS offset at a PR within pr_range_ms (ms).
            lo = qo[i - 1] if i > 0 and np.isfinite(qo[i - 1]) else -np.inf  # the first beat has no preceding QRS
            pr = (q[i] - on) / s
            j = np.flatnonzero((on > lo) & (pr >= pr_range_ms[0]) & (pr <= pr_range_ms[1]) & ~keep & (bo < 0))
            if not j.size:
                continue
            # A candidate inside a QRS-T complex (or, without `hidden`, before the preceding T offset) may be the
            # residue of the cancellation; it is taken only when it also matches the P template.
            if hid is not None:
                in_t = _in(hid, on[j])
            else:
                in_t = on[j] <= (to[i - 1] if i > 0 and np.isfinite(to[i - 1]) else -np.inf)  # i = 0: no preceding T
            clear = good[j] | ~in_t
            if not clear.any():
                continue
            # The latest admissible candidate, the one nearest the QRS onset.
            k = int(j[clear][-1])
        keep[k] = True
        reason[k] = "beat"
        beat_p[i] = k
    # Step 2: other candidates, kept on the atrial rhythm (with an optional template check, so the rhythm does not take
    # in the residue it crosses) or by their morphology: corr_min outside `hidden`, hidden_corr_min inside it.
    for k in range(ne):
        if keep[k]:
            continue
        if rhy[k] and (rhythm_corr_min is None or (np.isfinite(cc[k]) and cc[k] >= rhythm_corr_min)):
            keep[k], reason[k] = True, "rhythm"
        else:
            inside = bool(_in(hid, [on[k]])[0])
            if (good[k] and not inside) or (hidden_corr_min is not None and inside and np.isfinite(cc[k])
                                            and cc[k] >= hidden_corr_min):
                keep[k], reason[k] = True, "morphology"
    # Step 3: after the last QRS onset, a non-beat P wave whose conducted QRS (median PR of step 1 + pr_tol_ms + qrs_ms)
    # would end within edge_ms of the record end belongs to an incomplete beat. Without any beat P wave (with a QRS
    # onset) there is no PR.
    if drop_incomplete and nb:
        prs = [(q[i] - on[beat_p[i]]) / s for i in range(nb) if beat_p[i] >= 0 and np.isfinite(q[i])]
        if prs:
            pr_med = float(np.median(prs))
            last = np.nanmax(q) if np.isfinite(q).any() else -np.inf  # no QRS onset known: every candidate is after
            lim = n_samples - edge_ms * s
            for k in range(ne):
                if keep[k] and reason[k] != "beat" and on[k] > last and \
                        on[k] + (pr_med + pr_tol_ms + qrs_ms) * s >= lim:
                    keep[k], reason[k] = False, "incomplete"
    return keep, reason, beat_p


def _in(mask, idx):
    """mask[idx] for float sample indices: rounded to the nearest sample and clipped to the mask's range (all False
    without a mask)."""
    idx = np.asarray(idx, dtype=float).ravel()
    if mask is None:
        return np.zeros(idx.size, bool)
    k = np.clip(np.round(idx).astype(int), 0, mask.size - 1)
    return mask[k]
