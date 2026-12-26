"""
beat_classify_12lead - Class of every beat of a delineated 12-lead ECG and whether it is usable for
measurement.

Revision History:
    2026: First release (ecg-diagnosis project, R90, R93: ecg_diagnosis/delineate/detections/beats.py)
    2026: Moved to OSET from ecg-diagnosis (step 3b of the migration)
    2026: With a quality map in which no lead is present, no beat is usable (every lead was counted as
        present); with leads present but no independent one, the artifact share is taken over
        the present leads, derived ones included (the correlation alone decided before)
    2026: p_corr_lag_ms exposed as a parameter (was a module constant), default unchanged; the premature
        RR ratio 0.9 is empirical, its vendor citation removed
    2026: p_premature_ratio, the PP-ratio limit of a premature P wave (was premature_ratio, the RR-ratio limit of
        premature QRS complexes); default premature_ratio, results unchanged
    2026 (v5.1.0): An incomplete beat of the delineation (beat_labels -1: a beat the record does not wholly
        contain) is "unclassified" and not usable; compensatory_pause_tol (default 1.2) passed to
        beat_class_rhythm: the beat after a premature beat is exempt from the escape test only when its pause is
        compensatory or shorter (5.0.0: numpy.inf for the dominant shape, 0 for a narrow other shape)
    2026 (v5.1.0): ecg may be samples x leads, as ecg_delineate_12lead and the MATLAB version accept it (it raised
        ValueError).
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg._detections_12lead import (
    INDEPENDENT,
    MS_PER_S,
    PACED_KINDS,
    DelineationView,
    artifact_windows,
    atrial_state,
    corr_at,
    local_p_search,
)
from oset.ecg.rhythm.beat_class_rhythm import beat_class_rhythm


def _beat_inputs(v, a, p):
    """Per-beat inputs of the beat classifier of beat_classify_12lead.

    Returns, per beat, the QRS onset and end (samples), the QRS duration (ms), the PR interval (ms), the P wave's
    template correlation and whether it is a distinct premature P wave. A beat without a delineated QRS onset gets
    its cluster's median onset-to-R distance (the distance belongs to the QRS shape, which the beats of a cluster
    share); an incomplete beat (label -1, no cluster) gets the dominant cluster's, kept inside the record. The P wave of a beat is the latest atrial event of atrial_activity_12lead between the previous QRS onset
    and the beat's QRS onset (the one that may conduct it). It is distinct (``p_clear``) when it lies after the
    previous beat's T end, not hidden in it, and comes early on the atrial cycle: its PP interval below
    ``p_premature_ratio`` times the sinus PP (the median PP between consecutive dominant beats, else of all the
    events). Without atrial events PR and correlation are NaN and every P wave counts as distinct (the classifier's
    default; with no PR the flag never decides a class)."""
    nb = len(v.beats)
    r = np.asarray([b["r_peak"] for b in v.beats], float)
    labels = v.labels if v.labels.size == nb else np.zeros(nb, dtype=int)
    on = np.array([np.nan if b["points"].get("qrs_onset") is None else b["points"]["qrs_onset"] for b in v.beats],
                  float)
    off = np.array([np.nan if b["points"].get("qrs_offset") is None else b["points"]["qrs_offset"]
                    for b in v.beats], float)
    # A beat without a delineated QRS onset: its cluster's median distance from the R-peak (the onset-to-R distance
    # belongs to the QRS shape, which the beats of a cluster share; the median is robust to a mis-delineated member)
    for k in np.unique(labels):
        m = labels == k
        d = on[m] - r[m]
        if np.any(np.isfinite(d)):
            fill = np.nanmedian(d)
            on[m & ~np.isfinite(on)] = r[m & ~np.isfinite(on)] + fill
    # An incomplete beat (label -1: no cluster, no points) gets the dominant cluster's median distance, kept inside
    # the record: the beat is still a QRS complex of the record for the RR and PR relations of its neighbors
    d0 = on[labels == 0] - r[labels == 0]
    inc = (labels < 0) & ~np.isfinite(on)
    if inc.any() and np.any(np.isfinite(d0)):
        on[inc] = np.clip(r[inc] + np.nanmedian(d0), 0, v.signals.shape[1] - 1)
    qrs = (off - on) * MS_PER_S / v.fs
    merged = a.get("merged")
    pr = np.full(nb, np.nan)
    pc = np.full(nb, np.nan)
    clear = np.ones(nb, bool)
    if merged is not None:
        po = np.asarray([o for o, _, _ in merged], float)
        cc = np.asarray([c for _, c, _ in merged], float)
        # The sinus PP interval: the median interval between the P waves of consecutive dominant beats, else
        # the median interval of all the atrial events
        cp = {i: o for i, o, _ in a.get("core_p", [])}
        spp = [(cp[i] - cp[i - 1]) * MS_PER_S / v.fs for i in cp if i - 1 in cp
               and v.beats[i]["normal"] and v.beats[i - 1]["normal"]]
        if spp:
            sinus_pp = float(np.median(spp))
        else:
            sinus_pp = float(np.median(np.diff(po))) * MS_PER_S / v.fs if po.size > 2 else np.nan
        # The P wave of every beat: the latest event after the previous QRS onset (an earlier one belongs to the
        # previous beat). It is distinct when after the previous T end and early on the atrial cycle.
        for i in range(nb):
            if not np.isfinite(on[i]):
                continue
            lo = on[i - 1] if i > 0 and np.isfinite(on[i - 1]) else -np.inf
            j = np.flatnonzero((po > lo) & (po < on[i]))
            if j.size:
                pr[i] = (on[i] - po[j[-1]]) * MS_PER_S / v.fs
                pc[i] = cc[j[-1]]
                t_prev = v.beats[i - 1]["points"].get("t_offset") if i > 0 else None
                k = j[-1]
                early = k > 0 and np.isfinite(sinus_pp) and \
                    (po[k] - po[k - 1]) * MS_PER_S / v.fs < p["p_premature_ratio"] * sinus_pp  # atrial prematurity
                clear[i] = bool((t_prev is None or po[k] > t_prev) and early)
    return {"r": r, "labels": labels, "qrs_onset": on, "qrs_offset": off, "qrs_ms": qrs, "pr_ms": pr, "p_corr": pc,
            "p_clear": clear, "atrial": a.get("activity")}


def _premature_p(v, a, bi, cls, p):
    """Second look for the P wave of every narrow premature beat classed junctional (bi updated in place).

    The P wave of a premature atrial beat is 'premature, abnormal' (Emory report), often small or on the preceding T
    wave, below the record-wide threshold of the atrial peaks; without it the beat reads junctional. The local search
    of atrial_activity_12lead looks from the longest PR of ``pr_range_ms`` before the QRS onset (not before the
    preceding QRS offset + ``premature_p_guard_ms``) to the QRS onset; a P wave found at least the shortest PR before
    the QRS onset gives the beat its PR, its template correlation (best lag within ``p_corr_lag_ms``) and a distinct
    P wave. Only with discrete atrial activity (in fibrillation or flutter no P wave is sought). Returns the beats
    changed."""
    if not a or a.get("activity") != "discrete_p" or not p["premature_p_search"]:
        return []
    fs = v.fs
    out = []
    for i, c in enumerate(cls):
        if c != "junctional_premature" or i == 0 or not np.isfinite(bi["qrs_onset"][i]):
            continue
        # Search window: the longest PR before the QRS onset, kept clear of the preceding QRS
        q = bi["qrs_onset"][i]
        lo = q - p["pr_range_ms"][1] * fs / MS_PER_S
        prev_off = bi["qrs_offset"][i - 1]
        if np.isfinite(prev_off):
            lo = max(lo, prev_off + p["premature_p_guard_ms"] * fs / MS_PER_S)
        # A P wave closer to the QRS than the shortest PR cannot conduct it
        o = local_p_search(a, lo, q, fs)
        if o is None or (q - o) * MS_PER_S / fs < p["pr_range_ms"][0]:
            continue
        bi["pr_ms"][i] = (q - o) * MS_PER_S / fs
        bi["p_corr"][i] = corr_at(a, o, fs, p["p_corr_lag_ms"])
        bi["p_clear"][i] = True
        out.append(i)
    return out


def _usable(v, pacing, quality, p):
    """Per beat True when it is fit for measurement (the usable flag of beat_classify_12lead).

    A beat is usable when its QRS correlates with its shape cluster's template at least
    ``usable_min_corr`` (no QRS distorted by noise), and fewer than ``usable_artifact_share`` of the present
    independent leads have artifact in the 1-s window of its R peak (the stroke count of sqi_ecg_12lead). The
    linearly independent leads I, II, V1-V6 are used (a derived limb lead repeats I and II; all leads when none of
    them is delineated); without quality, all of them count as present; with a quality in which no lead is
    present, no beat is usable; with leads present but none of the independent ones (e.g. only aVR, aVL, aVF), the
    share is taken over the present leads, derived ones included (III, aVR, aVL, aVF). These fallbacks keep the
    artifact test on recorded leads: a share over leads that are not present would be 0 and let the correlation
    alone decide."""
    nb = len(v.beats)
    # A quality that marks no lead present: nothing was recorded, so no beat is fit for measurement
    if quality is not None and not any(quality["present"]):
        return [False] * nb
    corr = v.cluster_corr if v.cluster_corr.size == nb else np.ones(nb)
    # Leads of the artifact test: the independent leads I, II, V1-V6 (all leads when none is delineated)
    rows = [v.leads.index(lead) for lead in INDEPENDENT if lead in v.leads]
    if not rows:
        rows = list(range(len(v.leads)))
    # Leads present but no independent one: the share over the present leads, derived ones included
    if quality is not None and not any(quality["present"][i] for i in rows):
        rows = list(range(len(v.leads)))
    art, _, starts = artifact_windows(v.raw, v.fs, pacing, p["stroke_uv"], p["strokes_per_s"],
                                      p["stroke_counts_as"], p["mains_hz"], p["mains_q"])
    art = art[rows]
    present = np.ones(len(rows), bool)
    if quality is not None:
        present = np.array([bool(quality["present"][i]) for i in rows], bool)
    # Per beat: the 1-s artifact window that holds its R-peak, and the share of present leads with artifact there
    out = []
    for i, b in enumerate(v.beats):
        w = int(np.clip(np.searchsorted(starts, b["r_peak"], side="right") - 1, 0, max(len(starts) - 1, 0)))
        share = float(art[present, w].mean()) if art.shape[1] and present.any() else 0.0
        out.append(bool(corr[i] >= p["usable_min_corr"] and share < p["usable_artifact_share"]))
    return out


def beat_classify_12lead(ecg, fs, delineation, lead_names=None, *, atrial=None, pacing=None, quality=None,
                         premature_ratio=0.9, escape_ratio=1.2, p_premature_ratio=None, pr_range_ms=(80.0, 400.0),
                         p_corr_min=0.8, wide_qrs_ms=120.0, wide_delta_ms=20.0, pr_tol_ms=20.0, interp_sum_ratio=1.3,
                         fusion_pr_ms=40.0, pac_marked_ratio=None, pac_pr_delta_ms=60.0, premature_p_search=True,
                         premature_p_guard_ms=40.0, usable_min_corr=0.5, usable_artifact_share=0.5, stroke_uv=100.0,
                         strokes_per_s=16, stroke_counts_as="cycle", mains_hz=(50.0, 60.0), mains_q=30.0,
                         p_corr_lag_ms=20.0, compensatory_pause_tol=1.2):
    """Class of every beat of a delineated 12-lead ECG and whether it is usable for measurement.

    Each beat is classed as dominant, premature atrial / junctional / ventricular, ventricular interpolated, fusion,
    aberrant, junctional / ventricular escape, paced (atrial, ventricular, AV, biventricular) or unclassified, and
    flagged usable when noise does not make it unfit for measurement.

    Method. The classes follow the rhythm classifier oset.ecg.rhythm.beat_class_rhythm, which judges every beat by
    its QRS shape cluster (the delineation's dominant cluster 0 against the others), its QRS width (wide from
    ``wide_qrs_ms``, or the dominant QRS + ``wide_delta_ms``), its timing (the RR ratio against the local RR of the
    dominant beats: premature below ``premature_ratio``, late above ``escape_ratio``) and the P wave before it (a PR
    within ``pr_range_ms``; the sinus P wave when it correlates with the P template at least ``p_corr_min``). The
    stages are:

    1. Per-beat inputs (``_beat_inputs``): the QRS points of the delineation (a beat without a delineated QRS onset
       gets its cluster's median onset-to-R distance) and, from atrial_activity_12lead, the P wave that may conduct
       each beat (the latest P onset after the previous QRS onset and before the beat's QRS onset), its correlation
       with the P template of the average beat and whether it is a distinct premature P wave (after the previous T
       end and early on the atrial cycle).
    2. The paced kind of every beat from pacing_analysis_12lead, which wins over the other rules (spikes of unknown
       chamber do not make a beat paced).
    3. Classification. With atrial fibrillation or flutter, the P-wave and prematurity rules of supraventricular
       beats do not apply (the classifier's ``atrial`` input).
    4. A second look for the P wave of every narrow premature beat classed junctional (``_premature_p``,
       ``premature_p_search``). The P wave of a premature atrial beat is 'premature, abnormal', often small or on
       the preceding T wave, below the record-wide threshold of the atrial peaks, so the beat first reads
       junctional. The search runs from the longest PR of ``pr_range_ms`` before the QRS onset (not before the
       preceding QRS offset + ``premature_p_guard_ms``) to the QRS onset; a P wave found there, at least the
       shortest PR before the QRS, gives the beat its PR and its template correlation, and the classes are
       computed again.
    5. The usable flag (``_usable``): False when the beat's QRS correlates with its cluster template below
       ``usable_min_corr`` (a QRS distorted by noise), or when its 1-s window has artifact (more than
       ``strokes_per_s`` strokes of ``stroke_uv``, as in sqi_ecg_12lead) in at least ``usable_artifact_share`` of
       the present independent leads (I, II, V1-V6; the share is not from the cited sources).

    Parameters
    ----------
    ecg : array_like
        The recorded ECG given to ecg_delineate_12lead (leads x samples, uV; samples x leads is accepted when its
        column count, and not its row count, is the number of lead names, or of delineated leads without
        ``lead_names``), for the artifact test.
    fs : float
        Sampling frequency (Hz).
    delineation : dict
        The result of oset.ecg.delineation.ecg_delineate_12lead.
    lead_names : sequence of str, optional
        The lead names given with ``ecg``; without them ``ecg`` has one row per delineated lead, in the order of
        ``delineation["leads"]``.
    atrial : dict, optional
        The result of oset.ecg.rhythm.atrial_activity_12lead (the P waves and the type of atrial activity); without
        it no P wave is known and the activity is taken as discrete P waves.
    pacing : dict, optional
        The result of oset.ecg.pacing.pacing_analysis_12lead (paced beats; spikes removed before the artifact test).
    quality : dict, optional
        The result of oset.sqi.sqi_ecg_12lead (the present leads of the artifact test; when it marks no lead
        present, no beat is usable; when it marks leads present but no independent one, the share is taken over the
        present leads, derived ones included). Without it, every lead counts as present.
    premature_ratio, escape_ratio : float, default 0.9, 1.2
        RR-ratio limits of a premature and a late beat (unitless; the premature limit is empirical, no record; the
        late limit as MEANS '> 1.2').
    p_premature_ratio : float, optional
        PP-ratio limit of a premature P wave (unitless): a P wave is a distinct premature P wave (``p_clear``) when
        its PP interval is below p_premature_ratio times the sinus PP. None (default): the value of
        ``premature_ratio``.
    pr_range_ms : tuple of float, default (80.0, 400.0)
        PR range of a P wave that may conduct the QRS (ms; normal PR 120-200, a profound first-degree block 400,
        the lower limit admits short-PR conduction).
    p_corr_min : float, default 0.8
        Correlation from which the P wave is the sinus P wave (unitless).
    wide_qrs_ms, wide_delta_ms : float, default 120.0, 20.0
        Wide QRS: at least wide_qrs_ms, or the dominant QRS + wide_delta_ms (ms).
    pr_tol_ms : float, default 20.0
        PR tolerance of a conducted premature P wave (ms).
    interp_sum_ratio : float, default 1.3
        Largest (RR before + RR after) / reference RR of an interpolated beat (unitless).
    fusion_pr_ms : float, default 40.0
        PR shortening of a fusion beat (ms).
    pac_marked_ratio : float, optional
        RR ratio below which a premature beat with a sinus-like P wave is atrial premature (unitless; None: off).
    pac_pr_delta_ms : float, default 60.0
        A premature beat whose PR differs from the dominant PR by more than this is atrial premature (ms; None:
        off).
    premature_p_search : bool, default True
        The second look for the P wave of a premature beat.
    premature_p_guard_ms : float, default 40.0
        The second look starts at least this after the preceding QRS offset (ms).
    usable_min_corr : float, default 0.5
        Smallest correlation of a usable beat with its cluster template (unitless).
    usable_artifact_share : float, default 0.5
        Share of the present independent leads (the present leads when none of them is present) with artifact in
        the beat's 1-s window from which it is not usable (unitless).
    stroke_uv, strokes_per_s, stroke_counts_as, mains_hz, mains_q :
        The artifact test, as oset.sqi.sqi_ecg_12lead (uV, count, "cycle" or "excursion", Hz, unitless).
    p_corr_lag_ms : float, default 20.0
        Best-lag range of the correlation of a premature beat's P wave (the second look) with the P template (ms), as
        ``p_corr_lag_ms`` of atrial_activity_12lead.
    compensatory_pause_tol : float, default 1.2
        Tolerance (unitless) of the compensatory pause that exempts the beat after a premature beat from the
        escape test: exempt when RR(i-1) + RR(i) <= 2 x reference RR x this (``compensatory_pause_tol`` of
        beat_class_rhythm, where the default is justified; numpy.inf: exempt whatever the pause; 0: never).

    Returns
    -------
    out : dict
        Always the same keys (per-beat lists and arrays over the beats of the delineation).

        ``beat_class`` : list of str
            "dominant", "atrial_premature", "junctional_premature", "ventricular_premature",
            "ventricular_interpolated", "fusion", "aberrant", "junctional_escape", "ventricular_escape",
            "atrial_paced", "ventricular_paced", "av_paced", "biventricular_paced" or "unclassified". An incomplete
            beat of the delineation (``beat_labels`` -1, listed in its ``incomplete_beats``: a beat the record does
            not wholly contain) is "unclassified": its shape was not judged. It still counts as a beat in the RR
            intervals of its neighbors.
        ``usable`` : list of bool
            An incomplete beat is not usable.
        ``qrs_onset``, ``qrs_offset`` : 1-D float array
            The QRS points used (0-based samples, record axis; a missing onset filled from the cluster; NaN missing).
        ``qrs_ms``, ``pr_ms`` : 1-D float array
            QRS duration and PR interval of every beat (ms; NaN missing).
        ``p_corr`` : 1-D float array
            Correlation of the beat's P wave with the P template (NaN unknown).
        ``p_clear`` : 1-D bool array
            The beat's P wave is a distinct premature P wave.
        ``premature_p_found`` : list of int
            Beats (0-based indices) whose P wave the second look found.
        ``info`` : dict
            The details of beat_class_rhythm (``dominant_qrs_ms``, ``rr_ratio``, ``has_p``, ...).

    Notes
    -----
    With a quality that marks no lead present, no beat is usable (nothing was recorded to measure). With leads
    present but no independent one (e.g. only aVR, aVL, aVF), the artifact share is taken over the present leads,
    derived ones included, so that the artifact test stays on recorded leads.

    References
    ----------
    Welch Allyn. MEANS ECG Physicians' Manual for Welch Allyn CP Series Electrocardiographs, DIR 80011564 Ver F,
    2016: RR ratio limit 1.2 of escape beats.

    Philips. DXL ECG Algorithm Physician's Guide, 453564106411 Rev J, 2025: premature and interpolated complexes;
    the AFACT artifact criterion.

    Fatemi, M. An Overview of Electrocardiography: Devices, Features and Diagnosis, technical report (the Emory
    report), May 2016, unpublished: normal PR 120-200 ms; 'a premature, abnormal P wave'.

    Drezner, J. A., et al. (2017). International criteria for electrocardiographic interpretation in athletes:
    consensus statement. British Journal of Sports Medicine, 51, 704-731. doi:10.1136/bjsports-2016-097331 (a
    profound first-degree block reaches 400 ms).

    Examples
    --------
    Beat classes of a delineated 12-lead ECG (12 x N, uV, sampled at ``fs``):

    >>> d = ecg_delineate_12lead(ecg, fs, lead_names)  # doctest: +SKIP
    >>> at = atrial_activity_12lead(d, fs)  # doctest: +SKIP
    >>> out = beat_classify_12lead(ecg, fs, d, lead_names, atrial=at)  # doctest: +SKIP
    >>> pvc = [i for i, c in enumerate(out["beat_class"]) if c == "ventricular_premature"]  # doctest: +SKIP
    """
    if p_premature_ratio is None:
        p_premature_ratio = premature_ratio  # one prematurity limit for P waves and QRS complexes
    p = {"premature_ratio": premature_ratio, "p_premature_ratio": p_premature_ratio, "pr_range_ms": pr_range_ms,
         "premature_p_search": premature_p_search,
         "premature_p_guard_ms": premature_p_guard_ms, "usable_min_corr": usable_min_corr,
         "usable_artifact_share": usable_artifact_share, "stroke_uv": stroke_uv, "strokes_per_s": strokes_per_s,
         "stroke_counts_as": stroke_counts_as, "mains_hz": mains_hz, "mains_q": mains_q, "p_corr_lag_ms": p_corr_lag_ms}
    v = DelineationView(delineation, fs, ecg, lead_names)
    nb = len(v.beats)
    # No beats: the empty result, with the classifier's details and their fixed keys
    if nb == 0:
        _, info = beat_class_rhythm(np.zeros(0, dtype=int), v.fs, [], np.zeros(0), np.zeros(0), np.zeros(0), None,
                                    "discrete_p", p_clear=np.zeros(0, dtype=bool))
        return {"beat_class": [], "usable": [], "qrs_onset": np.zeros(0), "qrs_offset": np.zeros(0),
                "qrs_ms": np.zeros(0), "pr_ms": np.zeros(0), "p_corr": np.zeros(0),
                "p_clear": np.zeros(0, dtype=bool), "premature_p_found": [], "info": info}
    # Per-beat inputs and paced kinds (spikes of unknown chamber do not make a beat paced)
    a = atrial_state(atrial)
    bi = _beat_inputs(v, a, p)
    paced = None
    if pacing is not None and pacing.get("examined") and len(pacing.get("beat_paced", ())) == nb:
        paced = [k if k in PACED_KINDS else None for k in pacing["beat_paced"]]
    # Classification; without an atrial analysis the activity is taken as discrete P waves
    dominant = [bool(b["normal"]) for b in v.beats]
    activity = bi["atrial"] if bi["atrial"] is not None else "discrete_p"
    kw = {"premature_ratio": premature_ratio, "escape_ratio": escape_ratio, "pr_range_ms": pr_range_ms,
          "p_corr_min": p_corr_min, "wide_qrs_ms": wide_qrs_ms, "wide_delta_ms": wide_delta_ms, "pr_tol_ms": pr_tol_ms,
          "interp_sum_ratio": interp_sum_ratio, "fusion_pr_ms": fusion_pr_ms, "pac_marked_ratio": pac_marked_ratio,
          "pac_pr_delta_ms": pac_pr_delta_ms, "compensatory_pause_tol": compensatory_pause_tol}
    # An incomplete beat (no shape cluster: the record does not wholly contain it) is unclassified
    incomplete = np.flatnonzero(v.labels < 0) if v.labels.size == nb else np.zeros(0, dtype=int)

    def classify():
        c, inf = beat_class_rhythm(bi["r"], v.fs, dominant, bi["qrs_ms"], bi["pr_ms"], bi["p_corr"], paced, activity,
                                   p_clear=bi["p_clear"], **kw)
        for i in incomplete:
            c[i] = "unclassified"
        return c, inf

    cls, info = classify()
    # Second look for the P waves of premature beats classed junctional; classify again when one is found
    found = _premature_p(v, a, bi, cls, p)
    if found:
        cls, info = classify()
    # Usable flag: cluster correlation and artifact in the 1-s window of each beat
    usable = _usable(v, pacing, quality, p)
    for i in incomplete:
        usable[i] = False
    return {"beat_class": list(cls), "usable": usable, "qrs_onset": bi["qrs_onset"],
            "qrs_offset": bi["qrs_offset"], "qrs_ms": bi["qrs_ms"], "pr_ms": bi["pr_ms"], "p_corr": bi["p_corr"],
            "p_clear": np.asarray(bi["p_clear"], dtype=bool), "premature_p_found": [int(i) for i in found],
            "info": info}
