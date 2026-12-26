"""
pacing_analysis_12lead - Pacemaker analysis of a delineated 12-lead ECG: the pace spikes and their chambers, the
paced beats, the spike count per lead, right-ventricular paced rhythm, enough unpaced beats, and spikes before the
P waves and the QRS complexes.

The pace spikes are detected on the recorded ECG (oset.ecg.pacing.pace_spike_detect on the 8 independent leads I,
II, V1-V6, at least ``min_channels`` at once), assigned to the beats of the delineation and to a chamber
(oset.ecg.pacing.pace_spike_classify), and counted per lead (the spike's residual above ``amp_th_uv`` in that lead).

- RV_paced_rhythm: right-ventricular pacing gives 'a pattern similar to that of LBBB' with 'a predominantly positive
  QRS in lead I and negative QRS in leads III and V1' (Jennings et al. 2009, citing Ammann et al. 2005): at least
  ``rv_min_paced_share`` of the beats ventricular- or AV-paced, the QRS at least ``rv_min_qrs_ms`` wide, the QRS of
  the average beat negative in ``rv_negative_leads`` and positive in ``rv_positive_leads``. False without spikes;
  None when spikes of unknown chamber could change the answer or a polarity cannot be told.
  Why lead III is not in the default ``rv_negative_leads`` (("V1",)): the criterion quoted above (positive I,
  negative III and V1) refers to Ammann et al. 2005, whose algorithm reads leads V1 and I only and was tested with
  the right-ventricular lead in the apex only. Apical pacing gives a superior (left-deviated) frontal axis, hence a
  negative III; septal pacing gives a less left-deviated axis (Mala et al. 2020), and with the right-ventricular lead
  in the outflow tract the paced frontal axis is often inferior (Barold et al. 2005), so lead III may be positive and
  a negative-III rule would miss these right-ventricular sites. Lead V1 is the lead that separates right-ventricular
  pacing (LBBB-like, negative V1) from left-ventricular or biventricular pacing (RBBB-like, often positive V1; Barold
  et al. 2005). For an apical-only rule add "III": ``rv_negative_leads=("V1", "III")``.
- A spike inside the QRS of a beat (after its QRS onset + ``after_ms``, not after its delineated QRS offset) is
  attached to no beat: a stimulus in a QRS did not start it (``spike_in_qrs``; the delineated QRS offsets are passed
  to pace_spike_classify). Its chamber is "unknown" by default, "ventricular" with ``spike_in_qrs="ventricular"``
  (pseudo-fusion: ventricular timing without capture; the beat is not paced by it and the spike does not count as
  an open question in the record flags). ``spike_in_qrs="next_beat"`` is OSET 5.0.0: the QRS is taken to end
  ``after_ms`` after the R peak, and a later spike in a wide QRS goes to the next beat (often as "atrial").
- enough_unpaced: at least ``min_unpaced_beats`` beats without a spike (a beat without an attached spike may still
  own one of the spikes attached to no beat; None when that decides it).
- pace_spike_before_P / pace_spike_before_QRS: at least ``min_paced_share`` of the dominant beats have an atrial /
  a ventricular or biventricular spike (None when spikes of unknown chamber could change the answer).

Detection limit: at 500 Hz a stimulus of 0.2-0.5 ms is seen only when the recorder leaves a trace of it (see
pace_spike_detect); an empty spike list means 'none found in the samples', not 'no pacemaker'.

Thresholds that no cited source prints are chosen on PTB-XL 500 Hz records; the
biventricular limit ``bv_ms`` is Jennings et al.'s 'within 50ms'.

Revision History:
    2026: First release (ecg-diagnosis project); moved to OSET, with a MATLAB port kept in sync.
    2026: Help explains why the default rv_negative_leads is ("V1",) without III (pacing-site dependence of the
        frontal axis); no code change.
    2026 (v5.1.0): spike_in_qrs ("unknown" default, "ventricular", "next_beat"): the delineated QRS offsets are
        passed to pace_spike_classify, so a spike late in a wide QRS is attached to no beat (5.0.0, "next_beat":
        attached to the next beat, as an atrial stimulus when that beat follows within max_lead_ms)
    2026 (v5.1.0): ecg may be samples x leads, as ecg_delineate_12lead and the MATLAB version accept it (it raised
        ValueError).

Authors:
    Reza Sameni, 2026: Python version and MATLAB port

References:
    J. A. A. Fairweather, P. Johnston, S. Luo, P. W. Macfarlane, Computer analysis of implanted cardiac pacemaker
    rhythm, Computers in Cardiology 2007;34:193-196, doi:10.1109/CIC.2007.4745454.
    M. Jennings, B. Devine, S. Luo, P. W. Macfarlane, Enhanced software based detection of implanted cardiac
    pacemaker stimuli, Computers in Cardiology 2009;36:833-836.
    P. Ammann, C. Sticherling, D. Kalusche, et al., An electrocardiogram-based algorithm to detect loss of left
    ventricular capture during cardiac resynchronization therapy, Ann Intern Med 2005;142:968-973.
    doi:10.7326/0003-4819-142-12_part_1-200506210-00006 (leads V1 and I; RV lead in the apex only).
    S. S. Barold, B. Herweg, M. Giudici, Electrocardiographic follow-up of biventricular pacemakers, Ann Noninvasive
    Electrocardiol 2005;10:231-255. doi:10.1111/j.1542-474X.2005.10201.x (LV pacing: RBBB pattern in V1; RV
    outflow-tract lead: inferior paced axis).
    A. Mala, P. Osmancik, D. Herman, et al., Can QRS morphology be used to differentiate between true septal vs.
    apparently septal lead placement?, Eur Heart J Suppl 2020;22(Suppl F):F14-F22. doi:10.1093/eurheartj/suaa094
    (apical pacing: more left-deviated axis than septal pacing).
    K. Thygesen et al., Fourth universal definition of myocardial infarction (2018), Circulation
    2018;138:e618-e651. doi:10.1161/CIR.0000000000000617 (right ventricular paced rhythms).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.ecg._detections_12lead import INDEPENDENT, DelineationView
from oset.ecg.pacing.pace_spike_classify import pace_spike_classify
from oset.ecg.pacing.pace_spike_detect import pace_spike_detect

#: Samples around a spike (before, after) in which its residual is read per lead: at 500 Hz a stimulus shorter than
#: a sample is smeared over one or two samples by the recorder's anti-alias filter (see pace_spike_detect). Given in
#: samples on purpose: the anti-alias filter, and so the smear, scales with fs.
SPIKE_SPAN = (1, 1)


def _qrs_polarity(v, lead):
    """+1 / -1 when the average beat's QRS of the lead is predominantly positive / negative (the larger of the
    largest positive and negative deflections from the QRS-onset level), None when it cannot be told.

    The lead's own QRS onset and end are used when the average beat has them, else the global ones; None without
    the lead's average beat, without QRS points or with fewer than two QRS samples."""
    beat, pts = v.avg.get(lead), v.avg_points.get(lead, {})
    on = pts.get("qrs_onset", v.detection_points.get("qrs_onset"))
    off = pts.get("qrs_offset", v.detection_points.get("qrs_offset"))
    if beat is None or on is None or off is None or off <= on:
        return None
    seg = np.asarray(beat, float)[mround(on):mround(off) + 1]
    if seg.size < 2:
        return None
    seg = seg - seg[0]
    return 1 if seg.max() >= -seg.min() else -1


def _qrs_ms(v):
    """QRS duration (ms) of the average beat: from the global QRS onset and end, else from the earliest lead onset
    to the latest lead end (the multilead QRS); None without QRS points."""
    g = v.detection_points
    if g.get("qrs_onset") is not None and g.get("qrs_offset") is not None:
        return v.ms(g["qrs_offset"] - g["qrs_onset"])
    ons = [p.get("qrs_onset") for p in v.avg_points.values() if p.get("qrs_onset") is not None]
    offs = [p.get("qrs_offset") for p in v.avg_points.values() if p.get("qrs_offset") is not None]
    return v.ms(max(offs) - min(ons)) if ons and offs else None


def _rv_paced_rhythm(v, beat_paced, n_unattached, p):
    """Right-ventricular paced rhythm: an LBBB-like wide QRS, negative in V1 and positive in I (Jennings et al. 2009),
    in a rhythm whose beats are mostly ventricular- or AV-paced.

    ``n_unattached`` spikes (attached to no beat, of unknown chamber) may still be ventricular stimuli, so they count
    with the unknown-chamber beats toward the paced share. True / False, or None when the unknown spikes could
    change the answer, there are no beats, or the QRS width or a polarity cannot be measured. False without spikes."""
    if all(k is None for k in beat_paced) and n_unattached == 0:
        return False
    n = len(beat_paced)
    if n == 0:
        return None
    # The share of ventricular- or AV-paced beats; below the limit, the answer stays open (None) when the beats with
    # unknown-chamber spikes and the unattached spikes could still reach it.
    vent = sum(k in ("ventricular", "av") for k in beat_paced) / n
    if vent < p["rv_min_paced_share"]:
        unknown = (sum(k == "unknown" for k in beat_paced) + n_unattached) / n
        return None if vent + unknown >= p["rv_min_paced_share"] else False
    # The LBBB-like morphology of the average beat
    qrs = _qrs_ms(v)
    pols = {lead: _qrs_polarity(v, lead) for lead in tuple(p["rv_negative_leads"]) + tuple(p["rv_positive_leads"])}
    if qrs is None or any(x is None for x in pols.values()):
        return None
    return bool(qrs >= p["rv_min_qrs_ms"] and all(pols[lead] < 0 for lead in p["rv_negative_leads"])
                and all(pols[lead] > 0 for lead in p["rv_positive_leads"]))


def _share_flag(beats, beat_paced, chamber, spikes_by_beat, kinds, th, n_unattached=0):
    """True when at least ``th`` of the dominant beats have a spike of the given chambers; None when spikes of unknown
    chamber (in a beat, or attached to none) could change the answer, or without dominant beats.

    Only the dominant (normal-cluster) beats count, so that ectopic or fused beats do not decide whether the rhythm
    is paced in that chamber. The unknown spikes are counted as if all of the asked chamber: if even then the share
    stays below ``th`` the answer is False."""
    idx = [i for i, b in enumerate(beats) if b.get("normal", True)]
    if not idx:
        return None
    has = sum(any(chamber[j] in kinds for j in spikes_by_beat.get(i, ())) for i in idx) / len(idx)
    unk = (sum(beat_paced[i] == "unknown" for i in idx) + n_unattached) / len(idx)
    if has >= th:
        return True
    return None if has + unk >= th else False


def pacing_analysis_12lead(ecg, fs, delineation, lead_names=None, *, amp_th_uv=250.0, min_channels=3, median_ms=10.0,
                           merge_ms=4.0, v_lead_ms=50.0, v_lead_r_ms=120.0, max_lead_ms=400.0, after_ms=10.0,
                           bv_ms=50.0, rv_min_paced_share=0.5, rv_min_qrs_ms=120.0, rv_negative_leads=("V1",),
                           rv_positive_leads=("I",), min_unpaced_beats=3, min_paced_share=0.5,
                           spike_in_qrs="unknown"):
    """Pace spikes, paced beats and the pacing detections of a delineated 12-lead ECG.

    Method. A pacemaker stimulus (0.1-2 ms) is much narrower than any cardiac wave and appears at the same instant in
    most leads. The stages are:

    1. detection on the recorded ECG, before any filtering (the delineation blanks the spikes before its filters):
       the residual of a sliding median of ``median_ms`` exceeds ``amp_th_uv`` in at least ``min_channels`` of the
       8 linearly independent leads I, II, V1-V6 at once (a derived limb lead repeats the spike of I and II), and
       detections at most ``merge_ms`` apart are one stimulus (oset.ecg.pacing.pace_spike_detect);
    2. the count per lead: the spikes whose residual in that lead, within one sample of the spike, exceeds
       ``amp_th_uv``;
    3. assignment of every spike to the first beat whose QRS onset (or R peak) follows it by at most
       ``max_lead_ms``, and to a chamber from that interval: a ventricular stimulus is followed at once by the QRS it
       captures (within ``v_lead_ms``), an atrial one precedes it by an AV delay, two ventricular spikes within
       ``bv_ms`` are biventricular; the paced kind of every beat follows from its spikes
       (oset.ecg.pacing.pace_spike_classify);
    4. the record detections from the paced kinds of the beats: RV-paced rhythm, enough unpaced beats, spikes before
       the P wave and the QRS.

    Spikes of unknown chamber or attached to no beat are carried as uncertainty: a flag is None when they could
    change it. At 500 Hz only stimuli that the recorder leaves a trace of are found (see the module docstring).

    Parameters
    ----------
    ecg : array_like
        The recorded ECG given to ecg_delineate_12lead (leads x samples, uV; samples x leads is accepted when its
        column count, and not its row count, is the number of lead names, or of delineated leads without
        ``lead_names``), with the pace spikes (the delineation removes them before filtering).
    fs : float
        Sampling frequency (Hz).
    delineation : dict
        The result of oset.ecg.delineation.ecg_delineate_12lead. A delineation built by hand must hold the
        beats (``r_peaks`` and the beats' points in ``named_points``): the average beats and their points are read
        only when it has beats.
    lead_names : sequence of str, optional
        The lead names given with ``ecg``; without them ``ecg`` has one row per delineated lead, in the order of
        ``delineation["leads"]``.
    amp_th_uv : float, default 250.0
        Spike threshold on the residual of the sliding median (uV; not printed in the cited source).
    min_channels : int, default 3
        Independent leads that must see a spike at once (count; not printed in the cited source).
    median_ms : float, default 10.0
        Length of the sliding median that removes a spike (ms).
    merge_ms : float, default 4.0
        Detections at most this far apart are one spike (ms).
    v_lead_ms, v_lead_r_ms, max_lead_ms, after_ms : float, default 50.0, 120.0, 400.0, 10.0
        Spike-to-beat limits of oset.ecg.pacing.pace_spike_classify (ms).
    bv_ms : float, default 50.0
        Ventricular spikes at most this far apart are biventricular (ms; Jennings et al. 2009).
    rv_min_paced_share : float, default 0.5
        Share of ventricular- or AV-paced beats of a right-ventricular paced rhythm (unitless).
    rv_min_qrs_ms : float, default 120.0
        Smallest QRS duration of a right-ventricular paced rhythm (ms).
    rv_negative_leads, rv_positive_leads : tuple of str, default ("V1",), ("I",)
        Leads whose average-beat QRS must be predominantly negative / positive. III is left out on purpose (see
        the module docstring, RV_paced_rhythm).
    min_unpaced_beats : int, default 3
        Fewest unpaced beats that are 'enough' (count).
    min_paced_share : float, default 0.5
        Share of the dominant beats with a spike before the P wave / the QRS (unitless).
    spike_in_qrs : {"unknown", "ventricular", "next_beat"}, default "unknown"
        What a spike inside the QRS of a beat is. "unknown" and "ventricular": the per-beat QRS offsets of the
        delineation are given to pace_spike_classify, the spike is attached to no beat (``spike_beat`` -1, the
        beat's ``beat_paced`` unchanged) and its ``spike_chamber`` is "unknown" or "ventricular" (pseudo-fusion;
        a ventricular spike of this kind is not counted among the spikes that could still change a record flag).
        "next_beat": no QRS offsets are given (OSET 5.0.0): only a spike up to ``after_ms`` after the R peak is
        inside the QRS, and a later one is attached to the next beat within ``max_lead_ms``. A beat without a
        delineated QRS offset is handled as with "next_beat". Any other value raises ValueError.

    Returns
    -------
    out : dict
        Always the same keys; None for a missing point or flag, NaN for a missing number.

        ``examined`` : bool
            False when fewer than ``min_channels`` independent leads are present (nothing else is supplied).
        ``pace_spikes`` : 1-D int array
            Sample (0-based, record axis) of every spike.
        ``spike_chamber`` : list of str
            Per spike: "atrial", "ventricular", "biventricular" or "unknown".
        ``spike_extent`` : 2-D int array
            2 x spikes: first and last sample (0-based) of every spike.
        ``spike_beat`` : 1-D int array
            Per spike: the beat (0-based index) it belongs to, -1 for none (also for a spike inside a QRS).
        ``beat_paced`` : list
            Per beat (per R peak of the delineation when it has no delineated beats): None (no spike), "atrial", "ventricular", "av", "biventricular" or "unknown".
        ``paced_class`` : list
            Per beat (as ``beat_paced``): the paced beat class ("atrial_paced", "ventricular_paced", "av_paced",
            "biventricular_paced") or None.
        ``pace_spike_count`` : 1-D float array
            Per lead of ``delineation["leads"]``: the spikes seen in that lead (NaN when not examined).
        ``RV_paced_rhythm`` : bool or None
        ``enough_unpaced`` : bool or None
        ``pace_spike_before_P``, ``pace_spike_before_QRS`` : bool or None
        ``pace_spike_associated_count`` : float
            Spikes of a known chamber (NaN when not examined).

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026: Python version and MATLAB port
    """
    # The view's rows are the delineated leads; the recorded ECG is mapped to them by lead name.
    p = {"amp_th_uv": amp_th_uv, "min_channels": min_channels, "rv_min_paced_share": rv_min_paced_share,
         "rv_min_qrs_ms": rv_min_qrs_ms, "rv_negative_leads": tuple(rv_negative_leads),
         "rv_positive_leads": tuple(rv_positive_leads)}
    if spike_in_qrs not in ("unknown", "ventricular", "next_beat"):
        raise ValueError(f"spike_in_qrs: {spike_in_qrs!r} is not 'unknown', 'ventricular' or 'next_beat'")
    v = DelineationView(delineation, fs, ecg, lead_names)
    nl = len(v.leads)
    out = {"examined": False, "pace_spikes": np.zeros(0, dtype=int), "spike_chamber": [],
           "spike_extent": np.zeros((2, 0), dtype=int), "spike_beat": np.zeros(0, dtype=int),
           "beat_paced": [None] * len(v.beats), "paced_class": [None] * len(v.beats),
           "pace_spike_count": np.full(nl, np.nan), "RV_paced_rhythm": None, "enough_unpaced": None,
           "pace_spike_before_P": None, "pace_spike_before_QRS": None, "pace_spike_associated_count": np.nan}
    # Spikes on the independent leads I, II, V1-V6 (fewer than min_channels of them: not examined).
    rows = [v.leads.index(n) for n in INDEPENDENT if n in v.leads]
    if len(rows) < min_channels:
        return out
    kw = {"amp_th": amp_th_uv, "median_ms": median_ms, "merge_ms": merge_ms}
    spikes, _, extent, _ = pace_spike_detect(v.raw[rows], v.fs, min_channels=min_channels, **kw)
    # Residuals of all leads, to count the spikes per lead: only the residual of this call is used (min_channels = nl + 1
    # is clipped to all nl leads inside pace_spike_detect; its detections are ignored).
    _, _, _, res_all = pace_spike_detect(v.raw, v.fs, min_channels=nl + 1, **kw)
    # Spikes to beats and chambers (with the per-beat QRS onsets when the beats were delineated, else on the R peaks).
    r_peaks = np.asarray([b["r_peak"] for b in v.beats] if v.beats else v.r_peaks, float)
    q = [b.get("points", {}).get("qrs_onset") for b in v.beats] if v.beats else None
    # The QRS offsets bound the QRS a spike may lie in (spike_in_qrs; "next_beat": not given, as in OSET 5.0.0).
    qoff = None
    if v.beats and spike_in_qrs != "next_beat":
        qoff = [b.get("points", {}).get("qrs_offset") for b in v.beats]
    chamber, beat_of, beat_paced = pace_spike_classify(
        spikes, r_peaks, v.fs, qrs_onsets=q, v_lead_ms=v_lead_ms, v_lead_r_ms=v_lead_r_ms, max_lead_ms=max_lead_ms,
        after_ms=after_ms, bv_ms=bv_ms, qrs_offsets=qoff,
        in_qrs_chamber="ventricular" if spike_in_qrs == "ventricular" else "unknown")
    # Spikes attached to no beat and of unknown chamber: they may still belong to a beat (a pseudo-fusion spike
    # named ventricular is known not to have captured its beat, so it is not one of them).
    n_unattached = int(np.sum((beat_of < 0) & (np.asarray(chamber, dtype=object) == "unknown")))
    by_beat = {}
    for j, k in enumerate(beat_of):
        if k >= 0:
            by_beat.setdefault(int(k), []).append(j)
    # Spikes seen per lead: the largest residual magnitude within SPIKE_SPAN of the spike exceeds amp_th_uv.
    counts = []
    for li in range(nl):
        a = np.abs(res_all[li])
        counts.append(int(sum(a[max(s - SPIKE_SPAN[0], 0):s + SPIKE_SPAN[1] + 1].max() > amp_th_uv for s in spikes)))
    out.update({"examined": True, "pace_spikes": np.asarray(spikes, dtype=int), "spike_chamber": list(chamber),
                "spike_extent": np.asarray(extent, dtype=int).reshape(2, -1),
                "spike_beat": np.asarray(beat_of, dtype=int), "beat_paced": list(beat_paced),
                "paced_class": [{"atrial": "atrial_paced", "ventricular": "ventricular_paced", "av": "av_paced",
                                 "biventricular": "biventricular_paced"}.get(k) for k in beat_paced],
                "pace_spike_count": np.asarray(counts, dtype=float),
                "RV_paced_rhythm": _rv_paced_rhythm(v, beat_paced, n_unattached, p),
                "pace_spike_associated_count": float(sum(c != "unknown" for c in chamber))})
    # Record detections. Enough unpaced beats: a beat without an attached spike may still own one of the
    # spikes attached to no beat, so True only when enough remain after giving each unattached spike to one of them,
    # False when too few even before, else undecided (None).
    if spikes.size == 0:
        out["enough_unpaced"] = True
    elif v.beats:
        unpaced = sum(k is None for k in beat_paced)
        if unpaced - n_unattached >= min_unpaced_beats:
            out["enough_unpaced"] = True
        elif unpaced < min_unpaced_beats:
            out["enough_unpaced"] = False
    # Spikes before the P waves / the QRS complexes: False without spikes, else from the dominant beats (None without
    # delineated beats).
    if spikes.size == 0:
        out["pace_spike_before_P"] = out["pace_spike_before_QRS"] = False
    elif v.beats:
        for name, kinds in (("pace_spike_before_P", ("atrial",)),
                            ("pace_spike_before_QRS", ("ventricular", "biventricular"))):
            out[name] = _share_flag(v.beats, beat_paced, chamber, by_beat, kinds, min_paced_share, n_unattached)
    return out
