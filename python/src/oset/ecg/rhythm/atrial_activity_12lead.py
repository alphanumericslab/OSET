"""
atrial_activity_12lead - Atrial activity of a delineated 12-lead ECG: every atrial event (P, F or f wave, conducted
or not), the type of atrial activity (discrete P waves, flutter, fibrillation or none), its cycle, and the atrial
detections (flutter waves, irregular atrial activity, one P morphology, varying P axis, the P-wave class).

Signal model: the ECG of an atrial lead is the sum of a ventricular component (QRS-T, repeating with the beat's shape
cluster), an atrial component (discrete P waves, flutter F waves or fibrillatory f waves) and noise. Canceling the
ventricular component leaves a residual where the atrial activity can be read whether or not a QRS follows it: its
events (time domain) and its organization (frequency domain) together decide the type of atrial activity.

Method:

1. QRS-T cancellation (oset.ecg.rhythm.qrst_cancel_template) on the leads where atrial activity is best seen, 'V1,
   V2, II, III, aVF' (Fatemi, Emory report), with the delineation's shape clusters and per-beat points. The QRS of
   every beat is masked (to ``mask_post_ms`` after its offset), since its cancellation residue is not atrial.
2. Atrial peaks (oset.ecg.rhythm.atrial_peak_detect) on the residual, the threshold referred to the P waves the
   delineation found in its dominant beats, the onset from the P template of the average beat. The candidate atrial
   events are the dominant beats' own P waves plus the detected peaks that are not one of them (``merge_ms``), each
   with its correlation to the P template (or, without a time-locked P wave, to the median of the events).
3. Spectrum (oset.ecg.rhythm.atrial_activity_spectrum): dominant frequency and organization index (Everett et al.
   2001; Bollmann et al. 2006) of the most organised atrial lead.
4. Type of atrial activity, in this order (the first that holds):

   - flutter: 'Rapid regular atrial undulations ... usually at a rate of 240-340 bpm' (Emory; the band used is the
     widest printed one, ``flutter_rate_bpm``): an organized residual (OI >= ``flutter_oi_min``) whose dominant
     frequency lies in the band, or atrial waves at that rate with a constant cycle, or a residual that repeats
     itself at one atrial cycle in the band (``flutter_cycle_corr_min``; flutter with fixed or variable block), or
     2:1 flutter (one F wave hidden in every ST-T): a regular ventricular rhythm at half a rate in the band whose
     atrial leads, QRS masked, repeat at half the RR interval (``flutter_half_corr_min``,
     oset.generic.statistics.masked_lag_correlation), unless the organized residual runs at the ventricular rate;
   - discrete_p: P waves time-locked to the QRS (the average beat keeps its P wave: the delineation's P-wave
     synchrony >= ``p_sync_min``), or P waves of one morphology repeating at one rate below the flutter band
     ('P waves with a constant rate'; robust to a P wave hidden in a QRS; or on the regular atrial rhythm marched
     out through them, oset.ecg.rhythm.atrial_rhythm_march), numbering at least ``discrete_min_p_share`` of the QRS
     complexes; with AF-irregular RR intervals a time-locked P wave counts only when at least
     ``af_coupled_share_max`` of the dominant beats have one at a fixed PR;
   - fibrillation: 'irregular R-R intervals ..., absence of distinct P waves, and irregular atrial activity'
     (Joglar et al. 2024, Table 4): no distinct P waves and an RR range above ``rr_irregular_tol_ms``, large
     successive differences (``af_nrmssd_min``) and no repeating pattern;
   - none: no distinct P waves and a regular ventricular rhythm.

5. The atrial events of discrete P activity (oset.ecg.rhythm.atrial_event_select, ``select_p``): the P wave of
   every beat, and beyond those only the events on the marched atrial rhythm faster than the ventricles or matching
   the P template outside the QRS-T complexes (non-conducted P waves); a P wave in an ST-T (residue of the
   cancellation) or of an incomplete last beat is not an atrial event. The fiducial of an event is its P onset.
   A dominant beat still without a P wave gets a second, local search at the median PR (``select_fill``).
6. The atrial detections from the type and the events: flutter waves, organized atrial activity, the number of
   atrial waves that are not the P wave of a beat, irregular atrial activity, one P morphology, a varying P axis,
   the P-wave class of lead II and an unobserved P wave of the first beat.

The points read are the delineator's own (``named_points["own"]``, before the Bayesian fusion): the fused P points
can lose non-conducted P waves. Thresholds that no cited source prints are
chosen on PTB-XL 500 Hz records.

Revision History:
    2026: First release (ecg-diagnosis project, R90-R95, R107: ecg_diagnosis/delineate/detections/rhythm_atrial.py)
    2026: Moved to OSET from the ecg-diagnosis project
    2026: Sample slices clipped at sample 0 (a negative bound counted from the end of the record): the hidden-P
          window, the P waves of the P axis and of the P class
    2026: p_axis_percentiles, p_corr_lag_ms and min_atrial_events exposed as parameters (were module constants),
          defaults unchanged
    2026: Help text: the empirical defaults marked as such (rel_th, noise_k, abs_th_uv, mask_post_ms);
          discrete_min_p counts PP intervals
    2026: march_rr_stat ('median' default, or 'mean') is the RR statistic of both tests of a marched atrial rhythm
          faster than the ventricles (the selection used the mean RR); evidence oi and rel_power hold the spectrum's
          values (NaN when missing; the 0 that replaces a missing value stays inside the flutter test) (OSET review)
    2026 (v5.1.0): march_select_rr_stat ('mean' default, or 'median'): the RR statistic of the selection of the
          events on the march has its own parameter. 'More P waves than QRS complexes' compares the atrial cycle
          with the mean RR; the median RR of a Wenckebach sequence longer than 4:3 is below the PP interval, and
          the blocked P waves were dropped (5.0.0: the median of march_rr_stat; pass 'median' for it).
          march_rr_stat keeps its 'median' default for the 'marched' evidence
    2026: RR_PATTERN_DEFAULTS: the defaults of the RR-pattern parameters in one place, shared with
          rhythm_analysis_12lead (OSET review)
    2026 (v5.1.0): With a selection, ``candidates`` is the list the selection judged (the merged candidates plus the
          P waves of non-dominant beats added by the selection), so that ``selection[i]`` is the reason of
          ``candidates["onset"][i]`` (the reasons could be longer than, and shifted against, the candidates); help:
          with fewer than two beats every detection is missing (``P_waves`` was said to be supplied; the call that
          could only return None is removed); a delineation without beats gives no average beats (help)
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2026

References:
    M. Fatemi, An Overview of Electrocardiography: Devices, Features and Diagnosis, technical report (the Emory
    report), May 2016, unpublished: leads of atrial activity, flutter rate, sinus rhythm,
    hidden P waves.
    J. A. Joglar et al., 2023 ACC/AHA/ACCP/HRS Guideline for the Diagnosis and Management of Atrial Fibrillation,
    Circulation 2024;149:e1-e156. doi:10.1161/CIR.0000000000001193 (Table 4).
    T. H. Everett et al., Assessment of global atrial fibrillation organization to optimize timing of atrial
    defibrillation, Circulation 2001;103:2857-2861. doi:10.1161/01.CIR.103.23.2857.
    A. Bollmann et al., Analysis of surface electrocardiograms in atrial fibrillation: techniques, research, and
    clinical applications, Europace 2006;8:911-926. doi:10.1093/europace/eul113.
    J. P. Martinez et al., A wavelet-based ECG delineator: evaluation on standard databases, IEEE Trans Biomed Eng
    2004;51:570-581. doi:10.1109/TBME.2003.821031 (the 1-15 Hz band of the P waves).
    S. Dash, K. H. Chon, S. Lu, E. A. Raeder, Automatic real time detection of atrial fibrillation, Ann Biomed Eng
    2009;37:1701-1709. doi:10.1007/s10439-009-9740-z (the RMS of successive RR differences over the mean RR).
    CSE Working Party, Recommendations for measurement standards in quantitative electrocardiography, Eur Heart J
    1985;6:815-825 (the minimum wave), doi:10.1093/oxfordjournals.eurheartj.a061766.
    Philips, DXL ECG Algorithm Physician's Guide, 453564106411 Rev J, 2025 (WPACE: 'varying PR interval & P axis').

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from collections import namedtuple

import numpy as np

from oset._compat import mround
from oset.ecg._detections_12lead import (
    MIN_SEGMENT_SAMPLES,
    MS_PER_S,
    PACED_KINDS,
    DelineationView,
    corr_at,
    local_p_search,
    morph,
    rr_patterned,
)
from oset.ecg.features.ecg_frontal_axis import ecg_frontal_axis
from oset.ecg.rhythm.atrial_activity_spectrum import atrial_activity_spectrum
from oset.ecg.rhythm.atrial_event_select import atrial_event_select
from oset.ecg.rhythm.atrial_peak_detect import atrial_peak_detect
from oset.ecg.rhythm.atrial_rhythm_march import atrial_rhythm_march
from oset.ecg.rhythm.qrst_cancel_template import qrst_cancel_template
from oset.ecg.rhythm.rr_interval_series import rr_interval_series
from oset.generic.statistics.masked_lag_correlation import masked_lag_correlation

#: leads where atrial activity is best seen: 'V1, V2, II, III, aVF' (Emory)
ATRIAL_LEADS = ("II", "III", "aVF", "V1", "V2")
S_PER_MIN = 60.0            # s per min
#: a candidate atrial event of the P selection: onset (sample), correlation with the P template, a beat's own P
#: wave or not, on the marched atrial rhythm or not, and its beat (-1 for none)
_Candidate = namedtuple("_Candidate", "onset corr from_beat on_rhythm beat")
DECI = 10.0                 # tenths per unit: atrial_cycle_ms is given to 0.1 ms
# Defaults of the repeating-RR-pattern test (rr_patterned): the defaults of the parameters of the same names of
# atrial_activity_12lead, also used by rhythm_analysis_12lead when its atrial input carries no params
RR_PATTERN_DEFAULTS = {"rr_cluster_gap_ms": 80.0, "rr_max_clusters": 2, "rr_pattern_min_rr": 4,
                       "rr_pattern_min_share": 0.25, "rr_pattern_share": 0.8}
#: numbers of the evidence output (NaN when missing): rates in bpm, ms, Hz, correlations and shares unitless
EVIDENCE_NUMBERS = ("p_sync", "atrial_rate_bpm", "rr_range_ms", "rr_nrmssd", "df_hz", "oi", "rel_power",
                    "march_cycle_ms", "half_cycle_corr", "cycle_self_corr", "coupled_share")
#: flags of the evidence output (None when the record was not classified)
EVIDENCE_FLAGS = ("locked", "pp_constant", "repeating", "spec_flutter", "peak_flutter", "consistent", "rr_patterned",
                  "marched", "flutter_cycle", "flutter_2_to_1", "locked_overridden")
EVIDENCE_KEYS = ("locked", "p_sync", "pp_constant", "repeating", "atrial_rate_bpm", "spec_flutter", "peak_flutter",
                 "consistent", "rr_range_ms", "rr_nrmssd", "rr_patterned", "df_hz", "oi", "rel_power", "marched",
                 "march_cycle_ms", "half_cycle_corr", "cycle_self_corr", "flutter_cycle", "flutter_2_to_1",
                 "coupled_share", "locked_overridden")


def _beat_pts(v, key):
    """The point ``key`` of every beat (sample, record axis; None where not delineated)."""
    return [b.get("points", {}).get(key) for b in v.beats]


def _analysis(v, p):
    """The atrial analysis of a record (stages 1-3 of the module docstring): QRS-T cancellation on the atrial leads,
    the atrial peaks of the residual, its spectrum, the dominant beats' P waves and the P template of the average
    beat. Returns the working dict read by the later stages (``rows``, ``residual``, ``mask``, ``peaks``, ``info``,
    ``core_p`` [(beat, P onset, P peak)], ``template``, ``tpl`` and ``tp`` (None without a P wave in the average
    beat), ``spectrum``, ``params``); the spectrum's numbers are None when no lead has a finite organization index."""
    fs = v.fs
    # the atrial leads; with fewer than two of them present, all leads
    rows = [v.leads.index(lead) for lead in ATRIAL_LEADS if lead in v.leads]
    if len(rows) < 2:
        rows = list(range(len(v.leads)))
    x = v.signals[rows]
    r = np.asarray([b["r_peak"] for b in v.beats], dtype=int)
    lags = v.lags if v.lags.size == r.size else np.zeros(r.size, dtype=int)
    labels = v.labels if v.labels.size == r.size else np.zeros(r.size, dtype=int)
    pos = r + lags
    nb = r.size
    # QRS-T cancellation by the beat's cluster template, each beat's QRS-T bounded by the next P onset
    nxp = [v.beats[i + 1]["points"].get("p_onset") if i + 1 < nb else None for i in range(nb)]
    res, mask, _ = qrst_cancel_template(x, fs, pos, labels, _beat_pts(v, "qrs_onset"), _beat_pts(v, "qrs_offset"),
                                        _beat_pts(v, "t_offset"), nxp, mask_post_ms=p["mask_post_ms"])
    # the P waves of the dominant beats only: the P wave of another cluster's median beat is often the end of the
    # preceding T wave (an ectopic beat's own P wave, if any, is left to the detector)
    core_p = [(i, b["points"].get("p_onset"), b["points"].get("p_peak")) for i, b in enumerate(v.beats)
              if b["normal"] and b["points"].get("p_onset") is not None and b["points"].get("p_peak") is not None]
    # the P template: the average beat's atrial leads with its P points, when the average beat keeps a P wave
    gp = v.detection_points
    tpl = tp = None
    if gp.get("p_onset") is not None and gp.get("p_peak") is not None and gp.get("p_offset") is not None:
        tpl = np.stack([np.asarray(v.avg[v.leads[i]], float) for i in rows])
        tp = (mround(gp["p_onset"]), mround(gp["p_peak"]), mround(gp["p_offset"]))
    kw = {"band_hz": p["band_hz"], "rel_th": p["rel_th"], "noise_k": p["noise_k"], "abs_th": p["abs_th_uv"],
          "refractory_ms": p["refractory_ms"]}
    # Atrial peaks, the threshold referred to the amplitude of the dominant beats' P waves
    peaks, info = atrial_peak_detect(res, fs, mask, [c[2] for c in core_p], tpl, tp, **kw)
    # Spectrum of the residual per lead; the record's is the most organized lead's (largest OI)
    df, oi, rel = atrial_activity_spectrum(res, fs, mask, original=x)
    ok = np.isfinite(oi)
    k = int(np.nanargmax(np.where(ok, oi, -1))) if ok.any() else None
    spec = {"df_hz": float(df[k]) if k is not None else None, "oi": float(oi[k]) if k is not None else None,
            "rel_power": float(rel[k]) if k is not None and np.isfinite(rel[k]) else None,
            "lead": v.leads[rows[k]] if k is not None else None,
            "per_lead": {v.leads[rows[i]]: (float(df[i]), float(oi[i]), float(rel[i])) for i in range(len(rows))}}
    return {"rows": rows, "residual": res, "mask": mask, "peaks": peaks, "info": info, "core_p": core_p,
            "template": tpl is not None, "tpl": tpl, "tp": tp, "spectrum": spec, "params": p}


def _self_corr(a, onsets, fs, p):
    """Without a P template of the average beat: the multilead correlation of each atrial wave with the median of
    all of them (window ``self_window_ms`` from the onset, best lag within ``p_corr_lag_ms``), so that P waves of one
    morphology are recognized as such (e.g. dissociated sinus P waves). The median template is robust to a minority
    of spurious events. All NaN when fewer than ``min_atrial_events`` events fit in the record with their window and
    lag."""
    r = a["residual"]
    w = mround(p["self_window_ms"] * fs / MS_PER_S)
    L = mround(p["p_corr_lag_ms"] * fs / MS_PER_S)
    ok = [int(o) for o in onsets if int(o) - L >= 0 and int(o) + w + L <= r.shape[1]]
    if len(ok) < p["min_atrial_events"]:
        return [np.nan] * len(onsets)
    tpl = np.median(np.stack([r[:, o:o + w] for o in ok]), axis=0)
    tpl = tpl - tpl.mean(axis=1, keepdims=True)
    out = []
    for o in onsets:
        o = int(o)
        best = -np.inf
        for lag in range(-L, L + 1):
            s0, s1 = o + lag, o + lag + w
            if s0 < 0 or s1 > r.shape[1]:
                continue
            b = r[:, s0:s1] - r[:, s0:s1].mean(axis=1, keepdims=True)
            den = np.sqrt(np.sum(tpl * tpl) * np.sum(b * b))
            if den > 0:
                best = max(best, float(np.sum(tpl * b) / den))
        out.append(best if np.isfinite(best) else np.nan)
    return out


def _merge_p(v, a, p):
    """P onsets: the per-beat P waves of the dominant beats, and the detected peaks not within ``merge_ms`` of one of
    them. Returns [(onset, corr, from_beat)] sorted by onset: corr is the template correlation (the detector's for a
    beat's P wave it also found, else ``corr_at``; against the self template without a P template), NaN unknown."""
    fs = v.fs
    m = p["merge_ms"] * fs / MS_PER_S
    core_pk = np.asarray([c[2] for c in a["core_p"]], float)
    items = [(mround(c[1]), np.nan, True) for c in a["core_p"]]
    info = a["info"]
    corr_core = {}
    # a detected peak near a beat's P peak is that P wave (its correlation kept); the others are new candidates
    for j, pk in enumerate(a["peaks"]):
        if core_pk.size and np.min(np.abs(core_pk - pk)) <= m:
            corr_core[int(np.argmin(np.abs(core_pk - pk)))] = info["corr"][j]
            continue
        items.append((int(info["onset"][j]), float(info["corr"][j]), False))
    lag = p["p_corr_lag_ms"]
    items = [(o, corr_core.get(i, corr_at(a, o, fs, lag)) if f else c, f) for i, (o, c, f) in enumerate(items)]
    items.sort(key=lambda t: t[0])
    if a.get("tpl") is None and len(items) >= p["min_atrial_events"]:
        cc = _self_corr(a, [o for o, _, _ in items], fs, p)
        items = [(o, c2, f) for (o, _, f), c2 in zip(items, cc)]
    # two onsets closer than the atrial refractory period are one wave: keep the beat's (or the first)
    out = []
    ref = p["refractory_ms"] * fs / MS_PER_S
    for it in items:
        if out and it[0] - out[-1][0] < ref:
            if it[2] and not out[-1][2]:
                out[-1] = it
            continue
        out.append(it)
    return out


def _repeating(pp, p):
    """Repeating P waves at one rate, robust to a missed P wave (hidden in a QRS) and a spurious one: at least
    ``repeat_share`` of the PP intervals (ms) lie within ``repeat_tol_pct`` of the cycle (the median of the PP
    intervals below ``repeat_base_ratio`` times their median, so that the doubled intervals of missed P waves do not
    bias it) or of twice it (a missed P wave). False with fewer than ``discrete_min_p`` intervals or fewer than two
    below the base limit."""
    if pp.size < p["discrete_min_p"]:
        return False
    med = float(np.median(pp))
    base = pp[pp < p["repeat_base_ratio"] * med]
    if base.size < 2:
        return False
    c = float(np.median(base))
    tol = p["repeat_tol_pct"] / 100.0
    hit = (np.abs(pp - c) <= tol * c) | (np.abs(pp - 2 * c) <= tol * 2 * c)
    return bool(np.mean(hit) >= p["repeat_share"])


def _rr_patterned(rr, p):
    """rr_patterned with the parameters of ``p``."""
    return rr_patterned(rr, p["rr_cluster_gap_ms"], p["rr_max_clusters"], p["rr_pattern_min_rr"],
                        p["rr_pattern_min_share"], p["rr_pattern_share"])


def _coupled_share(v, merged, p):
    """Share of the dominant beats whose latest atrial event before the QRS onset (after the previous QRS onset)
    lies at a PR within ``af_coupled_tol_ms`` of the median of those PR intervals (a PR above 0 and at most
    ``af_coupled_pr_max_ms``). A conducted P wave keeps a fixed PR; atrial events that fall by chance before an
    irregular QRS (fibrillation) do not. 0 without such a beat."""
    on = [b["points"].get("qrs_onset") for b in v.beats]
    po = np.asarray([o for o, _, _ in merged], float)
    pr = {}
    for i, b in enumerate(v.beats):
        if not b["normal"] or on[i] is None:
            continue
        lo = on[i - 1] if i > 0 and on[i - 1] is not None else -np.inf
        j = np.flatnonzero((po > lo) & (po < on[i]))
        if j.size:
            val = (on[i] - po[j[-1]]) * MS_PER_S / v.fs
            if 0 < val <= p["af_coupled_pr_max_ms"]:
                pr[i] = val
    ndom = sum(1 for b in v.beats if b["normal"])
    if not pr or not ndom:
        return 0.0
    med = float(np.median(list(pr.values())))
    return float(sum(1 for x in pr.values() if abs(x - med) <= p["af_coupled_tol_ms"]) / ndom)


def _rr_stats(v, p, pacing):
    """(RR range ms, normalized RMSSD, patterned) of the RR intervals between dominant beats (all RR intervals
    between unpaced beats when fewer than ``rr_min_nn``, e.g. AF with frequent PVCs, or all RR intervals without a
    pacing result). The normalized RMSSD (RMS of successive RR differences over the mean RR; cf. the RMSSD measure
    of Dash et al. 2009) and the pattern are taken on all RR intervals. (None, None, None) with fewer than two
    intervals."""
    r = np.asarray([b["r_peak"] for b in v.beats], float)
    all_rr = rr_interval_series(r, v.fs)[0]
    nrm = [b["normal"] for b in v.beats]
    rr = np.asarray([all_rr[i - 1] for i in range(1, r.size) if nrm[i] and nrm[i - 1]], float)
    if rr.size < p["rr_min_nn"]:
        paced = pacing.get("beat_paced") if pacing is not None and pacing.get("examined") else None
        if paced is not None and len(paced) == r.size:
            pc = [k in PACED_KINDS for k in paced]
            rr = np.asarray([all_rr[i - 1] for i in range(1, r.size) if not pc[i] and not pc[i - 1]], float)
        else:
            rr = all_rr
    if rr.size < 2:
        return None, None, None
    # successive differences are large in fibrillation; a repeating pattern (bigeminy) is 'regularly irregular'
    d = np.diff(all_rr)
    nrmssd = float(np.sqrt(np.mean(d * d)) / np.mean(all_rr)) if d.size else 0.0
    return float(rr.max() - rr.min()), nrmssd, _rr_patterned(all_rr, p)


def _half_cycle_flutter(v, a, p):
    """(correlation, half cycle ms) of the 2:1 flutter test, or (None, None) when it does not apply: fewer than
    ``flutter_half_min_beats`` beats, an RR range above ``rr_irregular_tol_ms``, twice the ventricular rate outside
    ``flutter_rate_bpm``, or no finite correlation.

    In 2:1 flutter one F wave lies in every ST-T, where the QRS-T cancellation removes it, and the average beat
    keeps a P-like wave. The atrial leads (QRS masked, T waves left in, ``flutter_half_band_hz``) then correlate with
    themselves at half the RR interval (oset.generic.statistics.masked_lag_correlation); a sinus rhythm does not,
    since its P wave appears once per cycle."""
    r = np.asarray([b["r_peak"] for b in v.beats], float)
    if r.size < p["flutter_half_min_beats"]:
        return None, None
    # only a regular ventricular rhythm whose double rate lies in the flutter band
    rr = np.diff(r)
    if (rr.max() - rr.min()) * MS_PER_S / v.fs > p["rr_irregular_tol_ms"]:
        return None, None
    RR = float(np.median(rr))
    lo, hi = p["flutter_rate_bpm"]
    if not lo <= 2.0 * S_PER_MIN * v.fs / RR <= hi:
        return None, None
    c, lag = masked_lag_correlation(v.signals[a["rows"]], v.fs, [RR / 2.0], a["mask"],
                                    band_hz=p["flutter_half_band_hz"])
    if not np.isfinite(c[0]):
        return None, None
    return float(c[0]), float(lag[0]) * MS_PER_S / v.fs


def _cycle_self_corr(v, a, p):
    """Self-similarity of the QRS-T residual at one atrial cycle: the masked multilead correlation at the lag
    1 / dominant frequency (``flutter_half_band_hz``), or None when the dominant frequency is not in
    ``flutter_rate_bpm`` or the correlation is not finite. Flutter waves repeat through the whole cycle whatever the
    conduction ratio, also when the F wave before each QRS is time-locked to it (fixed or variable block); a sinus P
    wave appears once per cycle, so the residual shifted by a fraction of the RR interval puts it over the TP
    segment."""
    df = a["spectrum"].get("df_hz")
    lo, hi = p["flutter_rate_bpm"]
    if df is None or not lo / S_PER_MIN <= df <= hi / S_PER_MIN:
        return None
    c, _ = masked_lag_correlation(a["residual"], v.fs, [v.fs / df], a["mask"], band_hz=p["flutter_half_band_hz"])
    return float(c[0]) if np.isfinite(c[0]) else None


def _hidden_mask(v, p):
    """Samples where a P wave may be hidden: every beat's QRS onset - ``hide_pre_ms`` to its T offset (QRS onset +
    ``hide_t_ms`` without one, never beyond the next QRS onset; a beat without a QRS onset starts
    ``hide_lead_in_s`` before its R peak). There an atrial wave may be hidden or distorted by the ventricular
    complex, so the march and the selection do not require it to be visible. Returns a boolean mask over the
    record."""
    n = v.signals.shape[1]
    m = np.zeros(n, bool)
    fs = v.fs
    on = [b["points"].get("qrs_onset") for b in v.beats]
    for i, b in enumerate(v.beats):
        q = on[i] if on[i] is not None else b["r_peak"] - mround(p["hide_lead_in_s"] * fs)
        e = b["points"].get("t_offset")
        e = mround(q + p["hide_t_ms"] * fs / MS_PER_S) if e is None else mround(e)
        if i + 1 < len(v.beats):
            nq = on[i + 1] if on[i + 1] is not None else v.beats[i + 1]["r_peak"]
            e = min(e, mround(nq))
        # both ends clipped to the record: a negative end would count from the record's end
        m[max(mround(q - p["hide_pre_ms"] * fs / MS_PER_S), 0):max(min(e, n), 0)] = True
    return m


def _hidden_with_first(v, p):
    """_hidden_mask, plus the ST-T of the beat before the record: from one median RR before the first QRS onset
    (less ``hide_pre_ms``) to the dominant beat's T offset after it (global points; ``hide_t_ms`` without them),
    never beyond the first QRS onset. A P wave at the record start may lie in that unseen beat's T wave."""
    m = _hidden_mask(v, p)
    fs = v.fs
    b0 = v.beats[0]
    q0 = b0["points"].get("qrs_onset")
    q0 = b0["r_peak"] - mround(p["hide_lead_in_s"] * fs) if q0 is None else q0
    r = np.asarray([b["r_peak"] for b in v.beats], float)
    if r.size < 2:
        return m
    vq = q0 - float(np.median(np.diff(r)))
    gp = v.detection_points
    if gp.get("t_offset") is not None and gp.get("qrs_onset") is not None:
        vt = vq + (gp["t_offset"] - gp["qrs_onset"])
    else:
        vt = vq + p["hide_t_ms"] * fs / MS_PER_S
    vt = min(vt, q0)
    if vt > 0:
        m[max(mround(vq - p["hide_pre_ms"] * fs / MS_PER_S), 0):mround(vt)] = True
    return m


def _rr_stat(rr, stat):
    """The RR statistic ``stat`` ("median" or "mean") of the RR intervals ``rr`` (ms), the ventricular cycle the
    marched atrial cycle is compared with."""
    return float(np.mean(rr)) if stat == "mean" else float(np.median(rr))


def _select_p(v, a, merged, p):
    """(selected events, reasons, judged candidates) of discrete P activity: atrial_event_select on the candidate
    events (stage 5 of the module docstring); the judged candidates are ``merged`` plus the P waves of non-dominant
    beats added here, in the order of the reasons. One P wave per beat (the beat's own, else the latest candidate at a PR within
    ``select_pr_range_ms``); the other candidates only when they lie on the marched atrial rhythm faster than the
    ventricles (cycle below (1 - pp_constant_tol_pct/100) times the ``march_select_rr_stat`` of the RR intervals;
    correlation at least ``select_rhythm_corr_min``) or match the P template outside the QRS-T complexes (at least
    the selection threshold; ``select_hidden_corr_min`` inside them). A P wave in the ST-T residue of the
    cancellation is dropped."""
    fs = v.fs
    rr = rr_interval_series([b["r_peak"] for b in v.beats], fs)[0]
    # the march counts only when its atrial cycle is faster than the ventricles (non-conducted P waves, AV block); the
    # ventricular cycle is the march_select_rr_stat of the RR intervals (mean by default: 'more P waves than QRS
    # complexes' holds when the atrial cycle is below the mean RR; in a Wenckebach sequence the median RR is one of
    # the conducted, shortening RR intervals and falls below the PP interval for 5:4 and longer sequences)
    mr = a.get("march")
    rhy = [False] * len(merged)
    if mr is not None and mr["accepted"] and rr.size and mr["on_grid"].size == len(merged) and \
            mr["cycle_ms"] < (1.0 - p["pp_constant_tol_pct"] / 100.0) * _rr_stat(rr, p["march_select_rr_stat"]):
        rhy = [bool(x) for x in mr["on_grid"]]
    th = p["select_corr_min"]
    if th is None:
        th = p["p_consistent_corr"] if a.get("tpl") is not None else p["p_self_consistent_corr"]
    # the P wave of a beat of another cluster is the beat's P wave when no candidate lies within merge_ms of it and
    # it also matches the P template of the average beat (at least th)
    bpc = v.beat_p_corr if len(v.beat_p_corr) == len(v.beats) else [None] * len(v.beats)
    m = p["merge_ms"] * fs / MS_PER_S
    core_of = {mround(o): i for i, o, _ in a["core_p"]}
    items = [_Candidate(o, c, f, g, core_of.get(int(o), -1) if f else -1) for (o, c, f), g in zip(merged, rhy)]
    for i, b in enumerate(v.beats):
        o = b["points"].get("p_onset")
        if b["normal"] or o is None or bpc[i] is None:
            continue
        c = corr_at(a, o, fs, p["p_corr_lag_ms"])
        if not any(abs(e[0] - o) <= m for e in merged) and np.isfinite(c) and c >= th:
            items.append(_Candidate(mround(o), c, True, False, i))
    items.sort(key=lambda t: t.onset)
    on = np.asarray([t.onset for t in items], float)
    cc = np.asarray([t.corr for t in items], float)
    bo = np.asarray([t.beat for t in items], int)
    gp = v.detection_points

    def pt(k):
        """The point k of every beat (sample; NaN where not delineated)."""
        return np.asarray([np.nan if b["points"].get(k) is None else b["points"][k] for b in v.beats], float)

    # QRS duration of the incomplete-beat rule: the average beat's, else select_default_qrs_ms
    if gp.get("qrs_onset") is not None and gp.get("qrs_offset") is not None:
        qrs_ms = (gp["qrs_offset"] - gp["qrs_onset"]) * MS_PER_S / fs
    else:
        qrs_ms = p["select_default_qrs_ms"]
    keep, why, _ = atrial_event_select(on, cc, bo, pt("qrs_onset"), pt("qrs_offset"), pt("t_offset"), fs,
                                       v.signals.shape[1], on_rhythm=[t.on_rhythm for t in items],
                                       hidden=_hidden_with_first(v, p), corr_min=th,
                                       hidden_corr_min=p["select_hidden_corr_min"],
                                       rhythm_corr_min=p["select_rhythm_corr_min"],
                                       pr_range_ms=p["select_pr_range_ms"], pr_tol_ms=p["select_pr_tol_ms"],
                                       qrs_ms=qrs_ms, edge_ms=p["select_edge_ms"])
    out = [(t.onset, t.corr, t.from_beat) for t, k in zip(items, keep) if k]
    # second look for the P wave of a dominant beat the record-wide threshold missed
    if p["select_fill"]:
        out = _fill_missing_p(v, a, out, th, p)
    # the candidates the reasons belong to: the list given to atrial_event_select
    return out, why, [(t.onset, t.corr, t.from_beat) for t in items]


def _fill_missing_p(v, a, events, th, p):
    """A dominant beat left without a P wave (its P wave below the record-wide threshold of the atrial peaks, or the
    delineation's match below its correlation limit): local_p_search at the median PR of the beats that have one
    (within ``select_pr_tol_ms``), kept when the P template matches there (at least th). Unchanged events without a
    P template, with fewer than ``discrete_min_p`` beats with a P wave at a PR in ``select_pr_range_ms``, or for a
    beat whose window starts within ``select_fill_edge_ms`` of the record start."""
    fs = v.fs
    if a.get("tpl") is None or not events:
        return events
    po = np.asarray([o for o, _, _ in events], float)
    q = [b["points"].get("qrs_onset") for b in v.beats]
    # the PR of every beat with a P wave in the PR range, and the dominant beats with none
    prs, miss = [], []
    for i in range(len(v.beats)):
        if q[i] is None:
            continue
        lo = q[i - 1] if i > 0 and q[i - 1] is not None else -np.inf
        j = np.flatnonzero((po > lo) & (po < q[i]))
        val = (q[i] - po[j[-1]]) * MS_PER_S / fs if j.size else None
        if val is not None and p["select_pr_range_ms"][0] <= val <= p["select_pr_range_ms"][1]:
            prs.append(val)
        elif val is None and v.beats[i]["normal"]:
            miss.append(i)
    if len(prs) < p["discrete_min_p"] or not miss:
        return events
    pr, tol = float(np.median(prs)), p["select_pr_tol_ms"]
    # a local search in the PR window of each such beat, then the template check
    out = list(events)
    for i in miss:
        lo, hi = q[i] - (pr + tol) * fs / MS_PER_S, q[i] - (pr - tol) * fs / MS_PER_S
        if lo < p["select_fill_edge_ms"] * fs / MS_PER_S:
            continue
        o = local_p_search(a, lo, hi + mround(p["select_fill_extend_s"] * fs), fs)
        if o is None or not lo <= o <= hi:
            continue
        c = corr_at(a, o, fs, p["p_corr_lag_ms"])
        if np.isfinite(c) and c >= th:
            out.append((int(o), c, False))
    return sorted(out, key=lambda t: t[0])


def _march_p(v, merged, p):
    """atrial_rhythm_march on the onsets of the atrial events (None when disabled or with too few events): the
    regular atrial rhythm marched out through them, a P wave allowed hidden in a QRS-T (_hidden_mask; 'The hidden P
    waves can be found by measuring the regularity of the atrial rhythm (the P-P interval)', Emory report). The
    fewest events is ``min_atrial_events``."""
    if not p["march"] or len(merged) < p["min_atrial_events"]:
        return None
    return atrial_rhythm_march([o for o, _, _ in merged], v.fs, v.signals.shape[1], _hidden_mask(v, p),
                               pp_range_ms=p["march_pp_range_ms"], tol_pct=p["pp_constant_tol_pct"])


def _evidence_out(ev):
    """The evidence of ``_classify`` with the fixed key set of the output: a missing number NaN, a missing flag
    None (every key None or NaN when the record was not classified)."""
    out = {k: np.nan if ev.get(k) is None else float(ev[k]) for k in EVIDENCE_NUMBERS}
    out.update({k: ev.get(k) for k in EVIDENCE_FLAGS})
    return {k: out[k] for k in EVIDENCE_KEYS}


def _spectrum_out(spec):
    """The spectrum of ``_analysis`` with the fixed key set of the output (a missing number NaN)."""
    out = {k: np.nan if spec.get(k) is None else float(spec[k]) for k in ("df_hz", "oi", "rel_power")}
    out.update({"lead": spec.get("lead"), "per_lead": dict(spec.get("per_lead", {}))})
    return out


def _classify(v, a, merged, p, pacing):
    """(atrial_activity, cycle_ms, evidence dict): the type of atrial activity (stage 4 of the module docstring),
    tested in the order flutter (spectrum or rate, cycle self-similarity, 2:1 half-cycle test), discrete P waves,
    fibrillation, none. cycle_ms is the atrial cycle of flutter (the PP median or 1 / dominant frequency, or the
    half RR) and fibrillation (1 / dominant frequency), None otherwise. The type is None when the RR statistics are
    undefined (fewer than two RR intervals) and no other type holds. Sets ``a["march"]``."""
    # time domain: the P wave of the average beat is time-locked to the QRS, and the rate and regularity of the events
    spec = a["spectrum"]
    p_sync = v.p_sync
    locked = v.detection_points.get("p_onset") is not None and (p_sync is None or p_sync >= p["p_sync_min"])
    onsets = np.asarray([o for o, _, _ in merged], float)
    pp = rr_interval_series(onsets, v.fs, kind="events")[0] if onsets.size > 1 else np.zeros(0)
    pp_med = float(np.median(pp)) if pp.size else None
    pp_const = bool(pp.size >= 2 and (pp.max() - pp.min()) <= p["pp_constant_tol_pct"] / 100.0 * pp.mean())
    repeating = _repeating(pp, p)
    lo, hi = p["flutter_rate_bpm"]
    rate = S_PER_MIN * MS_PER_S / pp_med if pp_med is not None and pp_med != 0 else None
    # frequency domain: an organized residual whose dominant frequency lies in the flutter band
    df = spec.get("df_hz")
    # a missing (None) or zero organization index or relative power counts as 0 in the flutter tests only; the
    # evidence keeps the spectrum's values (NaN when missing)
    oi = spec.get("oi") if spec.get("oi") else 0.0
    relp = spec.get("rel_power") if spec.get("rel_power") else 0.0
    spec_flutter = bool(df is not None and lo / S_PER_MIN <= df <= hi / S_PER_MIN and oi >= p["flutter_oi_min"]
                        and relp >= p["flutter_rel_power_min"])
    peak_flutter = bool(rate is not None and lo <= rate <= hi and pp_const
                        and onsets.size >= p["peak_flutter_min_waves"])
    # one P morphology: most events match the average beat's P template (or, without one, the self template)
    corr = np.asarray([c for _, c, _ in merged], float)
    th, sh = (p["p_consistent_corr"], p["p_consistent_share"]) if a.get("tpl") is not None else \
        (p["p_self_consistent_corr"], p["p_self_consistent_share"])
    consistent = bool(corr.size >= p["discrete_min_p"] and np.isfinite(corr).all() and np.mean(corr >= th) >= sh)
    mr = _march_p(v, merged, p)
    a["march"] = mr
    # the marched rhythm is evidence of discrete atrial activity only at least as fast as the ventricles (AV block),
    # within the constant-rate tolerance (looser than the selection's strictly faster test); RR statistic march_rr_stat
    rr_all = rr_interval_series([b["r_peak"] for b in v.beats], v.fs)[0]
    marched = bool(mr is not None and mr["accepted"] and rr_all.size
                   and mr["cycle_ms"] <= (1.0 + p["pp_constant_tol_pct"] / 100.0)
                   * _rr_stat(rr_all, p["march_rr_stat"]))
    if marched and not consistent:
        # one morphology among the P waves on the marched rhythm (the off-rhythm events may be T residue), at the
        # correlation that keeps a candidate on it: a P wave on the T wave of a dissociated beat (complete AV block)
        # is distorted, and the constant atrial rate is itself the evidence
        ch = corr[mr["on_grid"]]
        th_m = min(th, p["select_rhythm_corr_min"]) if p["marched_consistent_rhythm_corr"] else th
        consistent = bool(ch.size >= p["discrete_min_p"] and np.isfinite(ch).all() and np.mean(ch >= th_m) >= sh)
    # ventricular irregularity, for fibrillation
    rr_rng, nrmssd, patterned = _rr_stats(v, p, pacing)
    ev = {"locked": locked, "p_sync": p_sync, "pp_constant": pp_const, "repeating": repeating, "atrial_rate_bpm": rate,
          "spec_flutter": spec_flutter, "peak_flutter": peak_flutter, "consistent": consistent, "rr_range_ms": rr_rng,
          "rr_nrmssd": nrmssd, "rr_patterned": patterned, "df_hz": df, "oi": spec.get("oi"),
          "rel_power": spec.get("rel_power"),
          "marched": marched, "march_cycle_ms": mr["cycle_ms"] if marched else None, "half_cycle_corr": None,
          "cycle_self_corr": None, "flutter_cycle": False, "flutter_2_to_1": False, "coupled_share": None,
          "locked_overridden": False}
    hc, hc_ms = _half_cycle_flutter(v, a, p)
    ev["half_cycle_corr"] = hc
    cc = _cycle_self_corr(v, a, p)
    ev["cycle_self_corr"] = cc
    # flutter from the spectrum or the rate of the events; with a time-locked P wave the spectrum needs a higher OI
    # (sinus P trains, whose harmonics also concentrate) or an event rate in the band
    if (spec_flutter and (not locked or oi >= p["flutter_oi_locked_min"] or (rate is not None and rate >= lo))) \
            or (peak_flutter and not locked):
        cyc = pp_med if peak_flutter else MS_PER_S / df
        return "flutter", cyc, ev
    # flutter with block (cycle self-similarity) and 2:1 flutter (half-cycle test), not when the organized residual
    # runs at the ventricular rate itself (1:1 atrial activity, e.g. retrograde P waves of a re-entrant
    # tachycardia): 2:1 flutter puts the atrial rate at twice the ventricular rate
    r_ = np.asarray([b["r_peak"] for b in v.beats], float)
    hr = S_PER_MIN * v.fs / float(np.median(np.diff(r_))) if r_.size > 1 else None
    one_to_one = bool(df is not None and hr is not None
                      and abs(df * S_PER_MIN - hr) <= p["pp_constant_tol_pct"] / 100.0 * hr
                      and oi >= p["flutter_oi_min"])
    if (cc is not None and p["flutter_cycle_corr_min"] is not None and cc >= p["flutter_cycle_corr_min"]
            and not one_to_one):
        ev["flutter_cycle"] = True
        return "flutter", MS_PER_S / df, ev
    if hc is not None and hc >= p["flutter_half_corr_min"] and not one_to_one:
        ev["flutter_2_to_1"] = True
        return "flutter", hc_ms, ev
    # AF-irregular RR intervals: a wide range, large successive differences and no repeating pattern
    irregular = bool(rr_rng is not None and rr_rng > p["rr_irregular_tol_ms"] and nrmssd >= p["af_nrmssd_min"]
                     and not patterned)
    # with AF-irregular RR intervals a time-locked P wave counts only when most dominant beats have one at a fixed PR
    # (an average beat can keep a P-like wave from a fraction of the beats)
    coupled = _coupled_share(v, merged, p)
    ev["coupled_share"] = coupled
    if irregular and locked and coupled < p["af_coupled_share_max"]:
        locked = False
        ev["locked_overridden"] = True
    # discrete P waves: time-locked, or enough P waves of one morphology at a constant, repeating or marched rate
    # below the flutter band
    enough = onsets.size >= max(p["discrete_min_p"], p["discrete_min_p_share"] * len(v.beats))
    if locked or (enough and consistent and (pp_const or repeating or marched) and (rate is None or rate < lo)):
        return "discrete_p", None, ev
    # no distinct P waves: fibrillation with irregular RR intervals, else no atrial activity
    if irregular or not p["fib_requires_irregular_rr"]:
        return "fibrillation", (MS_PER_S / df if df is not None and df != 0 else None), ev
    if rr_rng is None:
        return None, None, ev
    return "none", None, ev


def _p_axis_varies(v, activity, p):
    """The frontal axis of the P wave of every beat with one (net area from its P onset level over its P onset to
    offset, in I and aVF; axis atan2(aVF, I)) ranges, between the percentiles ``p_axis_percentiles`` (%; 10 and 90 by
    default), over more than ``p_axis_vary_deg`` degrees: the P waves come from more than one atrial focus (Philips
    WPACE 'varying PR interval & P axis'). The percentiles make the range robust to one badly delineated beat. None
    without leads I and aVF or with fewer than ``min_atrial_events`` such beats; False in fibrillation, flutter or
    without atrial activity."""
    if activity in ("fibrillation", "flutter", "none"):
        return False
    if "I" not in v.leads or "aVF" not in v.leads:
        return None
    x1, x2 = v.lead("I"), v.lead("aVF")
    ang = []
    for b in v.beats:
        on, off = b["points"].get("p_onset"), b["points"].get("p_offset")
        if on is None or off is None or off - on < MIN_SEGMENT_SAMPLES:
            continue
        # clipped at the record start (a negative index counts from the end); a P wave wholly before it is skipped
        a0, b0 = max(mround(on), 0), max(mround(off) + 1, 0)
        if b0 - a0 < MIN_SEGMENT_SAMPLES:
            continue
        s1 = x1[a0:b0]
        s2 = x2[a0:b0]
        # gain 1: the plain atan2(aVF, I) without the hexaxial gain of aVF, the reading p_axis_vary_deg applies to
        ax = ecg_frontal_axis(np.sum(s1 - s1[0]), np.sum(s2 - s2[0]), augmented_gain=1.0)
        if not np.isnan(ax):  # zero net area in both leads: no axis
            ang.append(ax)
    if len(ang) < p["min_atrial_events"]:
        return None
    ang = np.asarray(ang)
    lo, hi = np.percentile(ang, list(p["p_axis_percentiles"]))
    return bool(hi - lo > p["p_axis_vary_deg"])


def _p_class(v, activity, evidence, min_uv, notch_params):
    """The record's P-wave class (Emory: 'Normal: Upright (positive) and uniform; Inverted: Negative; Notched: P';
    None: Rhythm is junctional or ventricular'), or None when not classified.

    "none" in fibrillation, flutter or without atrial activity. With discrete P waves and a P wave in the average
    beat, its polarity in lead II (sinus origin is 'P positive in II'): the largest deviation from the P-onset level
    between the P onset and end, at least ``min_uv`` (uV, the CSE minimum wave). "inverted" when negative; when
    positive, "notched" when the P wave of II has a notch (oset.ecg.morphology.p_wave_notches, ``notch_params``;
    'Notched: P'' read as a notched P wave), else "normal" when the P waves are of one morphology ('uniform') or
    time-locked. None otherwise (P waves not time-locked, a P wave too small in II, no lead II). "buried" and
    "retrograde" P waves are not detected."""
    from oset.ecg.morphology.p_wave_notches import p_wave_notches

    if activity in ("fibrillation", "flutter", "none"):
        return "none"
    g = v.detection_points or {}
    x = v.avg.get("II")
    if activity != "discrete_p" or x is None or g.get("p_onset") is None or g.get("p_offset") is None:
        return None
    x = np.asarray(x, float)
    on, off = max(mround(g["p_onset"]), 0), mround(g["p_offset"])     # clipped at the window start
    seg = x[on:max(off + 1, 0)]
    seg = seg - seg[0] if seg.size else seg
    if seg.size < MIN_SEGMENT_SAMPLES or np.max(np.abs(seg)) < min_uv:
        return None
    k = int(np.argmax(np.abs(seg)))
    if seg[k] < 0:
        return "inverted"
    r = morph(p_wave_notches, x, v.fs, float(on), float(off), {} if notch_params is None else dict(notch_params))
    if r is None:
        return None
    if r["any_notch"]:
        return "notched"
    if (evidence or {}).get("consistent") or (evidence or {}).get("locked"):
        return "normal"
    return None


def _edge_beat_p_unobserved(v, min_events):
    """True when the first beat's P wave was not observed because its atrial window lies before the record start:
    its P onset is not delineated, its QRS onset is closer to the record start than the median PR (samples) of the
    other beats, and every other beat with a QRS onset has a delineated P onset. Such a beat is unobserved, not a
    beat without a P wave. False otherwise; None with fewer than ``min_events`` beats (``min_atrial_events``)."""
    b = v.beats
    if len(b) < min_events:
        return None
    # The PR intervals (samples, sorted) of the other beats that have both a QRS onset and a P onset.
    pts = [x["points"] for x in b]
    q0, p0 = pts[0].get("qrs_onset"), pts[0].get("p_onset")
    rest = [(x.get("p_onset"), x.get("qrs_onset")) for x in pts[1:] if x.get("qrs_onset") is not None]
    prs = sorted(q - pp for pp, q in rest if pp is not None)
    # The first beat's P wave would lie before the record start when its QRS onset (0-based: the distance from the
    # start) is nearer the start than the median PR (the upper middle value for an even count).
    return bool(q0 is not None and p0 is None and prs and all(pp is not None for pp, _ in rest)
                and q0 < prs[len(prs) // 2])


def _events(items):
    """{"onset": int array, "corr": float array, "from_beat": bool array} of [(onset, corr, from_beat)]."""
    return {"onset": np.asarray([int(o) for o, _, _ in items], dtype=int),
            "corr": np.asarray([float(c) for _, c, _ in items], dtype=float),
            "from_beat": np.asarray([bool(f) for _, _, f in items], dtype=bool)}


def atrial_activity_12lead(delineation, fs, *, pacing=None, band_hz=(1.0, 15.0), rel_th=0.35, noise_k=2.5,
                           abs_th_uv=15.0, refractory_ms=150.0, mask_post_ms=40.0, merge_ms=60.0,
                           flutter_rate_bpm=(220.0, 400.0), flutter_oi_min=0.65, flutter_oi_locked_min=0.9,
                           flutter_rel_power_min=0.05, pp_constant_tol_pct=10.0, rr_irregular_tol_ms=120.0,
                           p_sync_min=0.5, local_p_noise_k=1.5, p_consistent_corr=0.8, p_consistent_share=0.8,
                           discrete_min_p=3, repeat_tol_pct=15.0, repeat_share=0.7, self_window_ms=120.0,
                           p_self_consistent_corr=0.7, p_self_consistent_share=0.7, fib_requires_irregular_rr=True,
                           af_nrmssd_min=0.1, af_coupled_share_max=0.7, rr_min_nn=4, discrete_min_p_share=0.5,
                           flutter_half_corr_min=0.5, flutter_half_band_hz=(3.0, 15.0), flutter_cycle_corr_min=0.65,
                           march=True, hide_pre_ms=20.0, hide_t_ms=450.0, march_pp_range_ms=(300.0, 2000.0),
                           march_rr_stat="median", af_coupled_tol_ms=40.0, rr_cluster_gap_ms=80.0, rr_max_clusters=2,
                           rr_pattern_share=0.8, rr_pattern_min_share=0.25, select_p=True, select_corr_min=None,
                           select_pr_range_ms=(80.0, 400.0), select_pr_tol_ms=40.0, select_edge_ms=0.0,
                           select_hidden_corr_min=0.85, select_rhythm_corr_min=0.6,
                           marched_consistent_rhythm_corr=True, select_fill=True, select_fill_edge_ms=100.0,
                           select_default_qrs_ms=100.0, local_p_mask_guard_s=0.02, local_p_onset_max_s=0.08,
                           local_p_onset_frac=0.3, repeat_base_ratio=1.5, af_coupled_pr_max_ms=400.0,
                           rr_pattern_min_rr=4, flutter_half_min_beats=4, hide_lead_in_s=0.05,
                           select_fill_extend_s=0.04, peak_flutter_min_waves=4, p_class_min_uv=20.0,
                           p_notch_params=None, p_axis_vary_deg=60.0, p_axis_percentiles=(10, 90),
                           p_corr_lag_ms=20.0, min_atrial_events=3, march_select_rr_stat="mean"):
    """Atrial events, type of atrial activity and the atrial detections of a delineated 12-lead ECG.

    The QRS-T complexes of the atrial leads (II, III, aVF, V1, V2) are canceled by the templates of their shape
    clusters; the atrial events are the dominant beats' P waves and the peaks of the residual's envelope; the
    residual's spectrum gives its dominant frequency and organization. The type of atrial activity is decided in the
    order flutter, discrete P waves, fibrillation, none, from the spectrum, the rate, regularity and morphology of
    the events (marched out through the QRS-T complexes when hidden there) and the RR irregularity. In discrete P
    activity the events are then selected to one P wave per beat plus the non-conducted P waves. The stages and
    their sources are in the module docstring. Every detection reads the delineator's own points; the signal is the
    delineation's filtered ECG (uV).

    Limits: with fewer than two beats the record is not examined: every detection is missing, ``P_waves`` included
    (``edge_beat_p_unobserved`` too, unless ``min_atrial_events`` is below 2). Junctional, buried and retrograde P waves are not classed; the atrial cycle is given for
    flutter and fibrillation only.

    Parameters
    ----------
    delineation : dict
        The result of oset.ecg.delineation.ecg_delineate_12lead; its ECG must be in microvolts (uV): the absolute
        thresholds (``*_uv``, e.g. ``abs_th_uv``, ``p_class_min_uv``) are in uV. A delineation built by hand must
        hold the beats (``r_peaks`` and the beats' points in ``named_points``): the average beats and their points
        are read only when it has beats.
    fs : float
        Sampling frequency (Hz).
    pacing : dict, optional
        The result of oset.ecg.pacing.pacing_analysis_12lead: with fewer than ``rr_min_nn`` dominant-to-dominant RR
        intervals, the RR irregularity is judged on the intervals between unpaced beats.
    band_hz : tuple of float, default (1.0, 15.0)
        Band of the atrial peaks (Hz; Martinez et al. 2004).
    rel_th, noise_k : float, default 0.35, 2.5
        Threshold of the atrial peaks: share of the reference P amplitude, and multiple of the envelope noise (unitless;
        oset.ecg.rhythm.atrial_peak_detect). Empirical: chosen on PTB-XL 500 Hz records (no grid, record set or
        criterion recorded).
    abs_th_uv : float, default 15.0
        Smallest atrial peak (uV). Empirical: chosen on PTB-XL 500 Hz records (no grid, record set or criterion
        recorded).
    refractory_ms : float, default 150.0
        Refractory period of the atrial waves (ms; 400 per minute, above the flutter band).
    mask_post_ms : float, default 40.0
        The QRS residual is masked to this after the QRS offset (ms). Empirical: chosen on PTB-XL 500 Hz records (no
        grid, record set or criterion recorded).
    merge_ms : float, default 60.0
        A detected peak within this of a beat's P wave is that P wave (ms).
    flutter_rate_bpm : tuple of float, default (220.0, 400.0)
        Flutter band of the atrial rate (bpm; the widest printed, 'rates between 220 and 400').
    flutter_oi_min : float, default 0.65
        Organization index of a flutter residual (unitless; AF 0.33-0.55, flutter 0.75-0.97 on PTB-XL).
    flutter_oi_locked_min : float, default 0.9
        The same when the P wave of the average beat is time-locked (unitless). Empirical (no record).
    flutter_rel_power_min : float, default 0.05
        Residual band power over the ECG band power of a flutter residual (unitless). Empirical (no record).
    pp_constant_tol_pct : float, default 10.0
        A constant atrial cycle varies by at most this percentage of its mean (%; 'varies by < 0.16sec or < 10%').
    rr_irregular_tol_ms : float, default 120.0
        RR range above which the RR intervals are irregular (ms).
    p_sync_min : float, default 0.5
        P-wave synchrony from which the P wave of the average beat is time-locked (unitless; as
        ecg_delineate_12lead).
    local_p_noise_k : float, default 1.5
        Threshold of a local P search over the envelope noise (unitless). Empirical (no record).
    p_consistent_corr, p_consistent_share : float, default 0.8, 0.8
        One P morphology: correlation with the P template, and the share of P waves that reach it (unitless). Empirical
        (no record).
    discrete_min_p : int, default 3
        Fewest items for discrete P activity (count): PP intervals of repeating P waves (3 intervals are 4 P waves),
        atrial events of the one-morphology test and of the detected-P count, beats with a P wave for the second
        look. Empirical (no record).
    repeat_tol_pct : float, default 15.0
        Tolerance of a repeating PP interval (%). Empirical (no record).
    repeat_share : float, default 0.7
        Share of PP intervals that repeat (unitless). Empirical (no record).
    self_window_ms : float, default 120.0
        P-wave window of the self template without an average-beat P wave (ms).
    p_self_consistent_corr, p_self_consistent_share : float, default 0.7, 0.7
        One morphology against the self template (unitless). Empirical (no record).
    fib_requires_irregular_rr : bool, default True
        Fibrillation needs irregular RR intervals (Joglar et al. 2024); False: no distinct P waves suffice.
    af_nrmssd_min : float, default 0.1
        Smallest RMS of successive RR differences over the mean RR of fibrillation (unitless; PTB-XL AF records
        0.11-0.55, sinus records below 0.1).
    af_coupled_share_max : float, default 0.7
        With irregular RR intervals, a time-locked P wave counts only when at least this share of the dominant beats
        has one at a fixed PR (unitless).
    rr_min_nn : int, default 4
        Fewest dominant-to-dominant RR intervals; with fewer, the intervals between unpaced beats (count).
    discrete_min_p_share : float, default 0.5
        Detected P waves (not time-locked) number at least this share of the QRS complexes (unitless). Empirical (no
        record).
    flutter_half_corr_min : float, default 0.5
        Correlation at half the RR interval of 2:1 flutter (unitless; PTB-XL 2:1 flutter 0.5-0.9, sinus
        tachycardia at most 0.31).
    flutter_half_band_hz : tuple of float, default (3.0, 15.0)
        Band of the lag correlations (Hz).
    flutter_cycle_corr_min : float or None, default 0.65
        Correlation of the residual at one atrial cycle of flutter (unitless; None: off).
    march : bool, default True
        March out the atrial rhythm through the events (oset.ecg.rhythm.atrial_rhythm_march).
    hide_pre_ms : float, default 20.0
        A P wave may be hidden from this before a QRS onset (ms). Empirical (no record).
    hide_t_ms : float, default 450.0
        ... to the beat's T offset, or the QRS onset + hide_t_ms without one (ms).
    march_pp_range_ms : tuple of float, default (300.0, 2000.0)
        Range of the marched atrial cycle (ms).
    march_rr_stat : {"median", "mean"}, default "median"
        RR statistic the marched atrial cycle is compared with in the 'marched' evidence of discrete atrial
        activity (cycle at most (1 + pp_constant_tol_pct/100) times it). The median is robust to a pause or a
        premature beat. Any other value raises ValueError. The selection of the events on the march has its own
        statistic, ``march_select_rr_stat``.
    af_coupled_tol_ms : float, default 40.0
        PR tolerance of a coupled P wave (ms). Empirical (no record).
    rr_cluster_gap_ms : float, default 80.0
        RR intervals split into clusters at gaps above this (ms).
    rr_max_clusters : int, default 2
        Most clusters of a repeating RR pattern (count). Empirical (no record).
    rr_pattern_share : float, default 0.8
        Share of the positions at which the cluster labels repeat (unitless). Empirical (no record).
    rr_pattern_min_share : float, default 0.25
        Every cluster of a pattern holds at least this share of the intervals (unitless; trigeminy: 1/3).
    select_p : bool, default True
        Select the atrial events of discrete P activity (oset.ecg.rhythm.atrial_event_select); False: every
        candidate is an atrial event.
    select_corr_min : float, optional
        Correlation of a non-conducted P wave with the P template (unitless); None: ``p_consistent_corr`` with the
        average beat's template, ``p_self_consistent_corr`` without.
    select_pr_range_ms : tuple of float, default (80.0, 400.0)
        PR range of the P wave of a beat (ms).
    select_pr_tol_ms : float, default 40.0
        PR tolerance of the selection (ms). Empirical (no record).
    select_edge_ms : float, default 0.0
        A P wave whose QRS would not end this long before the record end is dropped (ms).
    select_hidden_corr_min : float, default 0.85
        Correlation of a candidate inside a QRS-T kept by its morphology (unitless). Empirical (no record).
    select_rhythm_corr_min : float, default 0.6
        Correlation of a candidate on the marched rhythm (unitless).
    marched_consistent_rhythm_corr : bool, default True
        One P morphology on an accepted march is judged at ``select_rhythm_corr_min``.
    select_fill : bool, default True
        Look again for the P wave of a dominant beat without one.
    select_fill_edge_ms : float, default 100.0
        Not within this of the record start (ms).
    select_default_qrs_ms : float, default 100.0
        QRS duration of the selection when the global QRS points are missing (ms).
    local_p_mask_guard_s : float, default 0.02
        A local P peak within this of the QRS mask is not a P wave (s). Empirical (no record).
    local_p_onset_max_s : float, default 0.08
        The onset of a local P wave lies at most this before its peak (s).
    local_p_onset_frac : float, default 0.3
        The onset is where the envelope falls below this times the peak (unitless). Empirical (no record).
    repeat_base_ratio : float, default 1.5
        The repeating cycle is the median of the PP intervals below this times their median (unitless).
    af_coupled_pr_max_ms : float, default 400.0
        Longest PR counted as coupled (ms).
    rr_pattern_min_rr : int, default 4
        A repeating RR pattern needs at least this many RR intervals (count).
    flutter_half_min_beats : int, default 4
        The 2:1 flutter test needs at least this many beats (count). Empirical (no record).
    hide_lead_in_s : float, default 0.05
        R peak to QRS onset of a beat without its own onset (s).
    select_fill_extend_s : float, default 0.04
        The second look searches this far beyond the PR window (s).
    peak_flutter_min_waves : int, default 4
        Fewest detected atrial waves for flutter from their rate (count). Empirical (no record).
    p_class_min_uv : float, default 20.0
        Smallest P deflection in lead II that has a polarity (uV; the CSE minimum wave).
    p_notch_params : dict, optional
        Overrides of the DEFAULTS of p_wave_notches (``from oset.ecg.morphology.p_wave_notches import DEFAULTS``;
        ``oset.ecg.morphology.p_wave_notches`` itself is the function) for the notched P-wave class.
    p_axis_vary_deg : float, default 60.0
        Robust range (between the ``p_axis_percentiles``) of the per-beat P axes counted as varying (deg). Empirical (no
        record).
    p_axis_percentiles : tuple of float, default (10, 90)
        Percentiles of the per-beat P axes between which their range is measured (%). The default drops the extreme
        10 % of the beats on each side: one outlier beat per side in a 10-beat record.
    p_corr_lag_ms : float, default 20.0
        Best-lag range of the correlation of an atrial event with the P template (ms), absorbing the onset error of
        the event. The default equals the per-beat P lag of ecg_delineate_12lead (``beat_lag_ms["p"]``) and the 20 ms
        PR tolerance of a constant PR (``pr_tol_ms`` of rhythm_analysis_12lead).
    min_atrial_events : int, default 3
        Fewest atrial events (or beats, or P axes) for the self template, the march, the irregularity flag, the P-axis
        test and ``edge_beat_p_unobserved`` (count). Three is the smallest set whose median tolerates one outlier and
        that gives two intervals to compare.
    march_select_rr_stat : {"mean", "median"}, default "mean"
        RR statistic of the selection of the events on the march: the candidates on the marched rhythm are kept
        when its cycle is below (1 - pp_constant_tol_pct/100) times this statistic of the RR intervals (ms), i.e.
        when the atria are faster than the ventricles. The mean RR is the record length per QRS complex, so the
        test reads 'P:QRS ratio > 1; more P waves than QRS complexes' (Emory report, Wenckebach). The median RR
        of a Wenckebach sequence is one of its conducted RR intervals: with a PP of 800 ms, 0.9 x median RR is 774
        ms for a 5:4 sequence (the march is rejected and the blocked P waves are dropped) and 0.9 x mean RR is 884
        ms. "median" is the behavior of OSET 5.0.0 (where ``march_rr_stat`` set both tests); it is robust to one
        pause. Any other value raises ValueError.

    Returns
    -------
    out : dict
        Always the same keys; None for a missing point, flag or class, NaN for a missing number.

        ``examined`` : bool
            False with fewer than two beats (every detection is then missing).
        ``p_waves`` : 1-D int array
            The onset (0-based sample, record axis) of every atrial event: P waves conducted or not, or the
            flutter / fibrillatory waves.
        ``atrial_activity`` : str or None
            "discrete_p", "flutter", "fibrillation" or "none".
        ``atrial_cycle_ms`` : float
            Atrial cycle of flutter and fibrillation (ms, rounded to 0.1; NaN otherwise).
        ``flutter_waves``, ``organized_atrial_activity`` : bool or None
            Flutter; discrete P waves.
        ``flutter_fib_indicator_count`` : float
            Detected atrial waves that are not the P wave of a beat (0 in discrete P activity).
        ``atrial_activity_irregular`` : bool or None
            Fibrillation, or atrial waves at no constant or repeating rate (None with fewer than
            ``min_atrial_events`` events).
        ``consistent_p_morphology`` : bool or None
            The P waves of discrete P activity are of one morphology (False without P waves).
        ``p_axis_varies`` : bool or None
            The frontal P axis varies from beat to beat by more than ``p_axis_vary_deg``.
        ``P_waves`` : str or None
            The P-wave class: "normal", "inverted", "notched" or "none" (no P waves).
        ``edge_beat_p_unobserved`` : bool or None
            The first beat's P wave lies before the record start.
        ``events``, ``candidates`` : dict
            The selected and the candidate atrial events: ``onset`` (1-D int, 0-based sample), ``corr`` (1-D
            float: correlation with the P template, NaN unknown), ``from_beat`` (1-D bool: the P wave of a beat).
            When a selection ran (discrete P activity with ``select_p``), ``candidates`` is the list the selection
            judged: the merged candidates plus the P wave of a non-dominant beat that no candidate lies near, in
            the order of ``selection``. A P wave found by the second look (``select_fill``) is in ``events`` only:
            it is not a candidate and has no reason.
        ``beat_p`` : dict
            The P waves of the dominant beats: ``beat`` (0-based beat index), ``onset``, ``peak``
            (1-D int, 0-based samples).
        ``evidence`` : dict
            The quantities behind the decision (locked, p_sync, pp_constant, repeating, atrial_rate_bpm,
            spec_flutter, peak_flutter, consistent, rr_range_ms, rr_nrmssd, rr_patterned, df_hz, oi, rel_power,
            marched, march_cycle_ms, half_cycle_corr, cycle_self_corr, flutter_cycle, flutter_2_to_1, coupled_share,
            locked_overridden): a fixed key set, a missing number NaN and a missing flag None.
        ``spectrum`` : dict
            Dominant frequency (Hz), organization index and relative power of the most organized atrial lead (NaN
            when none), the lead (None when none) and per_lead {lead: (df_hz, oi, rel_power)}.
        ``march`` : dict or None
            The result of atrial_rhythm_march.
        ``selection`` : list or None
            The reasons of atrial_event_select, one per entry of ``candidates`` (same order); None when no
            selection ran.
        ``analysis`` : dict
            The atrial leads (``leads``), the QRS-T residual (``residual``), its QRS ``mask``, the atrial peaks
            (``peaks``) and atrial_peak_detect's ``info``, the P template of the average beat (``template``, or
            None) and its points (``template_points``), for beat_classify_12lead and rhythm_analysis_12lead.
        ``params`` : dict
            The parameters used.

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026
    """
    p = {"band_hz": band_hz, "rel_th": rel_th, "noise_k": noise_k, "abs_th_uv": abs_th_uv,
         "refractory_ms": refractory_ms, "mask_post_ms": mask_post_ms, "merge_ms": merge_ms,
         "flutter_rate_bpm": flutter_rate_bpm, "flutter_oi_min": flutter_oi_min,
         "flutter_oi_locked_min": flutter_oi_locked_min, "flutter_rel_power_min": flutter_rel_power_min,
         "pp_constant_tol_pct": pp_constant_tol_pct, "rr_irregular_tol_ms": rr_irregular_tol_ms,
         "p_sync_min": p_sync_min, "local_p_noise_k": local_p_noise_k, "p_consistent_corr": p_consistent_corr,
         "p_consistent_share": p_consistent_share, "discrete_min_p": discrete_min_p,
         "repeat_tol_pct": repeat_tol_pct, "repeat_share": repeat_share, "self_window_ms": self_window_ms,
         "p_self_consistent_corr": p_self_consistent_corr, "p_self_consistent_share": p_self_consistent_share,
         "fib_requires_irregular_rr": fib_requires_irregular_rr, "af_nrmssd_min": af_nrmssd_min,
         "af_coupled_share_max": af_coupled_share_max, "rr_min_nn": rr_min_nn,
         "discrete_min_p_share": discrete_min_p_share, "flutter_half_corr_min": flutter_half_corr_min,
         "flutter_half_band_hz": flutter_half_band_hz, "flutter_cycle_corr_min": flutter_cycle_corr_min,
         "march": march, "hide_pre_ms": hide_pre_ms, "hide_t_ms": hide_t_ms, "march_pp_range_ms": march_pp_range_ms,
         "march_rr_stat": march_rr_stat,
         "af_coupled_tol_ms": af_coupled_tol_ms, "rr_cluster_gap_ms": rr_cluster_gap_ms,
         "rr_max_clusters": rr_max_clusters, "rr_pattern_share": rr_pattern_share,
         "rr_pattern_min_share": rr_pattern_min_share, "select_p": select_p, "select_corr_min": select_corr_min,
         "select_pr_range_ms": select_pr_range_ms, "select_pr_tol_ms": select_pr_tol_ms,
         "select_edge_ms": select_edge_ms, "select_hidden_corr_min": select_hidden_corr_min,
         "select_rhythm_corr_min": select_rhythm_corr_min,
         "marched_consistent_rhythm_corr": marched_consistent_rhythm_corr, "select_fill": select_fill,
         "select_fill_edge_ms": select_fill_edge_ms, "select_default_qrs_ms": select_default_qrs_ms,
         "local_p_mask_guard_s": local_p_mask_guard_s, "local_p_onset_max_s": local_p_onset_max_s,
         "local_p_onset_frac": local_p_onset_frac, "repeat_base_ratio": repeat_base_ratio,
         "af_coupled_pr_max_ms": af_coupled_pr_max_ms, "rr_pattern_min_rr": rr_pattern_min_rr,
         "flutter_half_min_beats": flutter_half_min_beats, "hide_lead_in_s": hide_lead_in_s,
         "select_fill_extend_s": select_fill_extend_s, "peak_flutter_min_waves": peak_flutter_min_waves,
         "p_class_min_uv": p_class_min_uv, "p_notch_params": p_notch_params, "p_axis_vary_deg": p_axis_vary_deg,
         "p_axis_percentiles": tuple(p_axis_percentiles), "p_corr_lag_ms": p_corr_lag_ms,
         "min_atrial_events": min_atrial_events, "march_select_rr_stat": march_select_rr_stat}
    if march_rr_stat not in ("median", "mean"):
        raise ValueError(f"march_rr_stat: {march_rr_stat!r} is not 'median' or 'mean'")
    if march_select_rr_stat not in ("median", "mean"):
        raise ValueError(f"march_select_rr_stat: {march_select_rr_stat!r} is not 'median' or 'mean'")
    v = DelineationView(delineation, fs)
    # the output with every key, for a record that cannot be examined
    empty = {"onset": np.zeros(0, dtype=int), "corr": np.zeros(0), "from_beat": np.zeros(0, dtype=bool)}
    out = {"examined": False, "p_waves": np.zeros(0, dtype=int), "atrial_activity": None, "atrial_cycle_ms": np.nan,
           "flutter_waves": None, "flutter_fib_indicator_count": np.nan, "organized_atrial_activity": None,
           "atrial_activity_irregular": None, "consistent_p_morphology": None, "p_axis_varies": None,
           "P_waves": None, "edge_beat_p_unobserved": _edge_beat_p_unobserved(v, min_atrial_events), "events": dict(empty),
           "candidates": dict(empty), "beat_p": {"beat": np.zeros(0, dtype=int), "onset": np.zeros(0, dtype=int),
                                                "peak": np.zeros(0, dtype=int)},
           "evidence": _evidence_out({}), "spectrum": _spectrum_out({}), "march": None, "selection": None,
           "analysis": {"leads": (), "rows": [], "residual": None, "mask": None, "peaks": None, "info": None,
                        "template": None, "template_points": None}, "params": p}
    # Fewer than two beats: no QRS-T template and no RR interval; nothing is examined, every detection is missing.
    if len(v.beats) < 2:
        return out
    # QRS-T cancellation, atrial peaks and spectrum; the candidate events
    a = _analysis(v, p)
    merged = _merge_p(v, a, p)
    # The type of atrial activity, judged on all candidates
    activity, cycle, ev = _classify(v, a, merged, p, pacing)
    candidates = merged
    why = None
    # The atrial events of discrete P activity
    if activity == "discrete_p" and select_p:
        merged, why, candidates = _select_p(v, a, merged, p)
    # The detections
    det = {}
    if activity is not None:
        det["flutter_waves"] = activity == "flutter"
        det["organized_atrial_activity"] = activity == "discrete_p"
        det["flutter_fib_indicator_count"] = 0.0 if activity == "discrete_p" else \
            float(sum(1 for _, _, f in merged if not f))
    # irregular atrial activity: fibrillation, or atrial waves at no constant or repeating rate
    if activity == "fibrillation":
        det["atrial_activity_irregular"] = True
    elif len(merged) >= min_atrial_events:
        det["atrial_activity_irregular"] = not bool(ev["pp_constant"] or ev["repeating"])
    corr = np.asarray([c for _, c, _ in merged], float)
    if activity == "discrete_p" and corr.size >= discrete_min_p and np.isfinite(corr).all():
        det["consistent_p_morphology"] = bool(ev["consistent"])
    elif activity in ("flutter", "fibrillation", "none"):
        det["consistent_p_morphology"] = False
    out.update(det)
    out.update({
        "examined": True, "p_waves": np.asarray([int(o) for o, _, _ in merged], dtype=int),
        "atrial_activity": activity,
        "atrial_cycle_ms": (mround(float(cycle) * DECI) / DECI  # 0.1 ms, half away from zero
                            if activity in ("flutter", "fibrillation") and cycle is not None and cycle != 0
                            else np.nan),
        "p_axis_varies": _p_axis_varies(v, activity, p),
        "P_waves": _p_class(v, activity, ev, p_class_min_uv, p_notch_params),
        "events": _events(merged), "candidates": _events(candidates),
        "beat_p": {"beat": np.asarray([c[0] for c in a["core_p"]], dtype=int),
                   "onset": mround(np.asarray([c[1] for c in a["core_p"]], float)).astype(int),
                   "peak": mround(np.asarray([c[2] for c in a["core_p"]], float)).astype(int)},
        "evidence": _evidence_out(ev), "spectrum": _spectrum_out(a["spectrum"]), "march": a["march"], "selection": why,
        "analysis": {"leads": tuple(v.leads[i] for i in a["rows"]), "rows": list(a["rows"]),
                     "residual": a["residual"], "mask": a["mask"], "peaks": a["peaks"], "info": a["info"],
                     "template": a["tpl"], "template_points": a["tp"]}})
    return out


