"""
av_conduction_pattern - The relation between the atrial events (P-wave onsets) and
the QRS complexes of a record: PR per beat, P waves per RR interval, blocked P waves,
the conduction ratio, and the AV conduction pattern (1:1, Mobitz I, Mobitz II,
complete block, other) with AV dissociation.

Definitions (per beat i, q_i its QRS onset):

- last P-to-R: q_i minus the onset of the latest P wave after q_(i-1) and before q_i;
  the PR of the beat when that interval lies in `pr_range_ms` (conducting P wave).
- P waves per RR: the P onsets in (q_(i-1), q_i].
- blocked P wave: a P wave with no QRS onset `pr_range_ms` after it (that is not the
  conducting P wave of a beat); it drops a QRS when the RR interval around it is at
  least `drop_rr_ratio` median PP intervals and it is 'on time' (the PP interval
  before it within `pp_tol_pct` of the median PP interval; a premature non-conducted
  P wave is a blocked PAC, Emory report, p. 90), unless `drop_on_time` is False.
- constant P rate: PP range (longest minus shortest) within `pp_tol_pct` of the mean
  PP (the sinus-arrhythmia boundary 'varies by < 0.16sec or < 10%', Emory report,
  pp. 60, 63); regular ventricular rhythm: RR range within `rr_tol_ms` (120 ms: an
  irregular R-R interval is a range of more than 120 ms, Emory report, p. 63).
- Mobitz I: a blocked P wave after conducted beats whose PR lengthens, the last PR
  before the block longer than the first PR after it by more than `pr_tol_ms`
  ('the first PR interval after the dropped beat is shorter than the last conducted
  PR interval', Drezner et al. 2017, p. 3; Kusumoto et al. 2019, Table 3, p. 9).
  Mobitz II: a blocked P wave at a constant P rate with the PR before and after the
  block within `pr_tol_ms` (0.02 s: Barold and Herweg 2024, p. 2; Barold and Hayes
  2001, p. 2), not 2:1 (Kusumoto et al. 2019, p. 9: 'excluding 2:1 atrioventricular
  block').
- complete block: more P waves than QRS complexes, a constant P rate, a regular
  ventricular rhythm and a last-P-to-R range above `dissociation_range_ms` with no
  conducting relation ('No evidence of atrioventricular conduction', Kusumoto et al.
  2019, p. 9; 'more P waves than QRS complexes, and the ventricular rhythm is
  regular', Drezner et al. 2017, p. 21).
- AV dissociation: the last-P-to-R interval varies by more than
  `dissociation_range_ms` over the beats, fewer than `assoc_share_min` of them keep it
  within half that range of its median, without a Mobitz I or Mobitz II cycle (every
  beat conducted at a PR in `pr_range_ms`) explaining it ('Atrial and ventricular
  complexes independent', Minnesota Code, p. 4; 'variable P-R intervals', Minnesota
  Code, p. 5; 'considerable variation of the apparent PR intervals', Philips DXL
  Physician's Guide, p. 41).
- one_to_one: every RR interval holds one P wave and every beat a conducting P wave.
- ratio: "1:1", or "N:1" when at least `ratio_share` of the RR intervals hold N P
  waves (N = 2, 3), else "other".

Onsets are 0-based samples at `fs` (Hz); intervals are in ms. A record with fewer
than two P waves or two beats returns the per-beat values and None for the pattern.

Revision History:
    2026: First release (ecg-diagnosis project); the 120 ms RR-range limit of a regular ventricular rhythm is
        the irregular R-R boundary of the Emory report
    2026: "assoc_share" is always in the result (NaN on the early return); help text and comments revised
        (OSET review)
    2026: p_of_beat is float with NaN for a beat without a conducting P wave (was -1), as in MATLAB and in
        p_qrs_pairing (OSET review; Python change only, MATLAB unchanged)

Authors:
    Reza Sameni, 2026

References:
    Kusumoto FM, Schoenfeld MH, Barrett C, et al. 2018 ACC/AHA/HRS Guideline on the
    Evaluation and Management of Patients With Bradycardia and Cardiac Conduction
    Delay. Circulation 2019;140:e382-e482. doi:10.1161/CIR.0000000000000628 (Table 3).
    Barold SS, Herweg B. Front Cardiovasc Med 2024;11:1450705.
    doi:10.3389/fcvm.2024.1450705. Barold SS, Hayes DL. Mayo Clin Proc 2001;76:44-57.
    doi:10.4065/76.1.44. Drezner JA, et al. Br J Sports Med 2017;51:704-731.
    doi:10.1136/bjsports-2016-097331.
    M. Fatemi, An Overview of Electrocardiography: Devices, Features and Diagnosis
    (Emory report, 2016), pp. 60, 63, 90.
    The Minnesota Code Classification System for Electrocardiographic Findings,
    University of Minnesota, ECG Coding Center, 2003, pp. 4-5.
    Philips DXL ECG Algorithm Physician's Guide, Revision J, 2025, p. 41.
    No published source gives the dissociation range, the ratio share or the drop
    and association limits; they are parameters.
    Page numbers are PDF page indices.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def av_conduction_pattern(p_onsets, qrs_onsets, fs, eligible=None, pr_range_ms=(80.0, 400.0), pr_tol_ms=20.0,
                          pp_tol_pct=10.0, rr_tol_ms=120.0, dissociation_range_ms=80.0, ratio_share=0.8, pp_constant=None,
                          drop_rr_ratio=1.5, assoc_share_min=0.7, drop_on_time=True):
    """AV relation of a record.

    Parameters
    ----------
    p_onsets : array_like
        0-based onsets of every P wave (atrial event), increasing.
    qrs_onsets : array_like
        0-based QRS onset of every beat, increasing.
    fs : float
        Sampling frequency (Hz).
    eligible : array_like of bool, optional
        Beats that may be conducted (e.g. not ventricular ectopic, escape or paced);
        the conduction pattern is judged on them. Default all.
    pr_range_ms : tuple of float, optional
        PR range of a conducting P wave (ms). Default (80, 400).
    pr_tol_ms : float, optional
        Two PR intervals within this tolerance are equal (ms). Default 20.
    pp_tol_pct : float, optional
        Constant P rate tolerance, % of the mean PP. Default 10.
    rr_tol_ms : float, optional
        Regular ventricular rhythm tolerance (RR range, ms). Default 120.
    dissociation_range_ms : float, optional
        Last-P-to-R range above which atria and ventricles are dissociated (ms). Default 80.
    ratio_share : float, optional
        Share of the RR intervals with N P waves for an N:1 ratio. Default 0.8.
    drop_rr_ratio : float, optional
        A blocked P wave drops a QRS only when the RR interval around it is at least this many
        median PP intervals (a non-conducted P wave leaves a pause). Default 1.5.
    drop_on_time : bool, optional
        Only a blocked P wave on time (its PP interval within `pp_tol_pct` of the median PP)
        drops a QRS: 'The nonconducted PAC will have an abnormal P wave and will occur
        prematurely. In Type I, the P wave is normal and occurs on schedule, not
        prematurely' (Emory report, p. 90). Default True.
    assoc_share_min : float, optional
        Atria and ventricles are dissociated only when fewer than this share of the beats have
        their last-P-to-R within half the dissociation range of its median. Default 0.7.
    pp_constant : bool, optional
        The caller's judgement of a constant P rate (e.g. robust to a P wave hidden in a QRS);
        default: the PP range within `pp_tol_pct` of the mean PP.

    Returns
    -------
    out : dict
        "pattern" (one_to_one / mobitz_I / mobitz_II / complete_block / other, or None
        when it cannot be told), "ratio" ("1:1", "2:1", "3:1", "other" or None),
        "dissociation" (bool or None), "pr_ms" (per beat, NaN without a conducting P),
        "last_p_to_r_ms" (per beat, NaN), "p_of_beat" (per beat, float
        index of the conducting P, NaN without one),
        "p_per_rr" (per beat, -1 for the first), "blocked_p" (indices of blocked P
        waves), "blocked_on_time" (bool per blocked P), "pr_before_drop"
        ("increasing" / "constant" / "none" / None), "pp_constant" (bool or None),
        "rr_regular" (bool or None), "drops" (list of (beat before, beat after, P index)),
        "assoc_share" (the share of the eligible beats whose last-P-to-R lies within half of
        `dissociation_range_ms` of its median; NaN with fewer than two such beats or fewer than two
        P waves or beats). The key set is fixed: every key is always present.
    """
    p = np.asarray(p_onsets, dtype=float).ravel()
    q = np.asarray(qrs_onsets, dtype=float).ravel()
    nb, npw = q.size, p.size
    el = np.ones(nb, dtype=bool) if eligible is None else np.asarray(eligible, dtype=bool).ravel()
    # Samples to ms.
    tom = lambda v: v * 1000.0 / fs
    lp = np.full(nb, np.nan)
    pr = np.full(nb, np.nan)
    pob = np.full(nb, np.nan)  # float: NaN marks a beat without a conducting P wave (as MATLAB and p_qrs_pairing)
    per = np.full(nb, -1, dtype=int)
    # Per beat: the latest P wave since the preceding QRS onset (its last P-to-R; the PR when in pr_range_ms) and the
    # P waves in the RR interval ending at the beat.
    for i in range(nb):
        lo = q[i - 1] if i > 0 else -np.inf  # the first beat: every P before it
        idx = np.flatnonzero((p > lo) & (p < q[i]))
        if i > 0:  # the first beat has no RR interval (stays -1)
            per[i] = int(np.sum((p > q[i - 1]) & (p <= q[i])))
        if idx.size:
            j = int(idx[-1])
            lp[i] = tom(q[i] - p[j])
            if pr_range_ms[0] <= lp[i] <= pr_range_ms[1]:
                pr[i] = lp[i]
                pob[i] = j
    # Blocked P waves: not the conducting P wave of a beat and no QRS onset at a conducting PR after them.
    conducted = {int(j) for j in pob if np.isfinite(j)}
    blocked = []
    for j in range(npw):
        if j in conducted:
            continue
        after = q[(q >= p[j]) & (q <= p[j] + pr_range_ms[1] * fs / 1000.0)]
        if after.size and tom(after[0] - p[j]) >= pr_range_ms[0]:
            continue                      # a QRS follows at a conducting PR (an ineligible beat's P, e.g. fusion)
        if q.size and (p[j] < q[0] or p[j] > q[-1]):
            continue                      # before the first or after the last QRS: cannot be told
        blocked.append(j)
    # A blocked P wave is on time when the PP interval before it is within pp_tol_pct of the median PP (ms).
    pp = np.diff(p) * 1000.0 / fs if npw > 1 else np.zeros(0)
    pp_med = float(np.median(pp)) if pp.size else np.nan
    on_time = [bool(j > 0 and np.isfinite(pp_med) and abs(pp[j - 1] - pp_med) <= pp_tol_pct / 100.0 * pp_med)
               for j in blocked]
    # Constant P rate and regular ventricular rhythm from the PP and RR ranges; None with fewer than two intervals.
    if pp_constant is None:
        pp_constant = None if pp.size < 2 else bool((pp.max() - pp.min()) <= pp_tol_pct / 100.0 * pp.mean())
    rr = np.diff(q) * 1000.0 / fs if nb > 1 else np.zeros(0)
    rr_regular = None if rr.size < 2 else bool(rr.max() - rr.min() <= rr_tol_ms)
    out = {"pr_ms": pr, "last_p_to_r_ms": lp, "p_of_beat": pob, "p_per_rr": per, "blocked_p": blocked,
           "blocked_on_time": on_time, "pp_constant": pp_constant, "rr_regular": rr_regular,
           "pattern": None, "ratio": None, "dissociation": None, "pr_before_drop": None, "drops": [],
           "assoc_share": np.nan}
    # Fewer than two P waves or two beats: no pattern can be told.
    if npw < 2 or nb < 2:
        return out
    # Drops: a blocked P wave (on time, unless drop_on_time is off) between two eligible beats whose RR interval is a
    # pause of at least drop_rr_ratio median PP intervals.
    drops = []
    for j, ot in zip(blocked, on_time):
        k = int(np.searchsorted(q, p[j]))          # beat after the blocked P
        if (ot or not drop_on_time) and 1 <= k < nb and el[k - 1] and el[k] and np.isfinite(pp_med) \
                and tom(q[k] - q[k - 1]) >= drop_rr_ratio * pp_med:
            drops.append((k - 1, k, j))
    out["drops"] = drops
    # Conduction ratio from the P counts of the RR intervals between two eligible beats.
    cnt = np.array([per[i] for i in range(1, nb) if el[i] and el[i - 1]])
    if cnt.size:
        if np.all(cnt == 1):
            out["ratio"] = "1:1"
        else:
            out["ratio"] = "other"
            for nratio in (2, 3):  # the 2:1 and 3:1 conduction ratios
                if np.mean(cnt == nratio) >= ratio_share:
                    out["ratio"] = f"{nratio}:1"
    # Range of the last P-to-R over the eligible beats (NaN with fewer than two).
    lpe = lp[el & np.isfinite(lp)]
    lp_range = float(lpe.max() - lpe.min()) if lpe.size >= 2 else np.nan
    # share of the beats whose last-P-to-R lies within half the dissociation range of the median: a fixed relation
    assoc = float(np.mean(np.abs(lpe - np.median(lpe)) <= dissociation_range_ms / 2.0)) if lpe.size >= 2 else np.nan
    # PR before / after each drop: lengthening ("increasing", or "jump" when the run before the drop does not lengthen
    # by more than pr_tol_ms), equal within pr_tol_ms ("constant"), or "other".
    kinds = []
    for (a, b, j) in drops:
        if not (np.isfinite(pr[a]) and np.isfinite(pr[b])):
            continue
        if pr[a] - pr[b] > pr_tol_ms:
            # lengthening before the drop: the conducted beats before a, back to the previous drop
            seq = [pr[a]]
            m = a - 1
            while m >= 0 and el[m] and np.isfinite(pr[m]) and per[m + 1] == 1:  # one P in the RR to m + 1: no drop
                seq.insert(0, pr[m])
                m -= 1
            kinds.append("increasing" if len(seq) < 2 or seq[-1] - seq[0] > pr_tol_ms else "jump")
        elif abs(pr[a] - pr[b]) <= pr_tol_ms:
            kinds.append("constant")
        else:
            kinds.append("other")
    # One kind for the record only when every drop agrees; "none" when there is no drop.
    if drops:
        if kinds and all(k == "increasing" for k in kinds):
            out["pr_before_drop"] = "increasing"
        elif kinds and all(k == "constant" for k in kinds):
            out["pr_before_drop"] = "constant"
        else:
            out["pr_before_drop"] = None
    elif out["ratio"] is not None:
        out["pr_before_drop"] = "none"
    # a Mobitz cycle explains a varying last-P-to-R only when every eligible beat (with a P wave before it) is conducted
    conducted_all = bool(np.all(np.isfinite(pr[el & np.isfinite(lp)])))
    explained = bool(drops) and out["pr_before_drop"] in ("increasing", "constant") and conducted_all
    if np.isfinite(lp_range):
        out["dissociation"] = bool(lp_range > dissociation_range_ms and assoc < assoc_share_min and not explained)
    out["assoc_share"] = assoc
    # The pattern, in order of precedence: 1:1, complete block, Mobitz I, Mobitz II (not at 2:1), other.
    # every eligible beat conducted (the first beat counts only when a P wave precedes it in the record)
    chk = el.copy()
    if nb and not np.isfinite(lp[0]):
        chk[0] = False
    all_pr = bool(np.all(np.isfinite(pr[chk]))) if chk.any() else False
    if out["ratio"] == "1:1" and all_pr and not out["dissociation"]:
        out["pattern"] = "one_to_one"
    elif (out["dissociation"] and npw > nb and pp_constant and rr_regular):
        out["pattern"] = "complete_block"
    elif drops and out["pr_before_drop"] == "increasing":
        out["pattern"] = "mobitz_I"
    elif drops and out["pr_before_drop"] == "constant" and pp_constant and out["ratio"] != "2:1":
        out["pattern"] = "mobitz_II"
    elif out["ratio"] is not None:
        out["pattern"] = "other"
    return out
