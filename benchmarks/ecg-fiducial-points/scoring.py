"""References and keyed rows of the delineation benchmarks.

The **reference beat set** of a database is built from the annotations alone, independently of every method and
detector (``qtdb_reference``, ``ludb_reference``, ``ptbxl_reference``). Each method's beats are then matched to the
reference beats one to one within ``beat_match_ms`` (config/protocol.json), and every (reference beat, lead, point)
gives one **row**, keyed by (database, record, beat, lead, point):

    ref       the reference value (ms; a point from the reference beat's R peak, an interval as it is; NaN when the
              reference does not mark it)
    val       the method's value on the same axis (NaN when the method gives none, or its beat was not detected)
    detected  whether the method has a beat matched to the reference beat
    bound     1 when the method's point sits on a search bound of the delineator, 0 when not, -1 when not applicable
    stratum   the reference beat's type (QTDB: the AAMI EC57 class N, S, V, F, Q or other, see ``qtdb_beat_types``)

So every method is scored on the same reference beats, and a beat or point a method misses is a counted miss, never
an exclusion. The error of a row is val - ref.

Revision History:
    2026: Ported from ecg-diagnosis (tools/physionet_check.py, tools/delineation_benchmark.py)
    2026: All annotated QTDB beats, one-to-one matching, misses counted, keyed rows, the LUDB floors on the scored
          beats (benchmark review, the benchmark review of 2026-12-20 (OSET development records), items 69-71, 75)
    2026: QTDB beat types from the source database's beat labels (.atr), else from q1c (OSET decision 27)

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import json
import math

import numpy as np

from benchmarks.common import archive, config, data, matching
from benchmarks.common.stats import MS_PER_S
from benchmarks.ecg_fiducial_points.raw import FIDS

#: intervals compared beat by beat, from the two points of the same source
INTERVALS = {"PR": ("p_onset", "qrs_onset"), "Pdur": ("p_onset", "p_offset"), "QRSdur": ("qrs_onset", "qrs_offset"),
             "QT": ("qrs_onset", "t_offset")}
KEYS = FIDS + tuple(INTERVALS)
LABELS = {"p_onset": "P onset", "p_peak": "P peak", "p_offset": "P end", "qrs_onset": "QRS onset",
          "qrs_offset": "QRS end", "t_peak": "T peak", "t_offset": "T end", "PR": "PR interval",
          "Pdur": "P duration", "QRSdur": "QRS duration", "QT": "QT interval"}
#: QTDB beat strata: the AAMI EC57 classes of the beat labels
BEAT_CODES = data.BEAT_CODES
STRATA = data.AAMI_CLASSES
#: the annotator whose beat labels give a QTDB beat's type: the beat labels of the source database (MIT-BIH and its
#: siblings, the European ST-T database), reviewed by cardiologists; QTDB's .pu / .pu0 / .pu1 are automatic and
#: label every beat N, so they carry no type
QTDB_TYPE_ANNOTATOR = "atr"
QTDB_PAIR_MS = 60.0             # ms: the largest QRS-mark distance at which a q2c beat is the same as a q1c beat
# LUDB reference (the cardiologists' marks, lead by lead)
LUDB_LEADS = ("i", "ii", "iii", "avr", "avl", "avf", "v1", "v2", "v3", "v4", "v5", "v6")
LUDB_NAMES = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")
LUDB_P_SEARCH_S = 0.4           # s: a lead's P wave is its last P mark peaking up to this before the lead's QRS onset
LUDB_T_SEARCH_S = 0.6           # s: a lead's T wave is its first T mark peaking up to this after the lead's QRS end
#: the across-lead reference of LUDB in words (``ludb_reference``, 'across'), one wording for the reports and pages
LUDB_ACROSS_RULE = (
    "The across-lead reference of a beat is built from the cardiologists' lead marks alone. The leads that enter "
    "are the leads that mark the beat's QRS (any number of them, no minimum). Each such lead contributes its own "
    "QRS onset and end, its P wave (the lead's last P mark whose peak lies up to "
    f"{LUDB_P_SEARCH_S:g} s before the lead's QRS onset) and its T wave (the lead's first T mark whose peak lies up "
    f"to {LUDB_T_SEARCH_S:g} s after the lead's QRS end); a lead without that mark is left out of that point, and a "
    "beat without the mark in any lead has no reference for it (and is not scored at it). The reference onset is "
    "the **earliest** of these lead onsets and the reference end the **latest** of these lead ends (the peaks: the "
    "median), per beat, with no outlier rule: one lead whose T wave is marked late sets the reference T end, "
    "however far it lies from the other leads. A reference interval is the difference of two such extremes (QT: "
    "the latest lead T end minus the earliest lead QRS onset)")
# search bounds of the delineator (ecg_delineate_avg_beat.DEFAULTS); a point within this of a bound sits on it
BOUND_TOL_SAMPLES = 1           # samples
SL_COLUMNS = {"PR": "PR_Int_Global", "Pdur": "P_Dur_Global", "QRSdur": "QRS_Dur_Global", "QT": "QT_Int_Global"}
#: the global points of the commercial references (PTB-XL+ features; ms on the reference's own median beat, from
#: its first sample): the same column names in 12sl_features.csv and unig_features.csv (T onset left out: PTB-XL+
#: calls it not defined unambiguously)
REF_POINT_COLUMNS = {"p_onset": "P_On_Global", "p_offset": "P_Off_Global", "qrs_onset": "QRS_On_Global",
                     "qrs_offset": "QRS_Off_Global", "t_offset": "T_Off_Global"}
#: the reference's values void where it found no P wave (config/protocol.json, commercial_references: Uni-G writes
#: a PR interval and a P duration even where it found no P wave)
P_KEYS = ("PR", "Pdur", "p_onset", "p_offset")
COLUMNS = ("rec", "beat", "lead", "point", "stratum", "ref", "val", "detected", "bound")
#: the columns the archive keeps beside the scored ones (never scored): the method's beat index (-1: none), its R
#: peak (samples), the search window of the point (ms from the reference R; NaN: none) and why a method value is
#: missing ('' when it is not)
EXTRA_COLUMNS = ("mbeat", "r_m", "bnd_lo", "bnd_hi", "why")
EXTRA_DEFAULTS = (-1, np.nan, np.nan, np.nan, "")
#: the missing reason of a point code of a raw output (raw.codes)
CODE_REASON = {"a": "absent", "x": "not_delineated"}


def _ok(v):
    return v is not None and np.isfinite(v)


def on_bound(pts, k, r, fs):
    """1 when point `k` of `pts` (samples) sits on a search bound of the delineator, 0 when not, -1 when the rule
    does not apply: P onset at the P-search start (p_search_ms before the QRS onset); P end at the QRS onset; QRS
    onset or end at the QRS search limits around R (qrs_max_before_r_ms, qrs_max_after_r_ms); T peak at its search
    start (st_min_ms after the QRS end); T end at the end of its range after the T peak (t_tail_ms) or at the T search
    end (t_end_max_ms after R). Bounds of ecg_delineate_avg_beat.DEFAULTS."""
    from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS as D
    s = fs / MS_PER_S
    tol = BOUND_TOL_SAMPLES
    v = pts.get(k)
    if not _ok(v):
        return -1
    q0, q1, tp = pts.get("qrs_onset"), pts.get("qrs_offset"), pts.get("t_peak")
    if k == "p_onset":
        return -1 if not _ok(q0) else int(q0 - v >= D["p_search_ms"] * s - tol)
    if k == "p_offset":
        return -1 if not _ok(q0) else int(q0 - v <= tol)
    if k == "qrs_onset":
        return -1 if not _ok(r) else int(r - v >= D["qrs_max_before_r_ms"] * s - tol)
    if k == "qrs_offset":
        return -1 if not _ok(r) else int(v - r >= D["qrs_max_after_r_ms"] * s - tol)
    if k == "t_peak":
        return -1 if not _ok(q1) else int(v - q1 <= D["st_min_ms"] * s + tol)
    if k == "t_offset":
        a = _ok(tp) and v - tp >= D["t_tail_ms"] * s - tol
        b = _ok(r) and v - r >= D["t_end_max_ms"] * s - tol
        return int(bool(a or b))
    return -1


def bound_window(pts, k, r, fs):
    """(start, end) in samples of the search window of point `k` that ``on_bound`` tests (None where the rule does
    not apply or the point it hangs on is missing): P onset from the P-search start; P end up to the QRS onset; QRS
    onset and end within their limits around R; T peak from its search start; T end up to the T search end after R
    (or the end of its range after the T peak, the earlier one). Bounds of ecg_delineate_avg_beat.DEFAULTS."""
    from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS as D
    s = fs / MS_PER_S
    q0, q1, tp = pts.get("qrs_onset"), pts.get("qrs_offset"), pts.get("t_peak")
    if k == "p_onset" and _ok(q0):
        return q0 - D["p_search_ms"] * s, q0
    if k == "p_offset" and _ok(q0):
        return None, q0
    if k == "qrs_onset" and _ok(r):
        return r - D["qrs_max_before_r_ms"] * s, r
    if k == "qrs_offset" and _ok(r):
        return r, r + D["qrs_max_after_r_ms"] * s
    if k == "t_peak" and _ok(q1):
        return q1 + D["st_min_ms"] * s, None
    if k == "t_offset":
        ends = [v for v in ((tp + D["t_tail_ms"] * s) if _ok(tp) else None,
                            (r + D["t_end_max_ms"] * s) if _ok(r) else None) if v is not None]
        return (tp if _ok(tp) else None), (min(ends) if ends else None)
    return None


class Rows:
    """Columnar keyed rows (see the module docstring); ``add`` one row, ``arrays`` the numpy columns. The
    EXTRA_COLUMNS (keyword arguments of ``add``) are kept for the archive and never scored."""

    def __init__(self):
        self.cols = {c: [] for c in COLUMNS + EXTRA_COLUMNS}

    def add(self, rec, beat, lead, point, stratum, ref, val, detected, bound=-1, **extra):
        for c, v in zip(COLUMNS, (rec, beat, lead, point, stratum, ref, val, detected, bound)):
            self.cols[c].append(v)
        for c, d in zip(EXTRA_COLUMNS, EXTRA_DEFAULTS):
            v = extra.get(c, d)
            self.cols[c].append(d if v is None else v)

    def extend(self, other):
        for c in COLUMNS + EXTRA_COLUMNS:
            self.cols[c] += other.cols[c]

    def arrays(self):
        a = {c: np.asarray(v, object if c in ("rec", "lead", "point", "stratum", "why") else float)
             for c, v in self.cols.items()}
        a["detected"] = a["detected"].astype(bool)
        a["err"] = a["val"] - a["ref"]
        return a


def _why(why, k):
    """The missing reason of point `k`: `why` is a reason for every point (str), {point: reason}, or None."""
    if isinstance(why, dict):
        return why.get(k, "")
    return why or ""


def score_beat(rows, rec, beat, lead, stratum, ref, pts, r_ref, r_m, fs, detected, mbeat=-1, why=None):
    """Rows of one reference beat in one lead (or 'global'): `ref` and `pts` are {point: samples} (pts {} when the
    beat was not detected), `r_ref` the reference R peak, `r_m` the method's R (or template center) for the bounds.
    For the archive only (never scored): `mbeat` the method's beat index, `why` the reason of a missing method value
    (a reason, or {point: reason}; ``beat_missed`` when the beat was not detected)."""
    ms = MS_PER_S / fs
    if not detected and why is None:
        why = "beat_missed"
    for k in FIDS:
        a, m = ref.get(k), pts.get(k)
        if not (_ok(a) or _ok(m)):
            continue
        bw = bound_window(pts, k, r_m, fs) if _ok(m) else None
        lo, hi = bw if bw else (None, None)
        rows.add(rec, beat, lead, k, stratum, (a - r_ref) * ms if _ok(a) else np.nan,
                 (m - r_ref) * ms if _ok(m) else np.nan, detected, on_bound(pts, k, r_m, fs) if _ok(m) else -1,
                 mbeat=mbeat, r_m=r_m if _ok(r_m) else np.nan,
                 bnd_lo=(lo - r_ref) * ms if _ok(lo) else np.nan, bnd_hi=(hi - r_ref) * ms if _ok(hi) else np.nan,
                 why="" if _ok(m) else _why(why, k) or "absent")
    for k, (u, v) in INTERVALS.items():
        a = (ref[v] - ref[u]) * ms if _ok(ref.get(u)) and _ok(ref.get(v)) else np.nan
        m = (pts[v] - pts[u]) * ms if _ok(pts.get(u)) and _ok(pts.get(v)) else np.nan
        if np.isfinite(a) or np.isfinite(m):
            miss = "" if np.isfinite(m) else (_why(why, u) if not _ok(pts.get(u)) else _why(why, v)) or "absent"
            rows.add(rec, beat, lead, k, stratum, a, m, detected, -1, mbeat=mbeat,
                     r_m=r_m if _ok(r_m) else np.nan, why=miss)


def beat_why(raw, j, mb, lead=None):
    """{point: missing reason} of method beat `j` (record order; `mb` = method_beats(raw)) of a raw output, from
    its point codes (raw.codes): its own points, or with `lead` the lead points of its window (the template's). A
    wave the fusion's outlier gate left out is 'gated'. None without codes (an external method's raw output)."""
    if j is None:
        return None
    r, _, _, win = mb
    w = raw["windows"][win[j]]
    cw = w.get("codes")
    if not cw:
        return None
    if lead is not None:
        c = cw.get("leads", {}).get(lead)
    else:
        k = w["r"].index(r[j])
        c = cw["beats"][k] if k < len(cw["beats"]) else None
    if not c:
        return None
    gated = {p.split("_")[0] for p in (w.get("fusion") or {}).get("gated_out", [])}
    return {k: ("gated" if k.split("_")[0] in gated and ch == "x" else CODE_REASON.get(ch, ""))
            for k, ch in zip(FIDS, c)}


def failure_reason(raw):
    """The missing reason of every point of a record whose raw output failed (the placeholder of a failed record
    carries 'failure': crashed or timed_out), else None."""
    return raw.get("failure") if isinstance(raw, dict) else None


def method_beats(raw):
    """(R peaks, beat points, dominant flags, window index) of every kept beat of a raw output, in record order."""
    r, pts, dom, win = [], [], [], []
    for i, w in enumerate(raw["windows"]):
        r += w["r"]
        pts += w["beats"]
        dom += w["dominant"]
        win += [i] * len(w["r"])
    o = np.argsort(r, kind="stable")
    return [r[i] for i in o], [pts[i] for i in o], [dom[i] for i in o], [win[i] for i in o]


def match_beats(ref_r, raw):
    """{reference index: method beat index} of the one-to-one beat matching (protocol beat_match_ms)."""
    r, _, _, _ = method_beats(raw)
    tol = config.protocol()["beat_match_ms"] * raw["fs"] / MS_PER_S
    pairs, missed, false = matching.match(ref_r, r, tol)
    matching.check_counts(len(ref_r), len(r), pairs, missed, false)
    return dict(pairs)


def qtdb_beat_types(rec, r, labels):
    """(type labels, sources) of the QTDB beats at samples `r` whose own labels are `labels`.

    The q1c and q2c labels are not beat types: the annotators of QTDB labeled most beats N whatever their type (in
    q1c, 126 paced, 29 paced-fusion, 35 fusion, 22 ventricular and 30 supraventricular beats of the source databases
    are N). A beat's
    type is therefore the label of the source database's beat (``QTDB_TYPE_ANNOTATOR``, .atr) matched to it one to
    one within beat_match_ms (config/protocol.json), as the beat labels of every other benchmark are. The 23 records
    without an .atr file (sel30-sel52, from the sudden-death records) have no other typed label, and there the
    beat's own label (N, V, Q or B) is its type. Source per beat: 'atr', or 'own' (the annotator's own label)."""
    if not data.has_ann("qtdb", rec, QTDB_TYPE_ANNOTATOR):
        return list(labels), ["own"] * len(labels)
    fs = data.header(data.record_path("qtdb", rec))[0]
    tol = config.protocol()["beat_match_ms"] * fs / MS_PER_S
    sa, ya = data.ann("qtdb", rec, QTDB_TYPE_ANNOTATOR)
    keep = [i for i, y in enumerate(ya) if y in BEAT_CODES]
    sa, ya = np.asarray(sa)[keep], [ya[i] for i in keep]
    pairs, _, _ = matching.match(r, sa, tol)
    m = dict(pairs)
    # A beat the source database does not label (none in QTDB 1.0.0) keeps its own label.
    return ([ya[m[i]] if i in m else lab for i, lab in enumerate(labels)],
            [QTDB_TYPE_ANNOTATOR if i in m else "own" for i in range(len(labels))])


def qtdb_reference(rec, annotator):
    """The annotated beats of QTDB annotator `annotator` (q1c or q2c): EVERY beat label (not only N), with its type
    (``qtdb_beat_types``) and AAMI EC57 class (stratum) and the boundaries around it: P '(' 'p' ')' before, QRS
    '(' label ')', T 't' ')' after (an optional T onset '(' before 't')."""
    samples, symbols = data.ann("qtdb", rec, annotator)
    idx = [i for i, s in enumerate(symbols) if s in BEAT_CODES]
    types, src = qtdb_beat_types(rec, [int(samples[i]) for i in idx], [symbols[i] for i in idx])
    kind = {i: (t, o) for i, t, o in zip(idx, types, src)}
    beats, n = [], len(symbols)
    for i, s in enumerate(symbols):
        if s not in BEAT_CODES:
            continue
        t, o = kind[i]
        b = {"r": int(samples[i]), "label": s, "type": t, "type_source": annotator if o == "own" else o,
             "stratum": data.AAMI.get(t, "other")}
        if i >= 1 and symbols[i - 1] == "(":
            b["qrs_onset"] = int(samples[i - 1])
        if i + 1 < n and symbols[i + 1] == ")":
            b["qrs_offset"] = int(samples[i + 1])
        j = i - 2
        if j >= 2 and symbols[j] == ")" and symbols[j - 1] == "p" and symbols[j - 2] == "(":
            b["p_onset"], b["p_peak"], b["p_offset"] = int(samples[j - 2]), int(samples[j - 1]), int(samples[j])
        k = i + 2
        if k < n and symbols[k] == "(" and k + 2 < n and symbols[k + 1] == "t":
            k += 1
        if k < n and symbols[k] == "t":
            b["t_peak"] = int(samples[k])
            if k + 1 < n and symbols[k + 1] == ")":
                b["t_offset"] = int(samples[k + 1])
        beats.append(b)
    return beats


def qtdb_rows(raw, rec, annotator="q1c"):
    """Rows of a method's raw output on QTDB record `rec` against `annotator`'s beats (global points, two-lead)."""
    rows = Rows()
    ref = qtdb_reference(rec, annotator)
    fs = raw["fs"]
    m = match_beats([b["r"] for b in ref], raw)
    mb = method_beats(raw)
    r, pts, _, _ = mb
    fail = failure_reason(raw)
    for i, b in enumerate(ref):
        j = m.get(i)
        score_beat(rows, rec, b["r"], "global", b["stratum"], b, pts[j] if j is not None else {}, b["r"],
                   r[j] if j is not None else None, fs, j is not None, -1 if j is None else j,
                   fail or beat_why(raw, j, mb))
    return rows


def qtdb_interobserver(rec):
    """Rows of the second cardiologist (q2c) against the first (q1c) on the q1c beats (keys of q1c beats), and the
    count of q2c beats without a q1c beat."""
    rows = Rows()
    if not (data.has_ann("qtdb", rec, "q1c") and data.has_ann("qtdb", rec, "q2c")):
        return rows, 0
    fs = data.header(data.record_path("qtdb", rec))[0]
    b1, b2 = qtdb_reference(rec, "q1c"), qtdb_reference(rec, "q2c")
    pairs, _, false = matching.match([b["r"] for b in b1], [b["r"] for b in b2], QTDB_PAIR_MS * fs / MS_PER_S)
    m = dict(pairs)
    for i, b in enumerate(b1):
        j = m.get(i)
        if j is None:
            continue
        score_beat(rows, rec, b["r"], "global", b["stratum"], b, b2[j], b["r"], None, fs, True)
    return rows, len(false)


def _ludb_waves(rec):
    """{lead: {'p'|'N'|'t': [(onset, peak, end), ...]}} of the cardiologists' marks of LUDB record `rec`."""
    out = {}
    for ld in LUDB_LEADS:
        s, y = data.ann("ludb", rec, ld)
        out[ld] = {w: [(int(s[i - 1]), int(s[i]), int(s[i + 1])) for i in range(1, len(y) - 1)
                       if y[i] == w and y[i - 1] == "(" and y[i + 1] == ")"] for w in ("p", "N", "t")}
    return out


def ludb_reference(rec, fs=500.0):
    """The LUDB reference beats of record `rec`, from the marks alone: the QRS marks of all 12 leads grouped by
    overlap (a mark whose onset lies before the latest end of the current group joins it; one beat's QRS complexes
    overlap in time across leads). Per beat: its id (the median QRS
    peak, samples), 'lead' {lead name: the lead's own points} for every lead that marks the QRS, and 'across' (the
    earliest onset and latest end over those leads, the median peaks) with 'spread' {point: extreme - median over
    the marking leads (ms)}, the across-lead floor on exactly these beats."""
    W = _ludb_waves(rec)
    marks = sorted((on, pk, off, ld) for ld in LUDB_LEADS for (on, pk, off) in W[ld]["N"])
    # group by overlap, not by peak distance: the leads of one wide or notched QRS put their peaks on different waves
    clusters, end = [], -1
    for on, pk, off, ld in marks:
        if clusters and on <= end:
            clusters[-1].append((pk, on, off, ld))
            end = max(end, off)
        else:
            clusters.append([(pk, on, off, ld)])
            end = off
    beats = []
    ms = MS_PER_S / fs
    for c in clusters:
        lead = {}
        for pk, on, off, ld in c:
            nm = LUDB_NAMES[LUDB_LEADS.index(ld)]
            if nm in lead:      # two marks of one lead in one group: keep the first (stated in the report)
                continue
            p = {"qrs_onset": on, "qrs_offset": off, "r": pk}
            pw = [w for w in W[ld]["p"] if on - LUDB_P_SEARCH_S * fs <= w[1] < on]
            if pw:
                p["p_onset"], p["p_peak"], p["p_offset"] = pw[-1]
            tw = [w for w in W[ld]["t"] if off < w[1] <= off + LUDB_T_SEARCH_S * fs]
            if tw:
                p["t_peak"], p["t_offset"] = tw[0][1], tw[0][2]
            lead[nm] = p
        across, spread = {}, {}
        for k in FIDS:
            v = [p[k] for p in lead.values() if k in p]
            if not v:
                continue
            ext = min(v) if k.endswith("onset") else max(v) if k.endswith("offset") else int(np.median(v))
            across[k] = ext
            spread[k] = (ext - float(np.median(v))) * ms
        beats.append({"id": int(np.median([m[0] for m in c])), "lead": lead, "across": across, "spread": spread,
                      "n_leads": len(lead)})
    return beats


#: ms: the T-peak grouping of the guarded across-lead reference of ``ludb_t_end_guard`` (the rule of the ecg-diagnosis
#: development study, tools/physionet_check.py LUDB_T_GROUP_S: T marks peaking within this of the earliest T peak
#: of the beat are one T wave); a sensitivity of the reference only, never scored
LUDB_T_GROUP_MS = 80.0


def ludb_t_end_guard(recs, fs=500.0, group_ms=LUDB_T_GROUP_MS):
    """How far an outlier rule moves the across-lead reference T end of the LUDB records `recs`: per reference beat
    with a T mark, the latest T end over the leads whose T peak lies within `group_ms` (ms) of the beat's earliest
    lead T peak, minus the latest T end over all marking leads (the reference this benchmark scores against), and
    the median lead T end minus the same. Returns {"beats", "moved" (beats whose reference the rule moves),
    "guard_ms" (mean of the first difference, ms; negative: earlier), "median_ms" (mean of the second, ms)}; from
    the cardiologists' marks alone (no method)."""
    ms = MS_PER_S / fs
    guard, med = [], []
    for rec in recs:
        for b in ludb_reference(str(rec), fs):
            leads = [p for p in b["lead"].values() if "t_offset" in p]
            if not leads:
                continue
            ends = np.asarray([p["t_offset"] for p in leads], float)
            peaks = np.asarray([p["t_peak"] for p in leads], float)
            keep = (peaks - peaks.min()) * ms <= group_ms
            guard.append((ends[keep].max() - ends.max()) * ms)
            med.append((np.median(ends) - ends.max()) * ms)
    n = len(guard)
    return {"beats": n, "moved": int(np.count_nonzero(guard)), "guard_ms": float(np.mean(guard)) if n else math.nan,
            "median_ms": float(np.mean(med)) if n else math.nan}


def ludb_rows(raw, rec):
    """(across rows, lead rows) of a method's raw output on LUDB record `rec`. Across: the method's global beat
    points against the across-lead reference. Lead by lead: each lead's template point shifted to the beat by the
    beat's QRS-onset shift (dominant beats only: the method gives no lead points for other beats, which are misses)
    against the lead's own marks; when the window holds the method's own per-beat lead points (``beat_leads``, the
    external delineators of benchmarks/common/external), the k-th kept beat of the window is scored with
    ``beat_leads[k]`` (record samples) instead, every matched beat, dominant or not. Both on the same reference
    beats."""
    across, lead = Rows(), Rows()
    fs = raw["fs"]
    ref = ludb_reference(rec, fs)
    m = match_beats([b["id"] for b in ref], raw)
    mb = method_beats(raw)
    r, pts, dom, win = mb
    fail = failure_reason(raw)
    for i, b in enumerate(ref):
        j = m.get(i)
        det = j is not None
        jj = -1 if j is None else j
        score_beat(across, rec, b["id"], "global", "", b["across"], pts[j] if det else {}, b["id"],
                   r[j] if det else None, fs, det, jj, fail or beat_why(raw, j, mb))
        w = raw["windows"][win[j]] if det else None
        if det and w.get("beat_leads") is not None:
            # The method's own lead points of this beat (the k-th kept beat of its window), R for the bounds.
            bl = w["beat_leads"][w["r"].index(r[j])]
            for nm, a in b["lead"].items():
                lp = bl.get(nm) or {}
                score_beat(lead, rec, b["id"], nm, "", a, {k: v for k, v in lp.items() if _ok(v)}, a["r"], r[j], fs,
                           det, jj)
            continue
        gq = w["global"].get("qrs_onset") if det else None
        bq = pts[j].get("qrs_onset") if det else None
        ok = det and dom[j] and _ok(gq) and _ok(bq)
        sh = bq - gq if ok else 0
        for nm, a in b["lead"].items():
            lp = w["lead_points"].get(nm, {}) if ok else {}
            shifted = {k: (v + sh if _ok(v) else None) for k, v in lp.items()}
            center = w["avg_center"] + sh if ok and _ok(w["avg_center"]) else None
            why = fail if fail else None if not det else beat_why(raw, j, mb, nm) if ok else (
                "not_searched" if not dom[j] else "not_delineated")
            score_beat(lead, rec, b["id"], nm, "", a, shifted, a["r"], center, fs, det, jj, why)
    return across, lead


def ludb_spread_rows(rec, fs=500.0):
    """Rows of the across-lead floor: per reference beat and point, the extreme minus the median over the marking
    leads (as 'val', with 'ref' 0), on the reference beats the benchmarks score."""
    rows = Rows()
    for b in ludb_reference(rec, fs):
        for k, v in b["spread"].items():
            rows.add(rec, b["id"], "global", k, "", 0.0, v, True, -1)
    return rows


_SL = {}


@archive.taped("scoring.sl_table")
def sl_table():
    """{ecg_id: {interval: ms or None}} of the 12SL global intervals of PTB-XL+ (a 0 is 'not measured')."""
    if "t" not in _SL:
        import csv
        tab = {}
        with open(data.db_dir("ptbxl_plus") / "features" / "12sl_features.csv", newline="", encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                vals = {}
                for k, c in SL_COLUMNS.items():
                    try:
                        v = float(row.get(c, ""))
                    except (TypeError, ValueError):
                        v = None
                    vals[k] = v if v is not None and np.isfinite(v) and v != 0 else None
                tab[int(float(row["ecg_id"]))] = vals
        _SL["t"] = tab
    return _SL["t"]


@archive.taped("scoring.unig_table")
def unig_table():
    """{ecg_id: {interval or point: ms or None}} of Uni-G's global intervals and points of PTB-XL+ (the points in
    ms on Uni-G's median beat); a 0 or an empty cell is 'not measured', and the P values where Uni-G found no P
    wave (config/protocol.json, commercial_references.unig.p_found 0) are None."""
    if "u" not in _SL:
        import csv
        tab = {}
        cols = {**SL_COLUMNS, **REF_POINT_COLUMNS}
        spec = config.protocol()["commercial_references"]["unig"]
        with open(data.db_dir("ptbxl_plus") / "features" / spec["features"], newline="", encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                vals = {k: _num(row.get(c)) for k, c in cols.items()}
                if _num(row.get(spec["p_found"])) is None:
                    vals.update(dict.fromkeys(P_KEYS))
                tab[int(float(row["ecg_id"]))] = vals
        _SL["u"] = tab
    return _SL["u"]


@archive.taped("scoring.sl_points")
def sl_points():
    """{ecg_id: {point: ms or None}} of 12SL's global points (ms on 12SL's median beat; a 0 is 'not measured')."""
    if "p" not in _SL:
        import csv
        tab = {}
        with open(data.db_dir("ptbxl_plus") / "features" / "12sl_features.csv", newline="", encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                tab[int(float(row["ecg_id"]))] = {k: _num(row.get(c)) for k, c in REF_POINT_COLUMNS.items()}
        _SL["p"] = tab
    return _SL["p"]


def _num(v):
    """A finite non-zero float, or None (empty, NaN or 0: 'not measured')."""
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    return v if np.isfinite(v) and v != 0 else None


def ptbxl_rows(raw, eid, failed=False, ref_table=None):
    """Rows of one PTB-XL record: the method's global intervals against the reference's (12SL's by default;
    `ref_table` another {ecg_id: {interval: ms}}, e.g. unig_table()) (beat id 0, lead 'global'); a record whose
    delineation failed, or an interval the method does not give, is a miss."""
    rows = Rows()
    ref = (sl_table() if ref_table is None else ref_table).get(int(eid), {})
    g = {} if failed else raw["windows"][0]["global"]
    gc = {} if failed else dict(zip(FIDS, (raw["windows"][0].get("codes") or {}).get("global", "")))
    ms = MS_PER_S / (500.0 if failed else raw["fs"])
    for k, (u, v) in INTERVALS.items():
        a = ref.get(k)
        val = (g[v] - g[u]) * ms if _ok(g.get(u)) and _ok(g.get(v)) else np.nan
        if a is None and not np.isfinite(val):
            continue
        miss = u if not _ok(g.get(u)) else v
        why = "" if np.isfinite(val) else (failed if isinstance(failed, str) else "crashed") if failed else (
            CODE_REASON.get(gc.get(miss), "absent"))
        rows.add(str(eid), 0, "global", k, "", a if a is not None else np.nan, val, not failed, -1, mbeat=0, why=why)
    return rows


def ptbxl_point_rows(raw, eid, ref_pts, r_ref_ms, failed=False):
    """Rows of the global points of one PTB-XL record against a commercial reference's points put on the method's
    axis: `ref_pts` {point: ms on the reference's median beat}, `r_ref_ms` the position of OSET's R peak on that
    beat (ms; the median-beat alignment, export.median_alignment). ref = reference point - r_ref_ms, val = the
    method's global point - its R (ms); every method's global points are R-relative (the average beat's center is
    the pipeline's R peak). No alignment (None): no rows."""
    rows = Rows()
    if r_ref_ms is None:
        return rows
    g = {} if failed else raw["windows"][0]["global"]
    gc = {} if failed else dict(zip(FIDS, (raw["windows"][0].get("codes") or {}).get("global", "")))
    c = None if failed else raw["windows"][0].get("avg_center")
    ms = MS_PER_S / (500.0 if failed else raw["fs"])
    for k in REF_POINT_COLUMNS:
        a = ref_pts.get(k)
        val = (g[k] - c) * ms if c is not None and _ok(g.get(k)) else np.nan
        if a is None and not np.isfinite(val):
            continue
        why = "" if np.isfinite(val) else (failed if isinstance(failed, str) else "crashed") if failed else (
            CODE_REASON.get(gc.get(k), "absent"))
        rows.add(str(eid), 0, "global", k, "", a - r_ref_ms if a is not None else np.nan, val, not failed, -1,
                 mbeat=0, why=why)
    return rows


def ptbxl_bounds(raw):
    """{point: 1 / 0} of the global points of a PTB-XL raw output on a search bound (the diagnostic of the points
    behind the intervals)."""
    g = raw["windows"][0]["global"]
    return {k: on_bound(g, k, raw["windows"][0]["avg_center"], raw["fs"]) for k in FIDS if _ok(g.get(k))}


def ptbxl_ids(name, which):
    """The PTB-XL ids of list `which` of split `name`."""
    return [int(r) for r in config.split(name)["lists"][which]]


def load_json(path):
    return json.loads(path.read_text())


def pwave_rows(raw, rec, db):
    """Rows of the P waves of record `rec` of `db` (butpdb or pwave) against the cardiologists' P-peak marks (every
    atrial event, conducted or not). The method's P waves are its beats' P peaks; marks and P peaks are matched one to
    one within pwave_match_ms. A matched mark gives ref = mark - R and val = P peak - R (ms, R the method beat's R
    peak); an unmatched mark is a miss (val NaN); an unmatched P peak is a false detection (ref NaN), keyed by its
    own sample."""
    rows = Rows()
    fs = raw["fs"]
    marks = np.asarray(data.ann(db, rec, "pwave")[0], int)
    r, pts, _, _ = method_beats(raw) if raw.get("windows") else ([], [], [], [])
    pk = [(p["p_peak"], rr) for p, rr in zip(pts, r) if _ok(p.get("p_peak"))]
    tol = config.protocol()["pwave_match_ms"] * fs / MS_PER_S
    pairs, missed, false = matching.match(marks, [p for p, _ in pk], tol)
    matching.check_counts(len(marks), len(pk), pairs, missed, false)
    ms = MS_PER_S / fs
    for i, j in pairs:
        p, rr = pk[j]
        rows.add(rec, int(marks[i]), "global", "p_peak", "", (marks[i] - rr) * ms, (p - rr) * ms, True, -1, mbeat=j,
                 r_m=rr)
    fail = failure_reason(raw)
    for i in missed:
        rows.add(rec, int(marks[i]), "global", "p_peak", "", 0.0, np.nan, True, -1, why=fail or "not_found")
    for j in false:
        rows.add(rec, -int(pk[j][0]), "global", "p_peak", "", np.nan, 0.0, True, -1, mbeat=j, r_m=pk[j][1],
                 why="no_reference")
    return rows
