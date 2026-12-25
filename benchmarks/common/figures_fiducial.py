"""Figures and tables of the fiducial-point pages (ecg-fiducial-points/), from one run (benchmarks.common.pagedata).

Statistics: the mean and SD of the error (method − reference) are the primary pair; the robust bias and SD (median of
the record medians, 1.4826 MAD), the RMS (over beats, and of the record medians) and the MAE (for comparison with the
literature) stand beside them. Every figure and caption is computed from the run's scores, per-record and per-beat
tables and its post-hoc analyses; an item the run lacks raises pagedata.NotAvailable (the page writes its note).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""
import math
from pathlib import Path

import matplotlib.patches
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from matplotlib.lines import Line2D

from benchmarks.common import pagedata as D
from benchmarks.common import pagestyle as S

M = S.DELIN
REF = "per_beat_median"
POINTS5 = ["qrs_onset", "qrs_offset", "t_offset", "p_onset", "p_offset"]
MASTER = POINTS5 + ["QRSdur", "QT"]
ALL9 = MASTER + ["PR", "Pdur"]
SHORT = {"qrs_onset": "QRS on", "qrs_offset": "QRS end", "t_offset": "T end", "p_onset": "P on", "p_offset": "P end",
         "QRSdur": "QRS dur", "QT": "QT", "PR": "PR", "Pdur": "P dur", "p_peak": "P peak", "t_peak": "T peak"}
PAGE_METHODS = [k for k in M if k != "ecgkit_wavedet_baseline"]
DBS = ("ludb", "qtdb", "ptbxl")  # human annotations first, then GE 12SL
#: the run's tables (bind): {db: Rows {(method, point): row}}, the QTDB inter-observer SDs, the shipped calibrations
SCORES = {}
IOBS = D.Rows(what="QTDB q2c − q1c")
HASH, COMMIT = D.Rows(what="shipped calibration"), ""
USE = {"ludb": "val. (seen)", "ludb_lead": "val. (seen)", "qtdb": "val. (seen)", "ptbxl": "val. (not used for calibration)",
       "crossfit": "cross-fitted"}

WAVEDET_SENTENCE = ("OSET wavedet is a reimplementation for OSET inspired by the ecg-kit code and the authors' "
                    "published papers; it is not a standard or reference implementation of wavedet.")


def block(db):
    """{(method, point): row} of a database block; the LUDB block carries the cross-fitted fusion row."""
    out = dict(SCORES[db])
    if db == "ludb":
        for (m, p), r in SCORES["crossfit"].items():
            if m == "bayes_cardiologists_crossfit":
                out[(m, p)] = r
    return out


def methods_in(rows, keys=PAGE_METHODS):
    have = {m for m, _ in rows}
    return [M[k] for k in keys if k in have]


def ref_row(db, method, point):
    """The reference row a method is compared with: the cross-fitted fusion's is the per-beat median on its 200."""
    src = SCORES["crossfit"] if method == "bayes_cardiologists_crossfit" else SCORES[db]
    return src.get((REF, point))


def use_of(db, key):
    return USE["crossfit"] if key == "bayes_cardiologists_crossfit" else USE[db]


def cal_tag(key):
    if key == "bayes" and "12sl" in HASH:
        return f" (cal. {HASH['12sl'][0][:8]})"
    if key == "bayes_refit_v2":
        return " (cal. refit)"
    if key == "bayes_cardiologists_crossfit":
        return " (cal. per fold)"
    return ""


#: the paired columns of a scores.csv row (difference, low, high): method − its reference row
PAIR_COLS = (("d_rms_vs_default", "d_rms_low", "d_rms_high"), ("d_sd", "d_sd_low", "d_sd_high"),
             ("d_rbias", "d_rbias_low", "d_rbias_high"), ("d_rsd", "d_rsd_low", "d_rsd_high"))


def row_ref(r):
    """The reference row a scores.csv row was compared with (its reference_row column; reference_method in a run
    that predates the column)."""
    v = (r or {}).get("reference_row")
    return v if isinstance(v, str) and v else REF


def ref_key(db, p=None):
    """The reference row of the paired columns of database block `db` (at point `p`, else the most common over
    the points): config/protocol.json reference_method_by_scenario for PTB-XL, read from the rows."""
    refs = [row_ref(r) for (_k, pp), r in (SCORES.get(db) or {}).items() if p is None or pp == p]
    return max(set(refs), key=refs.count) if refs else REF


def short(key):
    """The short display name of a method key (the Uni-G fusion included)."""
    return FUSION_UNIG.short if key == "bayes_unig" else M[key].short


def vs(db, k, p, against=REF):
    """The row of method `k` at point `p` of block `db` with its paired columns as k − `against`: the suite's own
    comparison (k's row when its reference row is `against`, or `against`'s row compared with k, the signs reversed
    and the interval swapped; the Holm p is that of the stored comparison). NotAvailable otherwise."""
    rows = SCORES[db]
    rk, ra = rows.get((k, p)), rows.get((against, p))
    if rk is not None and row_ref(rk) == against:
        return rk
    if rk is not None and ra is not None and row_ref(ra) == k:
        out = dict(rk)
        for d, lo, hi in PAIR_COLS:
            out[d], out[lo], out[hi] = -ra[d], -ra[hi], -ra[lo]
        for c in ("p", "p_holm", "d_rms_p", "d_rms_p_holm", "d_sd_p", "d_sd_p_holm", "d_rbias_p", "d_rbias_p_holm",
                  "d_rsd_p", "d_rsd_p_holm"):
            if c in ra:
                out[c] = ra[c]
        out["reference_row"] = against
        return out
    raise D.NotAvailable(f"{D.FP_DB[db]['label']}: no paired comparison of {k} with {against} at {p}")


def vs_any(db, k, p):
    """(row, against): `k` − OSET per-beat median where the suite compared them (``vs``), else `k` − its own
    reference row."""
    try:
        return vs(db, k, p), REF
    except D.NotAvailable:
        r = SCORES[db][(k, p)]
        return r, row_ref(r)


def name_of(key, crossfit_mark=True, db=None):
    m = M[key]
    return (m.short + (" (ref.)" if key == (ref_key(db) if db else REF) else "") + (" †" if crossfit_mark and key.endswith("crossfit") else "")
            + cal_tag(key))


def f1(v, d=1, sign=False):
    if not D.finite(v):
        return "–"
    return f"{v:+.{d}f}" if sign else f"{v:.{d}f}"


def bold(text, flag):
    return f"**{text}**" if flag and text != "–" else text


def lt(r, key):
    return D.finite(r.get(key, math.nan)) and r[key] < 0


def gain(r, d, hi):
    """The bold rule: the paired 95 % CI lies below 0; for the ΔRMS (the only Δ with a stored Holm p) also the
    Holm-adjusted p < 0.05 within the table. No minimal difference: the reader judges relevance."""
    if not lt(r, hi):
        return False
    if d == "d_rms_vs_default" and D.finite(r.get("p_holm", math.nan)):
        return r["p_holm"] < 0.05
    return True


def holm_family(db):
    """The number of paired ΔRMS tests in a database's table (the Holm family)."""
    return sum(1 for r in SCORES[db].values() if D.finite(r.get("p_holm", math.nan)))


def fdb(db):
    return "ludb" if db in ("crossfit", "ludb_lead") else db


def rms_gain(r, db=None, p=None):
    return gain(r, "d_rms_vs_default", "d_rms_high")


def se_gain(r):
    return D.finite(r.get("d_se_cse_low", math.nan)) and r["d_se_cse_low"] > 0


QTDB_NO_CAL = ("not available: no human-annotation calibration for 2-lead records (the one distributed with OSET is 12-lead, "
               f"{D.calibration('cardiologists')['fs_hz']:g} Hz)")
PBM200 = "OSET per-beat median, the cross-fitted records (ref. of †)"
# the convention of each comparison: L a lead's mark, X the earliest onset / latest end across leads, G a method's
# global (multilead) point
CONV = {"ludb": "G against the X of the human annotations", "crossfit": "G against the X of the human annotations",
        "ludb_lead": "L against the L of the human annotations", "qtdb": "G against q1c's one mark per beat",
        "ptbxl": "G against 12SL G (12SL's global intervals on its median beat)"}
ABBR = {"wavedet": "WD", "lsim": "LS", "per_beat_median": "PBM", "average": "AVG", "bayes": "F12",
        "bayes_refit_v2": "F12r", "bayes_cardiologists_crossfit": "FC†", "ecgkit_wavedet": "EK",
        "ecgkit_wavedet_baseline": "EKb", "ecgdeli": "ED", "neurokit_dwt": "Nd", "neurokit_cwt": "Nc",
        "neurokit_peak": "Np"}
HEADLINE = ["per_beat_median", "bayes", "ecgkit_wavedet"]


def found(r):
    if not (D.finite(r.get("tp", math.nan)) and D.finite(r.get("reference_points", math.nan))):
        return math.nan
    return 100 * r["tp"] / r["reference_points"] if r["reference_points"] else math.nan


def floor_text(db, p):
    """The q2c−q1c SD of a QTDB measure (context, not a threshold)."""
    if db == "qtdb" and p in IOBS:
        return f"{IOBS[p][0]:.1f} ({IOBS[p][3]} records / {IOBS[p][2]} pairs)"
    return "–"


# ----------------------------------------------------------------------------------------------------- tables
def _cell(r, db, p, n_row=None):
    """mean ± SD · robust bias / robust SD · RMS (ms), bold by the bold rule; n when it differs from the row's."""
    if r is None or not D.finite(r.get("err_mean", math.nan)):
        return "–"
    nr = r.get("err_records", math.nan)
    tail = f"<br>n {int(nr)}" if n_row and D.finite(nr) and str(int(nr)) != n_row else ""
    sd = bold(f1(r["err_sd"]), gain(r, "d_sd", "d_sd_high"))
    rsd = bold(f1(r["err_robust_sd"]), gain(r, "d_rsd", "d_rsd_high"))
    rms = bold(f1(r["err_rms"]), gain(r, "d_rms_vs_default", "d_rms_high"))
    return f"{f1(r['err_mean'], 1, True)} ± {sd}<br>{f1(r['err_robust_bias'], 1, True)} / {rsd}<br>{rms}{tail}"


def n_records(rows, key):
    ns = [r["err_records"] for (k, _), r in rows.items() if k == key and D.finite(r.get("err_records", math.nan))]
    return f"{int(max(ns))}" if ns else "–"


def table_main(db):
    """Table 1 of one database: every method, every measure; three statistics per cell; n records per row."""
    spec = D.FP_DB[db]
    rows = block(db)
    measures = [p for p in (ALL9 if db == "ptbxl" else MASTER) if any(pp == p for _, pp in rows)]
    if not measures:
        raise D.NotAvailable(f"{spec['label']}: no method scored")
    level = "over records" if db == "ptbxl" else "over beats"
    head = ["Method", "Data use", "n (records; a cell gives its own n where it differs)"] + [f"{SHORT[p]} ({CONV[db][0]})" for p in measures]
    lines = [(f"**{spec['label']} — {CONV[db]}.** Each cell: mean ± SD ({level}) · robust bias / robust SD (over "
             f"record medians) · RMS ({level}), ms."), "",
             "| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for m in methods_in(rows):
        n = n_records(SCORES["crossfit"] if m.key.endswith("crossfit") else rows, m.key)
        lines.append(f"| {name_of(m.key, db=db)} | {use_of(db, m.key)} | {n} | "
                     + " | ".join(_cell(rows.get((m.key, p)), db, p, n) for p in measures) + " |")
        if m.key.endswith("crossfit"):
            cf = SCORES["crossfit"]
            lines.append(f"| {PBM200} | {USE['crossfit']} | {n_records(cf, REF)} | "
                         + " | ".join(_cell(cf.get((REF, p)), db, p, n_records(cf, REF)) for p in measures) + " |")
    if db == "qtdb":
        lines.append(f"| OSET fusion (human annotations) | – | – | {QTDB_NO_CAL} |" + " |" * (len(measures) - 1))
    if db == "qtdb":
        lines.append("| *q2c−q1c SD (ms), context* | | | " + " | ".join(floor_text(db, p) for p in measures) + " |")
    return "\n".join(lines)


def table_mean_sd():
    return "\n\n".join(table_main(db) for db in DBS)


def table_se_found():
    """Se within the CSE tolerance (%) / found rate (%) of the five points, with the reference marks n per cell and
    the records per row (100 LUDB records, or the 200 cross-fitted ones); PTB-XL has no CSE tolerance."""
    head = ["Method", "Data use", "Records"] + [f"{SHORT[p]}" for p in POINTS5]
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]

    def cell(r):
        if r is None or not D.finite(r.get("se_cse", math.nan)):
            return "–"
        n = int(r["reference_points"]) if D.finite(r.get("reference_points", math.nan)) else "–"
        return bold(f1(100 * r["se_cse"], 0), se_gain(r)) + f" / {f1(found(r), 0)} (n {n})"

    for db in ("ludb", "qtdb"):
        spec = D.FP_DB[db]
        rows = block(db)
        tol = " · ".join(f"{SHORT[p]} ±{rows[(REF, p)]['cse_tolerance_ms']:g}" for p in POINTS5)
        lines.append(f"| *{spec['label']} — {CONV[db]}; CSE tolerance (ms): {tol}* | | |" + " |" * 5)
        for m in methods_in(rows):
            cf = m.key.endswith("crossfit")
            src = SCORES["crossfit"] if cf else rows
            lines.append(f"| {name_of(m.key)} | {use_of(db, m.key)} | {n_records(src, m.key)} | "
                         + " | ".join(cell(rows.get((m.key, p))) for p in POINTS5) + " |")
            if cf:
                c = SCORES["crossfit"]
                lines.append(f"| {PBM200} | {USE['crossfit']} | {n_records(c, REF)} | "
                             + " | ".join(cell(c.get((REF, p))) for p in POINTS5) + " |")
        if db == "qtdb":
            lines.append(f"| OSET fusion (human annotations) | – | – | {QTDB_NO_CAL} |" + " |" * 4)
    return "\n".join(lines)


def table_within_between(db):
    """SD over beats, within-record SD and between-record SD (the run's spread analysis) of the headline methods."""
    rows = block(db)
    keys = [k for k in ("bayes_cardiologists_crossfit", REF, "bayes", "wavedet", "ecgkit_wavedet") if
            any((k, p) in rows for p in STORY_PLANE)]
    head = ["Method", "Records"] + [SHORT[p] for p in STORY_PLANE]
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for k in keys:
        src = SCORES["crossfit"] if k.endswith("crossfit") else rows
        cells = []
        for p in STORY_PLANE:
            r = src.get((k, p))
            if r is None or not D.finite(r.get("err_sd", math.nan)):
                cells.append("–")
                continue
            w = r.get("err_mean_within_sd", math.nan)
            b = spread_row(db, k, p).get("between_sd", math.nan)
            cells.append(f"{f1(r['err_sd'])} / {f1(w) if D.finite(w) else '–'} / {f1(b)}")
        lines.append(f"| {name_of(k)} | {n_records(src, k)} | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def table_detail(db, p):
    """Table 3: every statistic of one measure on one database (the leaderboard layout)."""
    rows = block(db)
    return detail_rows(db, p, rows, [k for k in M if (k, p) in rows and (k in PAGE_METHODS or db != "ludb")])


DETAIL_HEAD = ("| Method | Data use | Found (%) | Se within CSE (%) [95 % CI] | Mean (ms) [95 % CI] | SD (ms) [95 % CI] | "
               "Within-record SD (ms) [95 % CI] | Between-record SD (ms) [95 % CI] | Robust bias (ms) [95 % CI] | "
               "Robust SD (ms) [95 % CI] | RMS over beats (ms) [95 % CI] | RMS of record medians (ms) | MAE (ms) [95 % CI] | "
               "ΔRMS over beats vs ref. (ms) [95 % CI] | On a search bound (%) | n |")


def detail_rows(db, p, rows, keys):
    out = [DETAIL_HEAD, "|" + "---|" * 16]
    done = []
    for k in keys:
        r = rows[(k, p)]
        same = next((j for j in done if D.same_outputs(rows[(j, p)], r)), None)
        if same is not None:
            out.append(f"| {name_of(k)} | {use_of(db, k)} | identical outputs to {M[same].short} (merged) |"
                       + " |" * 13)
            continue
        done.append(k)
        if not D.finite(r["err_mean"]):
            out.append(f"| {name_of(k)} | {use_of(db, k)} | not scored |" + " |" * 13)
            continue
        be, bs = rms_gain(r, db, p), se_gain(r)
        se = ("–" if D.FP_INTERVAL[p] or not D.finite(r.get("se_cse", math.nan)) else
              bold(f1(100 * r["se_cse"]), bs) + f" [{f1(100 * r['se_cse_low'])}, {f1(100 * r['se_cse_high'])}]")
        dd = ("reference row" if k == row_ref(r) or k == ref_key(db, p) else bold(f1(r["d_rms_vs_default"], 1, True), be)
              + f" [{f1(r['d_rms_low'], 1, True)}, {f1(r['d_rms_high'], 1, True)}]")
        ob = r.get("on_bound_share", math.nan)
        ob = f1(100 * ob, 2) if D.finite(ob) else "–"
        ci = lambda a, lo, hi, s=False, r=r: f"{f1(r[a], 1, s)} [{f1(r[lo], 1, s)}, {f1(r[hi], 1, s)}]"
        within = ci("err_mean_within_sd", "ci_mean_within_sd_low", "ci_mean_within_sd_high") \
            if D.finite(r.get("err_mean_within_sd", math.nan)) else "– (one value per record)"
        out.append(
            f"| {name_of(k)} | {use_of(db, k)} | {f1(found(r))} | {se} | "
            f"{ci('err_mean', 'ci_mean_low', 'ci_mean_high', True)} | "
            + bold(f1(r["err_sd"]), gain(r, "d_sd", "d_sd_high"))
            + f" [{f1(r['ci_sd_low'])}, {f1(r['ci_sd_high'])}] | "
            f"{within} | {between_cell(db, k, p)} | "
            f"{ci('err_robust_bias', 'ci_robust_bias_low', 'ci_robust_bias_high', True)} | "
            f"{ci('err_robust_sd', 'ci_robust_sd_low', 'ci_robust_sd_high')} | {ci('err_rms', 'ci_rms_low', 'ci_rms_high')} | "
            f"{f1(r['err_rms_rec_median'])} | {ci('err_mae', 'ci_mae_low', 'ci_mae_high')} | {dd} | {ob} | "
            f"{int(r['err_n']) if D.finite(r['err_n']) else '–'} |")
    return "\n".join(out)


SPREAD_SCENARIO = {"ludb": "ludb", "ludb_lead": "ludb_lead", "crossfit": "crossfit", "qtdb": None, "ptbxl": "ptbxl",
                   "unig": "unig"}


def spread_row(db, k, p):
    """The run's spread analysis of method k, point p (archive_analyses, spread): between- and within-record SD and
    the repeated-measures limits of agreement; {} when the run has none."""
    src = "crossfit" if k == "bayes_cardiologists_crossfit" else SPREAD_SCENARIO.get(db)
    if src is None:
        return {}
    sid = D.scenario_id(src)
    return next((r for r in D.analyses_table("spread") if r["scenario_id"] == sid and r["method"] == k
                 and r["fiducial"] == p), {})


def between_cell(db, k, p):
    r = spread_row(db, k, p)
    b = r.get("between_sd", math.nan)
    if not D.finite(b):
        return "–"
    return f"{f1(b)} [{f1(r.get('between_sd_low', math.nan))}, {f1(r.get('between_sd_high', math.nan))}]"


FATTAHI_2022 = ("D. Fattahi and R. Sameni, \"Cramér-Rao Lower Bounds of Model-Based Electrocardiogram Parameter "
                "Estimation\", IEEE Trans. Signal Process., vol. 70, pp. 3181–3192, 2022, "
                "[doi:10.1109/TSP.2022.3182113](https://doi.org/10.1109/TSP.2022.3182113)")
FATTAHI_CITE = "[Fattahi & Sameni 2022](https://doi.org/10.1109/TSP.2022.3182113)"
QTDB_LITERATURE = ("*Literature context, not a comparison:* published delineators on QTDB report error SDs of 4.3–9.2 ms "
                   "for the QRS (Q) onset and 15–30.3 ms for the T end, as compiled in " + FATTAHI_CITE + " (including "
                   "Martínez et al. 2004). Their protocols differ from this one (two leads at 250 Hz, but other "
                   "annotation subsets, lead choices and matching rules), so the numbers frame ours, they do not rank "
                   "them.")


def leaderboard_tables():
    out = []
    for db in ("ludb", "crossfit", "ludb_lead", "qtdb", "ptbxl"):
        spec = D.FP_DB[db]
        rows = SCORES[db]
        note = ""
        if db == "ludb_lead":
            note = (" Lead by lead, the fusion keeps every lead point of the per-beat median by design (only the global "
                    "points are fused), so its rows repeat the per-beat median's and are merged.")
        if db == "qtdb":
            note += " " + QTDB_LITERATURE
        if not rows:
            out.append(f"## {spec['label']}\n\n{D.NOT_IN_RUN.format(what='this benchmark')}\n")
            continue
        out.append(f"## {spec['label']}\n\nConvention: {CONV[db]}. Reference: {spec['ref']}. Data use: {spec['use']}. "
                   f"[Report of this run]({spec['bench']}/results/LATEST/report.md).{note}\n")
        for p, name, _ in D.FP_MEASURES:
            keys = [k for k in M if (k, p) in rows]
            if not keys:
                continue
            iob = f"\n\nq2c−q1c SD (context): {floor_text(db, p)} ms." if db == "qtdb" and p in IOBS else ""
            out.append(f"### {name} ({CONV[db]}){iob}\n")
            out.append(detail_rows(db, p, rows, keys))
            out.append("")
    return "\n".join(out)


def calibration_tables():
    """The fusion's average offsets, SDs, correlations and weights, from the calibration files distributed with OSET."""
    out = []
    for ref, label in (("cardiologists", "human annotations (LUDB tuning list)"),
                       ("12sl", "GE 12SL (PTB-XL tuning records)")):
        c = D.calibration(ref)
        pts = c["references"][ref]["points"]
        h = (f"sha256 {HASH[ref][0][:12]}… as the run read it, last commit {HASH[ref][1]}" if ref in HASH else
             "not listed by this run")
        out.append(f"**Calibration: {label}.** `ecg_delineate_fusion_bayes_{ref}.json`, {h}; fitted at OSET "
                   f"{c['oset_commit']}.\n")
        out.append("| Point | Inputs | Average offset on the calibration records (ms) | SD on the calibration records (ms) "
                   "| Correlations of the errors | Weights | "
                   "Predicted fused SD (ms) | Predicted fused SD ÷ smallest input SD |")
        out.append("|---|---|---|---|---|---|---|---|")
        for p in POINTS5:
            q = pts[p]
            ms = q["methods"]
            short = {"ours": "per-beat median", "wavedet": "OSET wavedet"}
            names = [short.get(m, m.replace("third:", "third ")) for m in ms]
            corr = q.get("corr")
            ab = ["median" if m == "ours" else "wavedet" if m == "wavedet" else "third" for m in ms]
            cr = "; ".join(f"{ab[i]}–{ab[j]} {corr[i][j]:.2f}"
                           for i in range(len(ms)) for j in range(i + 1, len(ms))) if corr else "–"
            sd = [math.sqrt(q["cov_ms2"][i][i]) for i in range(len(ms))]
            fused = q.get("fused_sd_ms", math.nan)
            ratio = fused / min(sd) if D.finite(fused) and min(sd) > 0 else math.nan
            out.append(f"| {D.FP_NAME[p]} | {', '.join(names)} | "
                       + ", ".join(f"{q['bias_ms'][m]:+.1f}" for m in ms) + " | "
                       + ", ".join(f"{s:.1f}" for s in sd) + f" | {cr} | "
                       + ", ".join(f"{q['weights'][m]:.2f}" for m in ms) + f" | {f1(fused, 2)} | {f1(ratio, 2)} |")
        out.append("")
    return "\n".join(out)


def calibration_brief():
    """One row per point and calibration: average offsets and SDs of the inputs, and the fused SD ratio."""
    out = [("| Point | Calibration | Average offset of each input on the calibration records (ms): per-beat median, "
            "wavedet, third configuration | SD of each input on the calibration records (ms) | "
            "Predicted fused SD ÷ smallest input SD |"), "|---|---|---|---|---|"]
    for p in POINTS5:
        for ref, label in (("cardiologists", "human annotations"), ("12sl", "GE 12SL")):
            q = D.calibration(ref)["references"][ref]["points"][p]
            ms = q["methods"]
            sd = [math.sqrt(q["cov_ms2"][i][i]) for i in range(len(ms))]
            fused = q.get("fused_sd_ms", math.nan)
            out.append(f"| {D.FP_NAME[p] if ref == 'cardiologists' else ''} | {label} | "
                       + ", ".join(f"{q['bias_ms'][m]:+.0f}" for m in ms) + " | "
                       + ", ".join(f"{s:.1f}" for s in sd) + f" | {f1(fused / min(sd), 2)} |")
    return "\n".join(out)


def calibration_summary(refs=("cardiologists", "12sl")):
    """Range of the error correlations and of the PREDICTED fused-SD reduction (from the training covariance)."""
    rs, red = [], []
    for ref in refs:
        c = D.calibration(ref)
        for p in POINTS5:
            q = c["references"][ref]["points"][p]
            corr = q.get("corr")
            if corr:
                rs += [corr[i][j] for i in range(len(corr)) for j in range(i + 1, len(corr))]
            sd = min(math.sqrt(q["cov_ms2"][i][i]) for i in range(len(q["cov_ms2"])))
            if D.finite(q.get("fused_sd_ms", math.nan)) and sd > 0:
                red.append(100 * (1 - q["fused_sd_ms"] / sd))
    return min(rs), max(rs), min(red), max(red)


# ---------------------------------------------------------------------------------------------------- figures
def _plane_pts(rows, keys, hollow=False):
    pts = {}
    for k in keys:
        r = rows.get(k)
        if r is not None and D.finite(r.get("err_mean", math.nan)):
            pts[k] = (r["err_mean"], r["ci_mean_low"], r["ci_mean_high"], r["err_sd"], r["ci_sd_low"],
                      r["ci_sd_high"], hollow)
    return pts


BULK = ["wavedet", "lsim", "per_beat_median", "average", "bayes", "bayes_refit_v2", "bayes_cardiologists_crossfit",
        "ecgkit_wavedet", "pbm200"]


def plane_keys(db, p):
    """The headline methods of a plane panel: the reference row, the fusion(s) of that reference, the best external
    and the best single OSET component (by the RMS over beats)."""
    rows = block(db)
    keys = [REF] + (["bayes_cardiologists_crossfit", "bayes"] if db == "ludb" else ["bayes"])
    keys.append(best(db, p, ["ecgkit_wavedet", "ecgdeli", "neurokit_dwt", "neurokit_cwt", "neurokit_peak"]))
    comp = best(db, p, [k for k in ("wavedet", "lsim", "average") if (k, p) in rows])
    keys.append(comp)
    return [k for k in dict.fromkeys(keys) if (k, p) in rows]


PLANE_MEASURES = ["qrs_onset", "qrs_offset", "t_offset", "QT"]


PTBXL_PLANE = ["Pdur", "PR", "QRSdur", "QT"]  # P -> QRS -> T


STORY_MEASURES = ["p_onset", "p_offset", "Pdur", "PR", "qrs_onset", "qrs_offset", "QRSdur", "t_offset", "QT"]
STORY_PLANE = ["p_onset", "p_offset", "qrs_onset", "qrs_offset", "QRSdur", "t_offset", "QT"]  # P -> QRS -> T


def q3_caption():
    """Per measure: mean error and SD of OSET per-beat median → the cross-fitted fusion on the same records."""
    cf = SCORES["crossfit"]
    return (f"Mean error and SD, OSET per-beat median → OSET fusion (human annotations) on the same {nrec_of('crossfit')} "
            "records: ") + "; ".join(
        f"{D.FP_NAME[p]} {cf[(REF, p)]['err_mean']:+.1f} → {cf[('bayes_cardiologists_crossfit', p)]['err_mean']:+.1f} "
        f"and {cf[(REF, p)]['err_sd']:.1f} → {cf[('bayes_cardiologists_crossfit', p)]['err_sd']:.1f} ms"
        for p in STORY_PLANE)


def ladder_rows():
    """{db: (fusion key, measures)} of the ablation ladder; every Δ is a stored paired ΔRMS against the block's
    reference row on the same records (``ladder_base``)."""
    return {"ludb": ("bayes_cardiologists_crossfit", STORY_MEASURES),
            "ptbxl": ("bayes", [p for p in STORY_MEASURES if (REF, p) in SCORES["ptbxl"]])}


def ladder_base(db):
    """The row every rung of a ladder is compared with: the block's reference row (OSET per-beat median, or the
    pre-registered row of config/protocol.json reference_method_by_scenario)."""
    return REF if db == "ludb" else ref_key(db)


def ladder_keys(db, fus):
    """The rungs of a ladder: ecg-kit wavedet, OSET wavedet and the fusion, or OSET per-beat median where the
    fusion is the reference row."""
    return ["ecgkit_wavedet", "wavedet", fus if ladder_base(db) != fus else REF]


def _ladder_row(db, fus, k, p):
    src = SCORES["crossfit"] if k == fus and db == "ludb" else SCORES[db]
    return src.get((k, p))


def wavedet_step():
    """(largest |ΔRMS(OSET wavedet) − ΔRMS(ecg-kit wavedet)| on LUDB, its measure): the step from the original code
    to the reimplementation on the same records (no paired interval stored for this pair)."""
    v = [(abs(SCORES["ludb"][("wavedet", p)]["d_rms_vs_default"] - SCORES["ludb"][("ecgkit_wavedet", p)]
              ["d_rms_vs_default"]), p) for p in STORY_MEASURES]
    return max(v)


LADDER_NOTE = {"text": ""}


def nrec_of(db):
    return max(int(r["err_records"]) for (k, _), r in SCORES[db].items()
               if k == REF and D.finite(r.get("err_records", math.nan)))


def martinez_check():
    """{point: (pooled SD original code, pooled SD reimplementation, records)} on every QTDB record (best lead)."""
    w = D.wavedet_martinez()
    return {p: (w[("faithful_raw", p)]["err_sd"], w[("port", p)]["err_sd"], int(w[("port", p)]["err_records"]))
            for p in ("qrs_onset", "qrs_offset", "t_offset", "p_onset") if ("port", p) in w}


CONVENTIONS_CLAIM = "The references mark different things, so every method is offset against one of them"


INTERVAL_OF = {"Pdur": ("p_onset", "p_offset"), "PR": ("p_onset", "qrs_onset"), "QRSdur": ("qrs_onset", "qrs_offset"),
               "QT": ("qrs_onset", "t_offset")}


def other_reference(ref, p):
    """Where the other reference lies on this reference's plane (ms, mean only): 12SL − human annotations on the
    the human-annotation plane, human annotations − 12SL on 12SL's, as seen through OSET per-beat median in the two
    calibrations distributed with OSET (an interval: the difference of its two boundaries)."""
    off = {q: v["ours"] for q, v in convention_offsets().items()}
    v = off[INTERVAL_OF[p][1]] - off[INTERVAL_OF[p][0]] if p in INTERVAL_OF else off.get(p, math.nan)
    return v if ref == "cardiologists" else -v


PLANE_OF = {"cardiologists": ("ludb", STORY_PLANE), "12sl": ("ptbxl", PTBXL_PLANE), "unig": ("ptbxl", PTBXL_PLANE)}
OTHER_NAME = {"cardiologists": "12SL", "12sl": "cardiologists"}
# Uni-G − 12SL on the scored PTB-XL records (ptbxl_unig of the run, part unig_vs_12sl): {measure: (n, mean, SD,
# median)} in ms (bind)
UNIG = D.Rows(what="Uni-G against 12SL")
UNIG_POINTS = ("Pdur", "PR", "QRSdur", "QT")
UNIG_VS_12SL = {}
UNIG_M = S.Method("unig", "Uni-G − 12SL, same records", "#555555", "X")
PBM200_S = S.Method("pbm200", "OSET per-beat median, the cross-fitted records", "comp", "D")
FUSION_UNIG = S.Method("bayes_unig", "OSET fusion (Uni-G)", "fusion", "*")
STEPS = {"cardiologists": [("wavedet", "per_beat_median"), ("pbm200", "bayes_cardiologists_crossfit")],
         "12sl": [("wavedet", "per_beat_median"), ("per_beat_median", "bayes")]}


def nk_method(nk):
    """The one NeuroKit2 variant chosen by the pre-registered rule (the caption says so; the label is its name)."""
    return S.Method(nk, M[nk].short, M[nk].group, M[nk].marker)


def competitor_keys(ref, nk):
    fus = "bayes_cardiologists_crossfit" if ref == "cardiologists" else "bayes"
    return [fus, "wavedet", "ecgkit_wavedet"] + ([nk] if nk else []) + (["ecgdeli"] if ref == "12sl" else [])


def _rms(rows, k, p):
    r = rows.get((k, p))
    return r["err_rms"] if r is not None and D.finite(r.get("err_rms", math.nan)) else math.nan


def _pt(r, hollow=False):
    return (r["err_mean"], r["ci_mean_low"], r["ci_mean_high"], r["err_sd"], r["ci_sd_low"], r["ci_sd_high"], hollow)


ROBUST_KEYS = ["per_beat_median", "bayes", "wavedet", "ecgkit_wavedet"]


def robust_best(snr="12"):
    """{point: (most stable method, its mean |error| ms, {method: mean |error|})} at this SNR, against each method's
    own clean point."""
    out = {}
    for p in ("qrs_onset", "t_offset"):
        v = {r["method"]: D.num(r["err_mae"]) for r in D.nstdb_fp() if r["method"] in ROBUST_KEYS
             and r["snr_db"] == snr and r["point"] == p and r["part"].endswith("dB")}
        k = min(v, key=v.get)
        out[p] = (k, v[k], v)
    return out


def robust_caption(snr="12"):
    return f"Mean |error| to the method's own clean point at {snr} dB SNR: " + "; ".join(
        f"{D.FP_NAME[p]}: " + ", ".join(f"{M[k].short} {e:.1f} ms" for k, e in sorted(v.items(), key=lambda x: x[1]))
        for p, (_, _, v) in robust_best(snr).items())


STRATA = ["HR < 60 bpm", "HR 60–100 bpm", "HR > 100 bpm", "QRS ≥ 120 ms", "paced", "AF or flutter", "LVH",
          "AAMI class N", "AAMI class S", "AAMI class V"]


def convention_offsets():
    """{point: {input: average offset (human annotations) − average offset (12SL)}} from the two calibrations (ms)."""
    c, t = (D.calibration(r)["references"][r]["points"] for r in ("cardiologists", "12sl"))
    out = {}
    for p in POINTS5:
        out[p] = {}
        for m in ("ours", "wavedet"):
            out[p][m] = c[p]["bias_ms"][m] - t[p]["bias_ms"][m]
        out[p]["third (human annotations: " + c[p]["methods"][2].replace("third:", "") + "; 12SL: "
               + t[p]["methods"][2].replace("third:", "") + ")"] = (c[p]["bias_ms"][c[p]["methods"][2]]
                                                                     - t[p]["bias_ms"][t[p]["methods"][2]])
    return out


REF_POINTS = ["p_onset", "p_offset", "qrs_onset", "qrs_offset", "t_offset"]  # P -> QRS -> T


def references_claim():
    """(QRS onset offset min, max; QRS end min, max) of 12SL against human annotations, from the two calibrations
    (per-beat median and OSET wavedet), ms; positive = 12SL marks the point later."""
    off = convention_offsets()
    on = [off["qrs_onset"][k] for k in ("ours", "wavedet")]
    end = [off["qrs_offset"][k] for k in ("ours", "wavedet")]
    return min(on), max(on), min(end), max(end)


def table_references():
    """The references disagree: 12SL's mark − the human annotation (ms), as the calibrations distributed with OSET
    see it through two inputs, beside the QTDB inter-observer SD; P -> QRS -> T."""
    off = convention_offsets()
    head = ["Point", "12SL − human annotations, seen by OSET per-beat median (ms)", "the same, seen by OSET wavedet (ms)",
            "two human annotators on QTDB: SD of q2c − q1c (ms)"]
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for p in REF_POINTS:
        io = f"{IOBS[p][0]:.1f} ({IOBS[p][3]} records / {IOBS[p][2]} pairs)" if p in IOBS else "not annotated"
        lines.append(f"| {D.FP_NAME[p]} | {off[p]['ours']:+.0f} | {off[p]['wavedet']:+.0f} | {io} |")
    return "\n".join(lines)


def record_columns(db, p, keys):
    """[(Method, suffix, reference values, method values, (bias, SD))] of the agreement figure: per record the median
    reference and method values of the run's per-record table (an interval: the record's interval), the bias and SD
    of the differences of these records (their limits of agreement are the records'; the repeated-measures limits
    over beats are in the caption); the cross-fitted fusion from its own benchmark, on its own records."""
    cols = []
    for k, suffix in keys:
        src = "crossfit" if k.endswith("crossfit") else db
        ref, val = D.record_values(src, k, p)
        if src != db:
            suffix += f"\n(n = {ref.size})"
        d = val - ref
        cols.append((M[k], suffix, ref, val, (float(d.mean()), float(d.std(ddof=1)) if d.size > 1 else math.nan)))
    return cols


def best(db, p, candidates):
    """The candidate with the smallest RMS over beats (the paired statistic); NotAvailable when none was scored."""
    rows = block(db)
    have = [(rows[(k, p)]["err_rms"], k) for k in candidates if (k, p) in rows and D.finite(rows[(k, p)]["err_rms"])]
    if not have:
        raise D.NotAvailable(f"{D.FP_DB[db]['label']}: none of {', '.join(candidates)} scored on {p}")
    return min(have)[1]


def _best_or_none(db, p, candidates):
    try:
        return best(db, p, candidates)
    except D.NotAvailable:
        return None


def headline_columns(db, p):
    """The three columns of an inline agreement figure: the fusion calibrated to this reference, the lowest-RMS
    external method and the lowest-RMS OSET component (those the run scored)."""
    ext = _best_or_none(db, p, ["ecgkit_wavedet", "ecgdeli", "neurokit_dwt", "neurokit_cwt", "neurokit_peak"])
    comp = _best_or_none(db, p, ["wavedet", "lsim", "per_beat_median", "average"])
    fusion = "bayes_cardiologists_crossfit" if db == "ludb" else "bayes"  # the fusion calibrated to this reference
    have_f = (fusion, p) in (SCORES["crossfit"] if db == "ludb" else block(db))
    keys = ([(fusion, " †" if db == "ludb" else "")] if have_f else []) + \
        ([(ext, " (lowest-RMS external)")] if ext else []) + ([(comp, " (lowest-RMS component)")] if comp else [])
    if not keys:
        raise D.NotAvailable(f"{D.FP_DB[db]['label']}: no method scored on {p}")
    return keys, ext, comp  # at most three columns inline; every method is in the appendix


def label_of(db, p):
    name = D.FP_NAME[p] if D.FP_INTERVAL[p] else f"{D.FP_NAME[p]} re R"
    return name, ("GE 12SL" if db == "ptbxl" else "human annotations")


def appendix_agreement(fg, rel):
    """Every method against every reference (QT and QRS duration), four methods per figure: Markdown and figures."""
    out = []
    for db in ("ludb", "qtdb", "ptbxl"):
        rows = block(db)
        for p in ("QT", "QRSdur"):
            out.append(f"### {D.FP_DB[db]['label']} ({CONV[db]}), {D.FP_NAME[p]}\n")
            keys = [k for k in PAGE_METHODS if (k, p) in rows and D.finite(rows[(k, p)]["err_sd"])]
            if not keys:
                out.append(D.NOT_IN_RUN.format(what=f"{D.FP_NAME[p]} on {D.FP_DB[db]['label']}") + "\n")
                continue
            if db == "qtdb":
                out.append(f"OSET fusion (human annotations): {QTDB_NO_CAL}.\n")
            for i in range(0, len(keys), 4):
                chunk = [(k, " †" if k.endswith("crossfit") else "") for k in keys[i:i + 4]]
                f = fg / f"appendix_{db}_{p}_{i // 4 + 1}.png"
                try:
                    n = fig_agreement(f, db, p, keys=chunk)[2]
                except D.NotAvailable as e:
                    out.append(D.NOT_IN_RUN.format(what=str(e)) + "\n")
                    continue
                cf = ("; † cross-fitted, on its own records" if any(k.endswith("crossfit") for k, _ in chunk) else "")
                out.append(f"![Agreement, {D.FP_DB[db]['label']}, {D.FP_NAME[p]}]({rel(f)})\n\n"
                           f"*{', '.join(M[k].short for k, _ in chunk)}{cf}. One point per record (the record's "
                           f"median value), n = {n} records; per method the scatter against the reference "
                           "(top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias "
                           f"and limits of agreement, each labelled with its value. {S.agree_note(f)}.*\n")
    return "\n".join(out)


def crossfit_sd_pairs():
    """Every paired SD result of the cross-fitted fusion against the per-beat median on the same records:
    [(point, d_sd, low, high, verdict)], verdict 'smaller', 'larger' or 'no detectable difference'."""
    out = []
    for p, name, _ in D.FP_MEASURES:
        r = SCORES["crossfit"].get(("bayes_cardiologists_crossfit", p))
        if r is None or not D.finite(r.get("d_sd", math.nan)):
            continue
        v = "smaller" if r["d_sd_high"] < 0 else "larger" if r["d_sd_low"] > 0 else "no detectable difference"
        out.append((p, r["d_sd"], r["d_sd_low"], r["d_sd_high"], v))
    return out


def degenerate_inputs():
    """(points with a correlation of 1.00 between inputs, points with a weight of 0.00), per calibration."""
    one, zero = [], []
    for ref in ("cardiologists", "12sl"):
        pts = D.calibration(ref)["references"][ref]["points"]
        for p in POINTS5:
            q = pts[p]
            c = q.get("corr") or []
            if any(c[i][j] >= 0.995 for i in range(len(c)) for j in range(i + 1, len(c))):
                one.append((ref, p))
            if any(w < 0.005 for w in q["weights"].values()):
                zero.append((ref, p))
    return one, zero


def loa_widths(db, keys, p="QT"):
    """{key: width of the stored 95 % limits of agreement, 2 × 1.96 × SD (ms)} of measure p."""
    out = {}
    for k in keys:
        src = SCORES["crossfit"] if k == "bayes_cardiologists_crossfit" else SCORES[db]
        r = src.get((k, p))
        if r is not None and D.finite(r["err_sd"]):
            out[k] = 2 * 1.96 * r["err_sd"]
    return out


def found_claim():
    """(lowest found rate % of an OSET method over the LUDB and QTDB boundary points, its method, point, database)."""
    v = []
    for db in ("ludb", "qtdb"):
        for (k, p), r in block(db).items():
            if k in ("wavedet", "lsim", "per_beat_median", "average", "bayes", "bayes_cardiologists_crossfit") \
                    and p in POINTS5 and D.finite(found(r)):
                v.append((found(r), k, p, db))
    return min(v)


# ------------------------------------------------------------------------------------ round-6 figures (shared)
#: the committed excerpt of one LUDB beat (reference/make_ludb_beat.py): the illustration of the conventions
REFERENCE = Path(__file__).resolve().parent / "reference"
NK_NAME = {k: M[k].short for k in ("neurokit_dwt", "neurokit_cwt", "neurokit_peak")}
FUS = {"cardiologists": "bayes_cardiologists_crossfit", "12sl": "bayes"}
DB_OF = {"cardiologists": "ludb", "12sl": "ptbxl"}
WHO = {"cardiologists": "human annotations", "12sl": "12SL"}
SD_LEVEL = {"ludb": "over beats", "crossfit": "over beats", "qtdb": "over beats", "ptbxl": "over records"}
CAL_COMP = {"per_beat_median": "ours", "wavedet": "wavedet"}


def cal_offset(ref, key, p):
    """The per-point average offset of a single method on the fusion's own calibration records (ms; method −
    reference), from the calibration distributed with OSET; an interval: end offset − start offset."""
    b = {q: v["bias_ms"][CAL_COMP[key]] for q, v in D.calibration(ref)["references"][ref]["points"].items()}
    if p in INTERVAL_OF:
        s, e = INTERVAL_OF[p]
        return b[e] - b[s]
    return b.get(p, math.nan)


def _row(m, label, r, kind="measured", big=None):
    if r is None or not D.finite(r.get("err_mean", math.nan)):
        return {"m": m, "label": label, "mean": math.nan, "sd": math.nan, "missing": "not scored"}
    return {"m": m, "label": label, "mean": r["err_mean"], "sd": r["err_sd"], "lo": r["ci_mean_low"],
            "hi": r["ci_mean_high"], "kind": kind, "big": big, "n": r.get("err_records", math.nan), "r": r}


CAL_SCENARIO = {"cardiologists": "crossfit", "12sl": "ptbxl", "unig": "unig"}


def calibrated_row(ref, key, p):
    """The run's calibrated baseline of method `key` on point p against reference `ref` (archive_analyses,
    calibrated: every error minus the per-point robust bias fitted on the other folds); {} when absent."""
    sid = D.scenario_id(CAL_SCENARIO[ref])
    return next((r for r in D.analyses_table("calibrated") if r["scenario_id"] == sid and r["method"] == key
                 and r["fiducial"] == p), {})


def _calibrated(ref, key, p, label):
    """The calibrated single method (cross-fitted offset; the run's analyses): mean and SD of the calibrated errors
    and the 95 % CI of the mean."""
    c = calibrated_row(ref, key, p)
    if not D.finite(c.get("cal_mean", math.nan)):
        return None
    return {"m": M[key], "label": label, "mean": c["cal_mean"], "sd": c["cal_sd"], "lo": c["cal_mean_low"],
            "hi": c["cal_mean_high"], "kind": "calibrated", "calibrated": True}


def forest_rows(ref, p, nk):
    """The rows of one error-interval panel, top to bottom: the fusion of this reference, OSET per-beat median and
    OSET wavedet as measured and calibrated (cross-fitted offsets of the run's analyses), then the external
    methods (those the run scored)."""
    db = DB_OF[ref]
    rows = block(db)
    g = lambda k: rows.get((k, p))
    out = []
    if ref == "cardiologists":
        cf = SCORES["crossfit"]
        out.append(_row(M[FUS[ref]], "OSET fusion (human annotations) †", cf.get((FUS[ref], p)), big=True))
        out.append(_row(M[REF], "OSET per-beat median †", cf.get((REF, p)), kind="other"))
    else:
        out.append(_row(M[FUS[ref]], "OSET fusion (12SL)", g(FUS[ref]), big=True))
    out.append(_row(M[REF], "OSET per-beat median", g(REF)))
    if g("wavedet") is not None:
        out.append(_row(M["wavedet"], "OSET wavedet", g("wavedet")))
    for k, lab in ((REF, "OSET per-beat median, calibrated"), ("wavedet", "OSET wavedet, calibrated")):
        c = _calibrated(ref, k, p, lab)
        if c is not None:
            out.append(c)
    if g("ecgkit_wavedet") is not None:
        out.append(_row(M["ecgkit_wavedet"], "ecg-kit wavedet", g("ecgkit_wavedet")))
    if ref == "12sl" and g("ecgdeli") is not None:
        out.append(_row(M["ecgdeli"], "ECGDeli", g("ecgdeli")))
    if nk and g(nk) is not None:
        out.append(_row(M[nk], NK_NAME[nk], g(nk)))
    if all(not D.finite(r.get("mean", math.nan)) for r in out):
        raise D.NotAvailable(f"{D.FP_NAME[p]} against {WHO[ref]}")
    return out


def disagreement_band(ref, p):
    """(lo, hi) of the reference-disagreement band: on the human-annotation panels 0 +- the q1c−q2c SD (QTDB,
    7 records; none for the P wave), on 12SL's the Uni-G − 12SL mean +- SD of the run."""
    if ref == "cardiologists":
        return (-IOBS[p][0], IOBS[p][0]) if p in IOBS else None
    if p in UNIG_VS_12SL:
        _, mu, sd, _ = UNIG_VS_12SL[p]
        return (mu - sd, mu + sd)
    return None


BAND_LABEL = {"cardiologists": "two human annotators, QTDB: 0 ± SD of q1c − q2c",
              "12sl": "Uni-G − 12SL, same records: mean ± SD"}


def bind():
    """Read the bound run (pagedata.bind) into the module's tables (SCORES, IOBS, HASH, UNIG, UNIG_VS_12SL)."""
    global IOBS, HASH, COMMIT, UNIG
    SCORES.clear()
    SCORES.update({db: D.fp_scores(db) for db in D.FP_DB})
    IOBS = D.qtdb_interobserver()
    HASH, COMMIT = D.shipped_hashes()
    UNIG = D.unig_vs_12sl()
    UNIG_VS_12SL.clear()
    UNIG_VS_12SL.update({p: (int(UNIG[p]["n"]), UNIG[p]["mean"], UNIG[p]["sd"], UNIG[p]["median"])
                         for p in UNIG_POINTS if p in UNIG and D.finite(UNIG[p].get("n", math.nan))})
    if "QT" in IOBS:
        BAND_LABEL["cardiologists"] = (f"two human annotators, QTDB ({IOBS['QT'][3]} records): 0 ± SD of "
                                       "q1c − q2c")


def forest_claim(ref, nk):
    """(assertion title, caption) of the error-interval figure of a reference; every word from the stored values."""
    db, ps = PLANE_OF[ref]
    if ref == "cardiologists":
        meas = {p: [r for r in forest_rows(ref, p, nk) if not r.get("calibrated") and D.finite(r["mean"])] for p in ps}
        low = [p for p in ps if min(meas[p], key=lambda r: abs(r["mean"]))["label"].startswith("OSET fusion")]
        cf = SCORES["crossfit"]
        cut = {p: 1 - abs(cf[(FUS[ref], p)]["err_mean"]) / abs(cf[(REF, p)]["err_mean"]) for p in ps}
        most = [p for p in ps if cut[p] > 0.5]
        dsd = {p: cf[(FUS[ref], p)] for p in ps}
        mx = max(abs(r["d_sd"]) for r in dsd.values())
        title = (f"Against human annotations the fusion has the lowest |mean error| on {len(low)} of {len(ps)} "
                 f"measures and removes more than half of the per-beat median's on {len(most)}; its SD stays within "
                 f"{mx:.1f} ms of the per-beat median's")
        lower = [p for p, r in dsd.items() if r["d_sd_high"] < 0]
        higher = [p for p, r in dsd.items() if r["d_sd_low"] > 0]
        fmt = lambda p: f"{D.FP_NAME[p]} by {abs(dsd[p]['d_sd']):.1f} ms [{dsd[p]['d_sd_low']:+.1f}, {dsd[p]['d_sd_high']:+.1f}]"
        cap = (f"Mean error, OSET per-beat median → OSET fusion (human annotations) on the same {nrec_of('crossfit')} "
               "cross-fitted records: "
               + "; ".join(f"{D.FP_NAME[p]} {cf[(REF, p)]['err_mean']:+.1f} → {cf[(FUS[ref], p)]['err_mean']:+.1f} ms"
                           for p in ps)
               + ". Paired ΔSD (fusion − per-beat median, over beats): "
               + (f"lower at {', '.join(fmt(p) for p in lower)}" if lower else "")
               + (f"; higher at {', '.join(fmt(p) for p in higher)}" if higher else "")
               + "; no difference detected at the other measures")
        return title, cap
    rows = block(db)
    keys = [FUS[ref], REF, "wavedet", "ecgkit_wavedet", "ecgdeli", nk]
    best_of = {p: min((k for k in keys if D.finite(_rms(rows, k, p))), key=lambda k: _rms(rows, k, p)) for p in ps}
    won = [p for p in ps if best_of[p] == FUS[ref]]
    lost = [p for p in ps if p not in won]
    n = lambda k, p: int(rows[(k, p)]["err_records"])
    title = (f"Against 12SL the fusion has the lowest RMS of the methods shown on {len(won)} of {len(ps)} intervals"
             + ("; " + "; ".join(f"on {D.FP_NAME[p]} {M[best_of[p]].short}'s is lower, on fewer records "
                                 f"(n {n(best_of[p], p)} against {n(FUS[ref], p)})" for p in lost) if lost else ""))
    runner = {p: min((k for k in keys if k != FUS[ref] and D.finite(_rms(rows, k, p))), key=lambda k: _rms(rows, k, p))
              for p in ps}
    cap = ("RMS (over records) of the fusion and of the next method, per interval: " + "; ".join(
        f"{D.FP_NAME[p]} {_rms(rows, FUS[ref], p):.2f} and {_rms(rows, runner[p], p):.2f} ms ({M[runner[p]].short}, "
        f"n {n(runner[p], p)} against {n(FUS[ref], p)})" for p in ps)
        + (". No paired test between the fusion and an external method is stored; the paired tests are against "
           f"{short(ref_key(db))}, the reference row (LEADERBOARD.md)" if ref_key(db) != FUS[ref] else
           ". The fusion is the reference row of the paired tests (LEADERBOARD.md)"))
    return title, cap


def fig_forest(path, ref, nk, measures=None, letters=True):
    """The lead figure of a reference: one error-interval panel per measure, the methods named on the y axis of
    the first column, the reference disagreement as the only shading; NK2 and other far off-scale rows clipped at
    the edge with their mean ± SD written there."""
    _db, ps = PLANE_OF[ref]
    ps = measures or ps
    title, _ = forest_claim(ref, nk)
    ncol = min(len(ps), 4)
    nrow = math.ceil(len(ps) / ncol)
    nr = len(forest_rows(ref, ps[0], nk))
    fig = plt.figure(figsize=(S.DOUBLE_IN, nrow * (0.17 * nr + 0.75) + 0.75))
    axes = list(fig.subplots(nrow, ncol, squeeze=False).flat)
    clipped = []
    for i, (ax, p) in enumerate(zip(axes, ps)):
        rows = forest_rows(ref, p, nk)
        c = S.error_interval(ax, rows, band=disagreement_band(ref, p), show_labels=i % ncol == 0,
                             xlabel=f"{SHORT[p]} error (ms)", title=D.FP_NAME[p],
                             letter=S.LETTERS[i] if letters else None)
        clipped += [f"{D.FP_NAME[p]}: {lab}" for lab in c]
    for ax in axes[len(ps):]:
        ax.set_visible(False)
    has_band = any(disagreement_band(ref, p) for p in ps)
    S.bottom_legend(fig, S.interval_keys(BAND_LABEL[ref] if has_band else None), ncol=3)
    S.save(fig, path, title)
    return title, clipped


def fig_overview(path, nk):
    """The root README's one picture: the QT error of each method against each reference (two panels, each its
    own rows and scale)."""
    fig, axes = plt.subplots(2, 1, figsize=(S.DOUBLE_IN, 5.0))
    head = {"cardiologists": f"LUDB validation ({n_records(SCORES['ludb'], REF)} records, 12 leads, 500 Hz; "
                             f"† {n_records(SCORES['crossfit'], REF)} cross-fitted): against human annotations",
            "12sl": f"PTB-XL {D.scored_list_of('ptbxl')}, {D.PTBXL_FOLD[D.scored_list_of('ptbxl')]} "
                    f"({n_records(SCORES['ptbxl'], REF)} records, 500 Hz; not used for calibration): against GE 12SL"}
    left = []
    for i, (ax, ref) in enumerate(zip(axes, ("cardiologists", "12sl"))):
        rows = forest_rows(ref, "QT", nk)
        left += S.error_interval(ax, rows, band=disagreement_band(ref, "QT"), xlabel=f"QT, method − {WHO[ref]} (ms)",
                                 title=head[ref], letter=S.LETTERS[i], band_label=BAND_LABEL[ref])
    S.bottom_legend(fig, S.interval_keys(), ncol=4)
    S.save(fig, path, None)
    return [c for c in left if c.startswith("band: ")]


# ------------------------------------------------------------------------------------------------ slope chart
def slope_series(ref):
    """{p: [(label, Method, [(x, |mean|, SD, hollow)], ls)]}: wavedet → per-beat median → fusion on the same records,
    plus the calibrated single methods (cross-fitted offsets of the run's analyses) as dashed levels of |mean|."""
    db, ps = PLANE_OF[ref]
    rows = block(db)
    out = {}
    for p in ps:
        w, b = rows[("wavedet", p)], rows[(REF, p)]
        ser = []
        if ref == "cardiologists":
            cf = SCORES["crossfit"]
            ser.append((f"wavedet → per-beat median ({int(b['err_records'])} records)", M[REF],
                        [(0, abs(w["err_mean"]), w["err_sd"], False, "wavedet"),
                         (1, abs(b["err_mean"]), b["err_sd"], False, REF)]))
            a, f = cf[(REF, p)], cf[(FUS[ref], p)]
            ser.append((f"per-beat median → fusion ({int(f['err_records'])} cross-fitted records)", M[FUS[ref]],
                        [(1, abs(a["err_mean"]), a["err_sd"], True, REF),
                         (2, abs(f["err_mean"]), f["err_sd"], False, FUS[ref])]))
        else:
            f = rows[(FUS[ref], p)]
            ser.append((f"wavedet → per-beat median → fusion ({int(f['err_records'])} records)", M[FUS[ref]],
                        [(0, abs(w["err_mean"]), w["err_sd"], False, "wavedet"),
                         (1, abs(b["err_mean"]), b["err_sd"], False, REF),
                         (2, abs(f["err_mean"]), f["err_sd"], False, FUS[ref])]))
        cal = {k: abs(calibrated_row(ref, k, p)["cal_mean"]) for k in ("wavedet", REF)
               if D.finite(calibrated_row(ref, k, p).get("cal_mean", math.nan))}
        out[p] = (ser, cal)
    return out


def slope_claim(ref):
    _db, ps = PLANE_OF[ref]
    ss = slope_series(ref)
    fus_b = [p for p in ps if ss[p][0][-1][2][-1][1] < ss[p][0][-1][2][-2][1]]
    sd_d = [ss[p][0][-1][2][-1][2] - ss[p][0][-1][2][-2][2] for p in ps]
    if ref == "cardiologists":
        up = [p for p in ps if ss[p][0][0][2][1][1] > ss[p][0][0][2][0][1]]
        title = (f"Against human annotations the fusion step lowers |mean error| on {len(fus_b)} of {len(ps)} measures "
                 f"(SD change {min(sd_d):+.1f} to {max(sd_d):+.1f} ms); the per-beat median alone has a larger "
                 f"|mean error| than wavedet on {len(up)}")
    else:
        both = [p for p in ps if all(ss[p][0][0][2][i + 1][j] < ss[p][0][0][2][i][j] for i in (0, 1) for j in (1, 2))]
        pts = {p: ss[p][0][0][2] for p in ps}
        first = all(pts[p][0][j] - pts[p][1][j] >= pts[p][1][j] - pts[p][2][j] for p in ps for j in (1, 2))
        title = (f"Against 12SL |mean error| and SD both fall at each step on {len(both)} of {len(ps)} intervals"
                 + ("; the larger fall is from wavedet to the per-beat median" if first else ""))
    return title


def fig_slope(path, ref):
    """What each step adds: |mean error| (top row) and SD (bottom row) of wavedet → per-beat median → fusion, one
    panel per measure and quantity, lines joining the same records; dashed: a calibrated single method (the run's
    analyses, cross-fitted offsets)."""
    db, ps = PLANE_OF[ref]
    ss = slope_series(ref)
    title = slope_claim(ref)
    n = len(ps)
    fig, axes = plt.subplots(2, n, figsize=(S.DOUBLE_IN, 3.9), squeeze=False)
    lev = SD_LEVEL[db]
    for j, p in enumerate(ps):
        ser, cal = ss[p]
        for i, q in enumerate(("abs. mean error", "SD")):
            ax = axes[i, j]
            for _lab, _m, pts in ser:
                ax.plot([v[0] for v in pts], [v[1 + i] for v in pts], color=S.MUTED, lw=S.LW_DATA, zorder=3)
                for x, am, sd, hol, k in pts:
                    ax.plot(x, (am, sd)[i], ls="", zorder=4, **S.mstyle(M[k], half=hol))
            if i == 0:
                for k, v in cal.items():
                    ax.axhline(v, color=M[k].color, lw=S.LW_DATA, ls=(0, (4, 2)), zorder=2)
            ax.set_xlim(-0.35, 2.35)
            ax.set_xticks([0, 1, 2])
            ax.set_xticklabels(["WD", "PBM", "F"])
            top = max([v[1 + i] for _l, _m, pts in ser for v in pts] + ([max(cal.values())] if i == 0 and cal else []))
            ax.set_ylim(0, 1.15 * top)
            ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=4, steps=[1, 2, 5, 10]))
            ax.grid(axis="y", color=S.GRID, lw=0.5)
            ax.set_axisbelow(True)
            if j == 0:
                ax.set_ylabel(f"{q} (ms)" if i == 0 else f"SD {lev} (ms)")
            if i == 0:
                S.panel_title(ax, SHORT[p], S.LETTERS[j])
    keys = [Line2D([], [], color=S.MUTED, lw=S.LW_DATA, label="one step, same records"),
            S.handle(M["wavedet"], label="WD: OSET wavedet"), S.handle(M[REF], label="PBM: OSET per-beat median"),
            S.handle(M[FUS[ref]], label=f"F: {M[FUS[ref]].short}")]
    if ref == "cardiologists":
        keys.append(S.handle(M[REF], half=True, label="PBM on the 200 cross-fitted records"))
    shown_cal = {k for p in ps for k in ss[p][1]}
    keys += [Line2D([], [], color=M[k].color, lw=S.LW_DATA, ls=(0, (4, 2)), label=f"{M[k].short}, calibrated")
             for k in (REF, "wavedet") if k in shown_cal]
    S.bottom_legend(fig, keys, ncol=3)
    S.save(fig, path, title)
    return title


# ----------------------------------------------------------------------------------------- ECDF of |error|
ECDF_POINTS = ["qrs_onset", "QT", "t_offset"]


def fig_ecdf(path, nk):
    """The ECDF of |error| over the matched beats of the run's per-beat table, per method, on LUDB across leads (the
    cross-fitted fusion on its own records), log x, the CSE tolerance marked where one exists (points; the QT, an
    interval, has none)."""
    rows = block("ludb")
    meth = [(FUS["cardiologists"], "crossfit"), (REF, "ludb"), ("wavedet", "ludb"), ("ecgkit_wavedet", "ludb"),
            (nk, "ludb")]
    errs = {}
    for k, src in meth:
        for p in ECDF_POINTS:
            try:
                errs[(k, p)] = np.abs(D.beat_errors(src, k, p)[0])
            except D.NotAvailable:
                pass
    meth = [(k, src) for k, src in meth if any((k, p) in errs for p in ECDF_POINTS)]
    if not meth:
        raise D.NotAvailable("LUDB per-beat errors")
    # tall panels and thin lines: the curves of close methods stay apart
    fig, axes = plt.subplots(1, 3, figsize=(S.DOUBLE_IN, 4.4), sharey=True)
    x = np.logspace(0, np.log10(300), 200)
    for j, (ax, p) in enumerate(zip(axes, ECDF_POINTS)):
        for i, (k, _src) in enumerate(meth):
            if (k, p) not in errs:
                continue
            e = np.sort(errs[(k, p)])
            st = S.mstyle(M[k], big=False)
            ax.plot(x, 100 * np.searchsorted(e, x, side="right") / e.size, lw=0.9, ls="-",
                    markevery=slice(20 + 9 * i, None, 45), **st)
        tol = rows[(REF, p)].get("cse_tolerance_ms", math.nan) if (REF, p) in rows else math.nan
        if D.finite(tol):
            S.ref_line(ax, x=tol)
        ax.set_xscale("log")
        ax.set_xlim(1, 300)
        ax.set_ylim(0, 100)
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.set_xlabel(f"|{SHORT[p]} error| (ms, log)")
        if j == 0:
            ax.set_ylabel("beats with |error| ≤ x (%)")
        ax.grid(axis="y", color=S.GRID, lw=0.5)
        S.panel_title(ax, SHORT[p] + (f" (CSE ±{tol:g} ms)" if D.finite(tol) else ", no CSE tol."),
                      S.LETTERS[j])
    keys = [S.handle(M[k], ls="-", big=False, label=M[k].short + (" †" if k.endswith("crossfit") else ""))
            for k, _ in meth]
    keys.append(Line2D([], [], color=S.MUTED, lw=S.LW_REF, ls="--", label="CSE tolerance (context)"))
    S.bottom_legend(fig, keys, ncol=3)
    n = {k: min(errs[(k, p)].size for p in ECDF_POINTS if (k, p) in errs) for k, _ in meth}
    S.save(fig, path, "The share of beats within each absolute error, per method")
    return n


# ------------------------------------------------------------------------------- calibration × reference 2×2
CAL_REF_ROWS = (("bayes", "OSET fusion, calibrated to GE 12SL"),
                ("bayes_unig", "OSET fusion, calibrated to Uni-G"),
                ("bayes_cardiologists", "OSET fusion, calibrated to human annotations"))
CAL_REF_COLS = (("ptbxl", "Against GE 12SL (PTB-XL, the scored list)", "over records"),
                ("unig", "Against Uni-G (PTB-XL, the scored list)", "over records"),
                ("ludb", "Against human annotations (LUDB)", "over beats"))


def table_2x2(p="QT"):
    """The calibration × reference grid: the error (mean ± SD, n records) of each fusion calibration against each
    reference, as the run scored it; a cell the run did not score says so. The fusion calibrated to human
    annotations is scored on LUDB cross-fitted (on PTB-XL, the shipped calibration)."""
    head = [f"{D.FP_NAME[p]} error, fusion − reference"] + [c[1] for c in CAL_REF_COLS]
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    cells = 0
    for key, label in CAL_REF_ROWS:
        row = [label]
        for db, _, lev in CAL_REF_COLS:
            k, src = key, db
            if db == "ludb" and key == "bayes_cardiologists":
                k, src = "bayes_cardiologists_crossfit", "crossfit"
            r = SCORES[src].get((k, p))
            if r is None or not D.finite(r.get("err_mean", math.nan)):
                row.append("not scored in this run")
                continue
            cells += 1
            row.append(f"{r['err_mean']:+.1f} ± {r['err_sd']:.1f} ms (SD {lev}; n {int(r['err_records'])} records)"
                       + (", cross-fitted" if src == "crossfit" else ""))
        lines.append("| " + " | ".join(row) + " |")
    if not cells:
        raise D.NotAvailable("the calibration × reference grid")
    return "\n".join(lines)


# ------------------------------------------------------------------------------ conventions (a real beat)
def fig_conventions(path):
    """One real LUDB beat (record 1, four leads scaled to equal height; reference/ludb_beat.csv, written by
    make_ludb_beat.py): each lead's QRS marks L, the X of the human annotations (earliest onset, latest end over the 12 leads)
    and, for illustration, one global point G (here the median of the lead marks; each method places its own)."""
    import csv
    with open(REFERENCE / "ludb_beat.csv") as f:
        rd = list(csv.DictReader(f))
    with open(REFERENCE / "ludb_beat_marks.csv") as f:
        mk = {r["lead"]: (float(r["qrs_onset_ms"]), float(r["qrs_end_ms"])) for r in csv.DictReader(f)}
    t = np.array([float(r["t_ms"]) for r in rd])
    leads = [c for c in rd[0] if c.startswith("lead_")]
    fig, (ax0, ax) = plt.subplots(1, 2, figsize=(S.DOUBLE_IN, 3.0), width_ratios=[1, 1.25])
    xon, xoff = min(v[0] for v in mk.values()), max(v[1] for v in mk.values())
    gon, goff = float(np.median([v[0] for v in mk.values()])), float(np.median([v[1] for v in mk.values()]))
    for a_, zoom in ((ax0, False), (ax, True)):
        for i, c in enumerate(leads):
            y0 = -2.4 * i
            a_.plot(t, y0 + np.array([float(r[c]) for r in rd]), color=S.INK, lw=0.9)
            if zoom:
                on, off = mk[c[5:]]
                for x in (on, off):
                    a_.plot([x, x], [y0 - 0.9, y0 + 0.9], color=S.MUTED, lw=1.6, solid_capstyle="butt")
        if zoom:
            for x in (xon, xoff):
                a_.axvline(x, color=S.INK, ls="--", lw=S.LW_REF)
            for x in (gon, goff):
                a_.axvline(x, color=S.OSET_BLUE, lw=S.LW_DATA)
        a_.set_yticks([-2.4 * i for i in range(len(leads))])
        a_.set_yticklabels([c[5:].upper() for c in leads])
        a_.tick_params(axis="y", length=0)
        a_.spines["left"].set_visible(False)
        a_.set_xlabel("time from the R peak of lead II (ms)")
    ax0.set_xlim(t[0], t[-1])
    ax.set_xlim(-90, 110)
    S.panel_title(ax0, "One beat, four of the 12 leads", "a")
    S.panel_title(ax, "The QRS complex: L, X and G", "b")
    keys = [Line2D([], [], color=S.MUTED, lw=1.6, label="L: one lead's human annotation (QRS onset, end)"),
            Line2D([], [], color=S.INK, lw=S.LW_REF, ls="--",
                   label=f"X: earliest onset, latest end over the 12 leads ({xon:+.0f}, {xoff:+.0f} ms)".replace("-", "−")),
            Line2D([], [], color=S.OSET_BLUE, lw=S.LW_DATA,
                   label="G: a method's one global point (drawn at the median of the lead marks)")]
    S.bottom_legend(fig, keys, ncol=1)
    S.save(fig, path, CONVENTIONS_CLAIM)
    return xon, xoff


# ------------------------------------------------------------------------- bias-SD planes (the LEADERBOARD)
def _plane_figure(path, ps, panel, handles, title, ncol=4):
    """A grid of bias-SD planes; panel(ax, p, i) draws one and returns its notes; the legend in a free cell or
    below. Returns the notes per panel, for the caption."""
    nrow = math.ceil(len(ps) / ncol)
    free = nrow * ncol > len(ps)
    pw = S.DOUBLE_IN / ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(S.DOUBLE_IN, nrow * pw * 1.02 + (0.2 if free else 0.9)),
                             squeeze=False)
    axes = list(axes.flat)
    notes = []
    for i, (ax, p) in enumerate(zip(axes, ps)):
        nn = panel(ax, p, i)
        notes += [f"{S.LETTERS[i]} ({D.FP_NAME[p]}): {x}" for x in nn]
    if free:
        for ax in axes[len(ps) + 1:]:
            ax.axis("off")
        S.legend_cell(axes[len(ps)], handles)
    else:
        S.bottom_legend(fig, handles, ncol=2)
    S.save(fig, path, title)
    return notes


def _pts_of(rows, keys, meth=None):
    out = {}
    for k in keys:
        r = rows.get(k)
        if r is not None and D.finite(r.get("err_mean", math.nan)):
            out[(meth or {}).get(k, M[k])] = _pt(r, k.endswith("crossfit"))
    return out


def fig_plane_competitors(path, ref, nk):
    """Bias-SD planes of a reference (the LEADERBOARD): the fusion of this reference, OSET wavedet, ecg-kit
    wavedet, the NK2 variant of the rule and ECGDeli; the other reference as a dashed line; on 12SL's plane the
    Uni-G − 12SL point."""
    db, ps = PLANE_OF[ref]
    rows = block(db)
    keys = competitor_keys(ref, nk)
    meth = {k: (nk_method(nk) if k == nk else M[k]) for k in keys}
    lev = SD_LEVEL[db]
    if not any((k, p) in rows for k in keys for p in ps):
        raise D.NotAvailable(f"the bias-SD planes against {WHO.get(ref, ref)}")

    def panel(ax, p, i):
        pts = _pts_of({k: rows.get((k, p)) for k in keys}, keys, meth)
        if ref == "12sl" and p in UNIG_VS_12SL:
            _, mu, sd, _ = UNIG_VS_12SL[p]
            pts[UNIG_M] = (mu, mu, mu, sd, sd, sd, False)
        arcs = [(IOBS[p][0], "")] if ref == "cardiologists" and p in IOBS else []
        nn = S.bias_spread(ax, pts, [], title=D.FP_NAME[p], arcs=arcs, letter=S.LETTERS[i],
                           xmarks=[(other_reference(ref, p), OTHER_NAME[ref])])
        ax.set_ylabel(f"SD {lev} (ms)")
        return nn

    handles = [S.handle(meth[k], half=k.endswith("crossfit")) for k in keys if any((k, p) in rows for p in ps)]
    if ref == "12sl":
        handles.append(S.handle(UNIG_M))
    where = "where 12SL lies" if ref == "cardiologists" else "where the human annotations lie"
    handles.append(Line2D([], [], color=S.INK, lw=S.LW_REF, ls="--", label=f"{where} (mean offset)"))
    if ref == "cardiologists":
        handles.append(Line2D([], [], color=S.INK, lw=S.LW_REF, ls=(0, (4, 2)), label="q1c−q2c SD (QTDB)"))
    handles.append(Line2D([], [], color="#bdbdbd", lw=0.5, ls=":", label="iso-RMS"))
    return _plane_figure(path, ps, panel, handles, None)


def fig_q1_plane_all(path):
    """Every method on every measure (the leaderboard): one figure per database."""
    notes = {}
    for db, ps in (("ludb", MASTER), ("qtdb", MASTER), ("ptbxl", ["Pdur", "PR", "QRSdur", "QT"])):
        rows = block(db)
        if not any((k, p) in rows for k in PAGE_METHODS for p in ps):
            continue

        def panel(ax, p, i, db=db, rows=rows):
            keys = [k for k in PAGE_METHODS if (k, p) in rows]
            pts = _pts_of({k: rows.get((k, p)) for k in keys}, keys)
            arcs = [(IOBS[p][0], "")] if db == "qtdb" and p in IOBS else []
            bulk = [m for m in pts if m.key in BULK]
            nn = S.bias_spread(ax, pts, [], title=D.FP_NAME[p], arcs=arcs, bulk=bulk, letter=S.LETTERS[i],
                               rms_labels=False)
            ax.set_ylabel(f"SD {SD_LEVEL[db]} (ms)")
            return nn

        shown = [k for k in PAGE_METHODS if any((k, p) in rows for p in ps)]
        handles = [S.handle(M[k], half=k.endswith("crossfit")) for k in shown]
        f = path.with_name(f"{path.stem}_{db}.png")
        notes[db] = (f, _plane_figure(f, ps, panel, handles, None))
    if not notes:
        raise D.NotAvailable("the bias-SD planes of every method")
    return notes


def fig_q3(path):
    """Arrows on the bias-SD plane from OSET per-beat median to each fusion, on the same records (LEADERBOARD)."""
    rows, cf = block("ludb"), SCORES["crossfit"]
    pbm200 = S.Method("pbm200", f"OSET per-beat median ({nrec_of('crossfit')} records)", "comp", "D")

    def panel(ax, p, i):
        pts = _pts_of({k: rows.get((k, p)) for k in (REF, "bayes")}, [REF, "bayes"])
        pts[pbm200] = _pt(cf[(REF, p)], True)
        pts[M[FUS["cardiologists"]]] = _pt(cf[(FUS["cardiologists"], p)], True)
        nn = S.bias_spread(ax, pts, [(M[REF], M["bayes"]), (pbm200, M[FUS["cardiologists"]])], title=D.FP_NAME[p],
                           letter=S.LETTERS[i], rms_labels=False)
        ax.set_ylabel("SD over beats (ms)")
        return nn

    n1, n2 = nrec_of("ludb"), nrec_of("crossfit")
    handles = [S.handle(M[REF], label=f"OSET per-beat median ({n1} records)"),
               S.handle(M["bayes"], label=f"OSET fusion (12SL) ({n1} records)"),
               S.handle(pbm200, half=True), S.handle(M[FUS["cardiologists"]], half=True,
                                                       label=f"OSET fusion (human annotations) † ({n2})"),
               Line2D([], [], color=S.MUTED, lw=S.LW_ERR, label="arrow: from input to fusion, same records")]
    _plane_figure(path, STORY_PLANE, panel, handles, None)


def ladder_counts():
    """{db: {key: (lower, higher, measures)}}: the paired ΔRMS CI below / above 0 (Holm-adjusted where stored)."""
    out = {}
    for db, (fus, ps) in ladder_rows().items():
        out[db] = {}
        for k in ("ecgkit_wavedet", "wavedet", fus):
            b = w = 0
            for p in ps:
                # the fusion where it is the reference row: per-beat median − fusion, reversed (``vs``)
                r = vs(db, fus, p) if k == fus and ladder_base(db) == fus else _ladder_row(db, fus, k, p)
                b += rms_gain(r)
                w += D.finite(r.get("d_rms_low", math.nan)) and r["d_rms_low"] > 0
            out[db][k] = (b, w, len(ps))
    return out


def fig_ladder(path):
    """The stored paired ΔRMS against OSET per-beat median of ecg-kit wavedet, OSET wavedet and the fusion of each
    reference (LEADERBOARD): one figure per reference, one panel per measure."""
    c = ladder_counts()
    lf, pf = c["ludb"]["bayes_cardiologists_crossfit"], c["ptbxl"]["bayes"]
    lw, pw = c["ludb"]["wavedet"], c["ptbxl"]["wavedet"]
    pb = ladder_base("ptbxl")
    title = (f"The paired ΔRMS of the fusion against OSET per-beat median is below 0 on {lf[0]} of {lf[2]} measures "
             f"against human annotations and {pf[0]} of {pf[2]} against 12SL")
    LADDER_NOTE["text"] = (f" OSET wavedet's paired ΔRMS against OSET per-beat median is below 0 on {lw[0]} of "
                           f"{lw[2]} measures against human annotations; against 12SL, against {short(pb)}, it is "
                           f"above 0 on {pw[1]} of {pw[2]}.")
    rung = {"ecgkit_wavedet": "ecg-kit wavedet", "wavedet": "OSET wavedet",
            "bayes_cardiologists_crossfit": "OSET fusion (card.) †", "bayes": "OSET fusion (12SL)",
            REF: "OSET per-beat median"}
    files = []
    for db, (fus, ps) in ladder_rows().items():
        keys = ladder_keys(db, fus)
        base = ladder_base(db)
        ncol = 3
        nrow = math.ceil(len(ps) / ncol)
        fig, axes = plt.subplots(nrow, ncol, figsize=(S.DOUBLE_IN, nrow * 1.05 + 0.5), squeeze=False)
        axes = list(axes.flat)
        for i, (ax, p) in enumerate(zip(axes, ps)):
            vals = {}
            for k in keys:
                r = _ladder_row(db, fus, k, p)
                sig = rms_gain(r) or (D.finite(r.get("d_rms_low", math.nan)) and r["d_rms_low"] > 0)
                vals[(rung[k], k)] = (r["d_rms_vs_default"], r["d_rms_low"], r["d_rms_high"], sig)
            lo = min(min(v[1], v[0]) for v in vals.values())
            hi = max(max(v[2], v[0]) for v in vals.values())
            pad = 0.15 * (max(hi, 0) - min(lo, 0) or 1.0)
            S.dodged_rows(ax, [rung[k] for k in keys], [M[k] for k in keys], vals,
                          (min(lo, 0) - pad, max(hi, 0) + pad), log=False, center_line=0.0, spread=0.0,
                          xlabel=f"ΔRMS vs {short(base)} (ms)", title=D.FP_NAME[p], show_labels=i % ncol == 0,
                          letter=S.LETTERS[i])
            ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=4, steps=[1, 2, 5, 10]))
        for ax in axes[len(ps):]:
            ax.axis("off")
        S.bottom_legend(fig, [Line2D([], [], color=S.INK, lw=S.LW_REF, label=f"0: {short(base)}, same records"),
                              Line2D([], [], ls="", marker="o", ms=S.MS, color=S.INK, mec="white", alpha=0.35,
                                     label="faded: the paired 95 % CI includes 0")], ncol=2)
        f = path.with_name(f"{path.stem}_{db}.png")
        S.save(fig, f, None)
        files.append((db, f))
    return title, files


def fig_robust(path):
    """Noise stress test (LEADERBOARD): found rate and mean |error| against each method's own clean point."""
    rows = D.nstdb_fp()
    keys = [k for k in ROBUST_KEYS if any(r["method"] == k for r in rows)]   # the methods the run scored
    best = robust_best()
    if best["qrs_onset"][0] != best["t_offset"][0]:
        title = "At 12 dB SNR the method with the lowest mean |error| to its own clean point differs between points"
    else:
        title = (f"At 12 dB SNR {M[best['qrs_onset'][0]].short} has the lowest mean |error| to its own clean point "
                 "at both points")
    fig, axes = plt.subplots(2, 2, figsize=(S.DOUBLE_IN, 4.6))
    for i, p in enumerate(("qrs_onset", "t_offset")):
        for j, what in enumerate(("found", "mae")):
            ax = axes[i, j]
            series = []
            for k in keys:
                rr = sorted((r for r in rows if r["method"] == k and r["point"] == p and r["part"].endswith("dB")),
                            key=lambda r: float(r["snr_db"]))
                if not rr:
                    continue
                x = [float(r["snr_db"]) for r in rr]
                if what == "found":
                    y = [100 * D.num(r["tp"]) / D.num(r["reference_points"]) for r in rr]
                    series.append((M[k], x, y, y, y))
                else:
                    series.append((M[k], x, [D.num(r["err_mae"]) for r in rr], [D.num(r["ci_mae_low"]) for r in rr],
                                   [D.num(r["ci_mae_high"]) for r in rr]))
            S.curves_vs_snr(ax, series, "found (% of clean points)" if what == "found" else "mean |error| (ms)",
                            f"{D.FP_NAME[p]}: {'found rate' if what == 'found' else 'mean |error| to its clean point'}",
                            letter=S.LETTERS[2 * i + j])
            ax.set_xticks([-6, 0, 6, 12, 18, 24])
            ax.set_xticklabels(["−6", "0", "6", "12", "18", "24"])
            ax.set_xlim(-8, 26)
    S.bottom_legend(fig, [S.handle(M[k], ls="-", big=False) for k in keys], ncol=4)
    S.save(fig, path, title)
    return title


def fig_agreement(path, db, p, keys=None, title=None):
    """Scatter and Bland-Altman pairs of measure p on `db`, one column per method (the headline columns unless
    `keys`), one point per record; returns (lowest-RMS external, lowest-RMS component, records of the first column)."""
    if keys is None:
        keys, ext, comp = headline_columns(db, p)
    else:
        ext = comp = None
    name, ref_name = label_of(db, p)
    iob = None
    if db == "qtdb" and p in IOBS:
        sd, _, pairs, recs = IOBS[p]
        iob = (sd, f"±1.96 × q1c−q2c SD ({recs} records / {pairs} pairs)")
    cols = record_columns(db, p, keys)
    S.agreement_grid(path, name, ref_name, cols, interobserver=iob, title=title, level="over records")
    return ext, comp, cols[0][2].size


def fig_timing(path):
    t = D.timing()
    f = 3600 / D.json_file("config/protocol.json")["window_s"]  # records per hour of ECG
    keys = [k for k in ("wavedet", "lsim", "per_beat_median", "average", "bayes") if k in t]
    fig, ax = plt.subplots(figsize=(S.DOUBLE_IN, 2.2))
    for i, k in enumerate(keys):
        y = len(keys) - 1 - i
        r = t[k]
        ax.plot([f * r["q25_s"], f * r["q75_s"]], [y, y], color=M[k].color, lw=4.2, alpha=0.45, solid_capstyle="butt")
        ax.plot(f * r["median_s"], y, ls="", **S.mstyle(M[k]))
        ax.text(f * r["q75_s"] * 1.12, y, f"{f * r['median_s'] / 60:.1f} min", va="center", fontsize=S.FS_NOTE)
    ax.set_xscale("log")
    ax.set_xlim(20, 3e4)
    ax.set_xticks([30, 60, 300, 600, 1800, 3600, 7200])
    ax.set_xticklabels(["30 s", "1 min", "5 min", "10 min", "30 min", "1 h", "2 h"])
    ax.minorticks_off()
    ax.set_yticks(range(len(keys)))
    ax.set_yticklabels([M[k].short for k in reversed(keys)])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(f"run time per hour of 12-lead ECG (log; median and interquartile range, {f:.0f} × a record)")
    ax.grid(axis="y", color=S.GRID, lw=0.5)
    S.save(fig, path, None)


def fig_measure(path, p):
    """Report figure of one measure on LUDB across: mean ± SD and Se, one row a method (error-interval charts)."""
    rows = block("ludb")
    keys = [k for k in M if (k, p) in rows and D.finite(rows[(k, p)]["err_mean"])]
    has_se = D.finite(rows[(REF, p)].get("se_cse", math.nan))  # peaks and intervals have no CSE tolerance
    fig, axes = plt.subplots(1, 2 if has_se else 1, figsize=(S.DOUBLE_IN, 0.17 * len(keys) + 0.9), squeeze=False,
                             width_ratios=[1.6, 1] if has_se else [1])
    rr = [_row(M[k], name_of(k, False).split(" (cal.")[0], rows[(k, p)]) for k in keys]
    S.error_interval(axes[0, 0], rr, xlabel=f"{D.FP_NAME[p]}, method − human annotations (ms)", title="Mean ± SD",
                     letter="a")
    if has_se:
        cx = axes[0, 1]
        tol = rows[(REF, p)]["cse_tolerance_ms"]
        vals = {(k, k): (100 * rows[(k, p)]["se_cse"], 100 * rows[(k, p)]["se_cse_low"],
                         100 * rows[(k, p)]["se_cse_high"], se_gain(rows[(k, p)]) or k == REF) for k in keys}
        S.dodged_rows(cx, keys, [M[k] for k in keys], {(k, k): v for (k, _), v in vals.items()}, (0, 100),
                      log=False, spread=0.0, show_labels=False, xlabel=f"within ±{tol:g} ms (CSE), % of beats",
                      title="Se within the CSE tolerance", letter="b")
    S.save(fig, path, None)


def fig_se_stored(path):
    """Stored Se within the CSE tolerance per point and method, with its CI (one panel per point, own scale)."""
    keys = ["wavedet", "per_beat_median", "bayes", "bayes_cardiologists_crossfit", "ecgkit_wavedet", "neurokit_cwt"]
    rows = block("ludb")
    fig, axes = plt.subplots(1, 5, figsize=(S.DOUBLE_IN, 2.3))
    for i, (ax, p) in enumerate(zip(axes, POINTS5)):
        cse = rows[(REF, p)]["cse_tolerance_ms"]
        for j, k in enumerate(keys):
            r = rows[(k, p)]
            x = j - (len(keys) - 1) / 2
            ax.plot([x, x], [100 * r["se_cse_low"], 100 * r["se_cse_high"]], color=M[k].color, lw=S.LW_ERR)
            ax.plot(x, 100 * r["se_cse"], ls="", **S.mstyle(M[k], faded=k != REF and not se_gain(r)))
        ax.set_xticks([])
        ax.set_xlim(-len(keys) / 2, len(keys) / 2)
        S.panel_title(ax, f"{SHORT[p]} (±{cse:g} ms)", S.LETTERS[i])
        ax.grid(axis="y", color=S.GRID, lw=0.5)
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=4))
        if i == 0:
            ax.set_ylabel("Se within the CSE tolerance (%)")
    handles = [S.handle(M[k]) for k in keys]
    handles.append(Line2D([], [], ls="", marker="o", color=S.INK, mec="white", ms=S.MS, alpha=0.35,
                          label="faded: the paired 95 % CI includes 0"))
    S.bottom_legend(fig, handles, ncol=4)
    S.save(fig, path, None)
