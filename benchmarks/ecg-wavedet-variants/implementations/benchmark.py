"""Two implementations of wavedet on the same beats: OSET's reimplementation against the original ecg-kit 1.0 code.

    python -m benchmarks.ecg_wavedet_variants.implementations --run RUN_DIR [--test-run SEALED_RUN_DIR] [--out DIR]

OSET's wavedet (oset.ecg.delineation.ecg_delineate_wavedet, method ``wavedet``) is a reimplementation for OSET
inspired by the ecg-kit code and the authors' published papers; it is not the reference design or a reference
implementation of wavedet. The original is ecg-kit 1.0's MATLAB code (benchmarks/common/external; methods
``ecgkit_wavedet``, on the signal as recorded, and ``ecgkit_wavedet_baseline``, after the median baseline removal).
This benchmark asks whether the reimplementation is at least as accurate as the original, and how often the two put
a mark at the same place.

Input: a run folder of the archive (benchmarks/common/archive.py), read only; nothing is delineated again. The
errors are those of the fiducial-point benchmarks of the run (per_beat tables, the matched pairs, error = method −
reference, ms): LUDB across the 12 leads and QTDB (q1c) on their validation lists, PTB-XL against GE 12SL and
against Uni-G on the list the run scored (fold 9 in a validation run). With --test-run, a sealed run (the run that
scored the locked PTB-XL test list, fold 10) gives the PTB-XL test rows beside the validation rows; it is refused
while config/splits/ptbxl_patient_v2.json still has test_locked true.

Statistics, per database, point and ecg-kit variant, on the keys both implementations score (benchmarks.common.stats,
``paired``): Δ = OSET − ecg-kit of the RMS, the SD, the |robust bias| and the robust SD, with the 95 % percentile
intervals of the bootstrap (records resampled; PTB-XL: patients, records.csv patient_id), not adjusted for the
number of comparisons; the wording "lower by X ms (95 % CI a to b ms)" or "no difference detected" (stats.verdict). The
agreement of the two implementations, on the same keys: the difference of their marks (OSET − ecg-kit, ms, the
difference of the errors), its median absolute value and the shares within half a sample (the same sample) and
within 10 ms; and the keys only one of them scores (a mark the other misses or puts beyond the pairing tolerance).

Pre-registered for the PTB-XL test list (benchmarks/PROTOCOL.md, "ecg-wavedet-variants"): Δ RMS of OSET's wavedet −
ecg-kit wavedet as recorded, for the PR, P, QRS and QT intervals against 12SL and against Uni-G, patient-clustered
intervals; the baseline-removed variant beside it where the run holds it. (The pre-registration named a step-down
adjustment within each reference, over its 4 measures; since protocol_version 3 the suite reports unadjusted 95 %
intervals, here too: benchmarks/PROTOCOL.md, "The locked test".)

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import json
import sys
import time
from pathlib import Path

import matplotlib
import matplotlib.ticker
import numpy as np

from benchmarks.common import config, metadata, report, splits, stats
from benchmarks.ecg_fiducial_points import archive_analyses as AA

APP = "ecg-wavedet-variants"
BENCH = "implementations"
MODULE = f"benchmarks.ecg_wavedet_variants.{BENCH}"
TITLE = "OSET wavedet against the original ecg-kit wavedet"
OSET = "wavedet"
ECGKIT = ("ecgkit_wavedet", "ecgkit_wavedet_baseline")
LABEL = {"wavedet": "OSET wavedet", "ecgkit_wavedet": "ecg-kit wavedet",
         "ecgkit_wavedet_baseline": "ecg-kit wavedet, baseline removed"}
#: (fiducial-point benchmark, condition, database, scored list (split, list) or None: every record, title)
SCENARIOS = (("ludb_across", "across", "ludb", ("ludb", "validation"), "LUDB, human annotations"),
             ("qtdb", "q1c", "qtdb", ("qtdb", "validation"), "QTDB, human annotations (q1c)"),
             ("ptbxl_12sl", "12sl", "ptbxl", None, "PTB-XL, GE 12SL"),
             ("ptbxl_unig", "unig", "ptbxl", None, "PTB-XL, Uni-G"))
POINTS = ("p_onset", "p_offset", "qrs_onset", "qrs_offset", "t_offset", "PR", "Pdur", "QRSdur", "QT")
POINT_NAME = {"p_onset": "P onset", "p_offset": "P end", "qrs_onset": "QRS onset", "qrs_offset": "QRS end",
              "t_offset": "T end", "PR": "PR interval", "Pdur": "P duration", "QRSdur": "QRS duration",
              "QT": "QT interval"}
#: the pre-registered test measures (PROTOCOL.md)
TEST_POINTS = ("PR", "Pdur", "QRSdur", "QT")
NEAR_MS = 10.0                  # ms: the 'within 10 ms' share of the agreement table (descriptive)


def records_info(rd):
    """{record: records.csv row} of the run (the PTB-XL patient ids, the list memberships)."""
    return {(r["database"], r["record"]): r for r in AA.read_csv(Path(rd) / "records.csv")}


def scored(rec_row, lst):
    """The record is in the list `lst` (split, list) of records.csv's lists column."""
    return lst is None or f"{lst[0]}/{lst[1]}" in (rec_row.get("lists") or "").split(";")


def load(rd, bench, cond, db, lst):
    """({method: {point: {key: (record, error)}}}, {record: patient}) of the scenario, the scored records only."""
    scen = {k: v for k, v in AA.load_scenarios(rd).items() if v["benchmark"].endswith(f"/{bench}")
            and v["condition"] == cond}
    errs = AA.load_errors(rd, bench, set(scen))
    info = records_info(rd)
    out = {}
    for ev in errs.values():
        for m, kv in ev.items():
            if m not in (OSET, *ECGKIT):
                continue
            for key, v in kv.items():
                if scored(info.get((db, v[0]), {}), lst):
                    out.setdefault(m, {}).setdefault(key[3], {})[key] = v
    clusters = AA.patient_clusters({v[0] for p in out.get(OSET, {}).values() for v in p.values()},
                                   {r: row for (d, r), row in info.items() if d == db}) if db == "ptbxl" else None
    return out, clusters


def agreement(a, b, fs_hz):
    """The agreement of two implementations on their common keys: n, median |Δ mark| (ms), share within half a
    sample, share within NEAR_MS, and the keys only a / only b scores."""
    keys = sorted(set(a) & set(b))
    d = np.abs(np.asarray([b[k][1] - a[k][1] for k in keys], float))
    half = 500.0 / fs_hz
    return {"n": len(keys), "median_abs_ms": float(np.median(d)) if d.size else float("nan"),
            "same_sample": float(np.mean(d < half)) if d.size else float("nan"),
            "within_10ms": float(np.mean(d <= NEAR_MS)) if d.size else float("nan"),
            "only_ecgkit": len(set(a) - set(b)), "only_oset": len(set(b) - set(a))}


def fs_of(rd, db):
    """The sampling frequency (Hz) of the database's records in the run (records.csv fs_Hz; the first)."""
    for (d, _), r in records_info(rd).items():
        if d == db and r.get("fs_Hz"):
            return float(r["fs_Hz"])
    return float("nan")


def score(rd, part, nb, seed, scenarios=SCENARIOS, points=POINTS):
    """The rows of scores.csv of the run `rd` (`part`: 'validation' or 'test'), one per scenario, point and
    ecg-kit variant (unadjusted 95 % intervals)."""
    rows = []
    for bench, cond, db, lst, title in scenarios:
        errs, clusters = load(rd, bench, cond, db, lst)
        if OSET not in errs:
            continue
        fs = fs_of(rd, db)
        for v in ECGKIT:
            if v not in errs:
                continue
            for p in points:
                a, b = errs[v].get(p, {}), errs[OSET].get(p, {})
                if not (a and b):
                    continue
                q = stats.paired(a, b, nb, seed, clusters=clusters)
                row = {"part": part, "scenario": bench, "condition": cond, "database": db, "title": title,
                       "list": f"{lst[0]}/{lst[1]}" if lst else ("ptbxl_patient_v2/" + part),
                       "unit": "patient" if clusters else "record", "point": p, "oset": OSET, "ecgkit": v,
                       "rms_oset": q["rms_b"], "rms_ecgkit": q["rms_a"], "_q": q, **agreement(a, b, fs)}
                rows.append(row)
    for r in rows:
        q = r.pop("_q")
        r.update(AA.paired_row(q))
        r["common_units"] = q.get("clusters") or q["records"]
    return rows


#: the stored Martínez-protocol benchmark of the run (QTDB, single lead, R peaks given): its variants, in order
MARTINEZ_BENCH = "wavedet_martinez"
MARTINEZ_VARIANTS = (("ecgkit_wavedet", "ecg-kit 1.0, as recorded"),
                     ("faithful_raw", "OSET, every change off, as recorded"),
                     ("ecgkit_wavedet_baseline", "ecg-kit 1.0, baseline removed"),
                     ("faithful", "OSET, every change off, baseline removed"),
                     ("port", "OSET, with its changes, baseline removed"))
#: (ecg-kit variant, OSET variant with every change off) on the same input
MARTINEZ_PAIRS = (("ecgkit_wavedet", "faithful_raw"), ("ecgkit_wavedet_baseline", "faithful"))
MARTINEZ_POINTS = ("p_onset", "p_peak", "p_offset", "qrs_onset", "qrs_offset", "t_peak", "t_offset")
POINT_NAME.update({"p_peak": "P peak", "t_peak": "T peak"})
ECGKIT_URL = "https://github.com/marianux/ecg-kit"


def changes():
    """[(parameter, what ecg-kit 1.0 does, what OSET does)] of oset_wavedet's DEFAULTS, read from the comments
    that document each change in its source (the single place they are written; third_party/wavedet)."""
    import importlib.util
    spec = importlib.util.find_spec("oset_wavedet")
    if spec is None or not spec.origin:
        return []
    src = (Path(spec.origin).parent / "ecg_delineate_wavedet.py").read_text().splitlines()
    out, note, on = [], [], False
    for ln in src:
        t = ln.strip()
        if t.startswith("# Fixes of the original"):
            on = True
            continue
        if not on:
            continue
        if t.startswith("}"):
            break
        if t.startswith("#"):
            note.append(t.lstrip("# ").strip())
        elif t.startswith('"') and ":" in t:
            key = t.split('"')[1]
            text = " ".join(note)
            orig, _, fix = text.partition("; fixed: ") if "; fixed: " in text else (text, "", "")
            if not fix and "; " in text:            # the additions (no ecg-kit behavior is replaced)
                orig, _, fix = text.partition("; ")
            out.append((key, orig.strip(), fix.strip()))
            note = []
    return out


def martinez(rd):
    """The Martínez-protocol rows of the run (QTDB, every q1c beat, the better lead) per variant and point:
    {variant: {point: scores.csv row}}, and the agreement of each (ecg-kit, OSET with every change off) pair on
    the same single-lead keys: {(ecg-kit, OSET): {point: (keys, share identical)}}; ({}, {}) when absent."""
    from benchmarks import legacy_name
    sc = None
    for app in ("ecg-fiducial-points", legacy_name("ecg-fiducial-points")):
        f = Path(rd) / "results" / app / MARTINEZ_BENCH / "scores.csv"
        if f.is_file():
            sc = AA.read_csv(f)
            break
    if sc is None:
        return {}, {}
    rows = {}
    for r in sc:
        if r["lead"] == "best":
            rows.setdefault(r["variant"], {})[r["point"]] = r
    scen = {k for k, v in AA.load_scenarios(rd).items() if v["benchmark"].endswith(f"/{MARTINEZ_BENCH}")}
    errs = {m: ev for e in AA.load_errors(rd, MARTINEZ_BENCH, scen).values() for m, ev in e.items()}
    agree = {}
    for a, b in MARTINEZ_PAIRS:
        if a not in errs or b not in errs:
            continue
        ea = {k: v for k, v in errs[a].items() if k[2] != "best"}
        eb = {k: v for k, v in errs[b].items() if k[2] != "best"}
        for p in MARTINEZ_POINTS:
            keys = [k for k in ea if k[3] == p and k in eb]
            same = sum(abs(ea[k][1] - eb[k][1]) < 1e-6 for k in keys)
            agree.setdefault((a, b), {})[p] = (len(keys), same / len(keys) if keys else float("nan"))
    return rows, agree


MART = {"v": ({}, {})}


def changes_md(start):
    """The section on OSET's changes: their list, then the reproduction of ecg-kit with every change off and the
    effect of the changes, on the Martínez-protocol run (``martinez``); `start`: the results of the run."""
    ch = changes()
    rows, agree = start
    out = ["## OSET's reimplementation and the original ecg-kit code", "",
           ("wavedet is the delineator of Martínez et al. (IEEE TBME 2004, "
            "[doi:10.1109/TBME.2003.821031](https://doi.org/10.1109/TBME.2003.821031)); the code compared here is "
            "its reference implementation in ecg-kit 1.0 (Demski and Llamedo Soria, J. Open Res. Softw. 2016, "
            f"[doi:10.5334/jors.86](https://doi.org/10.5334/jors.86); [{ECGKIT_URL}]({ECGKIT_URL})). Each change "
            "of OSET's reimplementation (`third_party/wavedet/`) is a parameter, on by default; "
            "`params.faithful = true` turns every one of them off and restores ecg-kit's behavior. The list below "
            "is read from the reimplementation's source, where each one is documented next to its parameter, with "
            "the ecg-kit file and line it concerns; the tables after it show what they change on QTDB.")]
    if ch:
        out += ["", f"**Table 1. The {len(ch)} changes of OSET's reimplementation, each switchable**", "",
                report.table(["Parameter", "ecg-kit 1.0", "OSET's reimplementation"],
                             [[f"`{k}`", o.replace("|", "\\|"), (f or "–").replace("|", "\\|")] for k, o, f in ch],
                             [None] * 3), ""]
    if not rows:
        return out + [("The run holds no Martínez-protocol results (wavedet_martinez); the comparison below is "
                       "not available."), ""]
    head = ["Point", *[lab for v, lab in MARTINEZ_VARIANTS if v in rows]]
    vs = [v for v, _ in MARTINEZ_VARIANTS if v in rows]
    body = []
    for p in MARTINEZ_POINTS:
        cells = [POINT_NAME[p]]
        for v in vs:
            r = rows[v].get(p)
            cells.append("–" if r is None else
                         f"{float(r['err_mean']):+.1f} ± {float(r['err_mean_within_sd']):.1f} "
                         f"(Se {100 * float(r['se']):.1f} %)")
        body.append(cells)
    out += [("**Table 2. With every change off, OSET's reimplementation gives ecg-kit's marks; its changes move "
             "mainly the T-wave marks (QTDB, every q1c beat, the protocol of Martínez et al. 2004)**"), "",
            report.table(head, body, [None] * len(head)), "",
            ("*Error, method − q1c annotation (ms): mean ± s (the average within-record SD, the paper's statistic) "
             "and Se (the share of annotations given a value), on the better of the two leads per point and beat "
             "(the paper's convention); single lead, the reference R peaks given, 250 Hz. Every QTDB record with q1c "
             "annotations (records seen during development): a check of the implementations, not a ranking. From "
             "the run's `wavedet_martinez` benchmark ([its report](../ecg-fiducial-points/wavedet_martinez/results/"
             "LATEST/report.md)).*"), ""]
    if agree:
        arow = []
        for (a, b), pts in agree.items():
            for p in MARTINEZ_POINTS:
                if p in pts:
                    n, sh = pts[p]
                    arow.append([dict(MARTINEZ_VARIANTS)[a], dict(MARTINEZ_VARIANTS)[b], POINT_NAME[p], n,
                                 f"{100 * sh:.2f} %"])
        out += ["**Table 3. The same marks, beat by beat: ecg-kit 1.0 against OSET with every change off**", "",
                report.table(["ecg-kit", "OSET", "Point", "Marks both give (single lead)", "Identical"], arow,
                             [None, None, None, "d", None]), "",
                ("*Per lead, beat and point, on the marks both give within the pairing tolerance, the share at "
                 "the same sample (the same single-lead input and the same R peaks).*"), ""]
    return out


def verdict(r, d="d_rms"):
    return stats.verdict(r[d], (r[f"{d}_low"], r[f"{d}_high"]))


def tables(rows):
    """The markdown of the accuracy and the agreement tables, per part and ecg-kit variant."""
    out = []
    for part in ("validation", "test"):
        for v in ECGKIT:
            rs = [r for r in rows if r["part"] == part and r["ecgkit"] == v]
            if not rs:
                continue
            word = "Unseen test set" if part == "test" else "Validation"
            out += [f"### {word}: OSET wavedet − {LABEL[v]}", "",
                    report.table(["Database", "Measure", "Pairs", "RMS OSET / ecg-kit (ms)", "Δ RMS (ms) [95 % CI]",
                                  "Δ RMS in words", "Δ SD (ms) [95 % CI]", "Same sample", "Within 10 ms",
                                  "Only ecg-kit / only OSET"],
                                 [[r["title"], POINT_NAME[r["point"]], r["common_pairs"],
                                   f"{r['rms_oset']:.1f} / {r['rms_ecgkit']:.1f}",
                                   f"{r['d_rms']:+.1f} [{r['d_rms_low']:+.1f}, {r['d_rms_high']:+.1f}]",
                                   report.bold(verdict(r), verdict(r) != "no difference detected"),
                                   f"{r['d_sd']:+.1f} [{r['d_sd_low']:+.1f}, {r['d_sd_high']:+.1f}]",
                                   f"{100 * r['same_sample']:.0f} %", f"{100 * r['within_10ms']:.0f} %",
                                   f"{r['only_ecgkit']} / {r['only_oset']}"] for r in rs], [None] * 10), ""]
    return out


def counts(rows, part, v="ecgkit_wavedet"):
    """(lower, higher, tied) counts of the Δ RMS verdicts of a part against variant v."""
    vs = [verdict(r) for r in rows if r["part"] == part and r["ecgkit"] == v]
    lo = sum(x.startswith("lower") for x in vs)
    hi = sum(x.startswith("higher") for x in vs)
    return lo, hi, len(vs) - lo - hi


def claim(rows):
    """The one-sentence result of the figure (validation, against ecg-kit as recorded; the test where present)."""
    out = []
    for part, word in (("validation", "validation"), ("test", "the unseen test set")):
        lo, hi, tie = counts(rows, part)
        if lo + hi + tie:
            out.append(f"on {word}, OSET's RMS is lower on {lo}, higher on {hi} and unresolved (interval includes 0) on {tie} of {lo + hi + tie} "
                       "measures")
    return ("Against the original ecg-kit wavedet (as recorded), " + "; ".join(out) + ".") if out else ""


#: the figures: (name, databases)
FIGURES = (("delta_rms_human", ("ludb", "qtdb")), ("delta_rms_ptbxl", ("ptbxl",)))
LABEL["ecgkit_wavedet"] = "ecg-kit wavedet, as recorded"
#: the row groups of a panel (top to bottom)
GROUPS = (("Boundaries", ("p_onset", "p_offset", "qrs_onset", "qrs_offset", "t_offset")),
          ("Intervals", ("PR", "Pdur", "QRSdur", "QT")))
DODGE = 0.17                    # rows: the vertical offset of the two ecg-kit variants of one measure
ROW_IN = 0.24                   # in: the height of one measure row
CUE_ROWS = 0.9                  # rows: the room above the first row for the reading of the axis
SIDE_MIN = 0.3                  # fraction of a panel's width kept on each side of 0
HEAD_IN = 0.95                  # in: the room of the titles, the axis label and the legend of one row of panels


def _panel(ax, rs, pts, xlim, show_labels, title, letter):
    """One forest panel: per measure, Δ RMS with its 95 % interval for each ecg-kit variant (the variant's own
    color and hollow marker of the pages; faded when the 95 % interval includes 0)."""
    from benchmarks.common import pagestyle as S
    n = len(pts)
    S.ref_line(ax, x=0)
    for r in rs:
        y = n - 1 - pts.index(r["point"]) + (DODGE if r["ecgkit"] == ECGKIT[0] else -DODGE)
        m = S.DELIN[r["ecgkit"]]
        sig = verdict(r) != "no difference detected"
        a = 1.0 if sig else 0.35
        ax.plot([r["d_rms_low"], r["d_rms_high"]], [y, y], color=m.color, lw=S.LW_ERR, alpha=a, zorder=3,
                solid_capstyle="butt")
        ax.plot(r["d_rms"], y, ls="", zorder=5, **S.mstyle(m, faded=not sig))
    # the groups: a light rule between boundaries and intervals
    k = sum(1 for p in pts if p in GROUPS[0][1])
    if 0 < k < n:
        ax.axhline(n - k - 0.5, color=S.GRID, lw=0.8, zorder=1)
    ax.set_xlim(*xlim)
    # the reading of the axis, on either side of the zero line, above the first row
    ytop = n - 0.4 + CUE_ROWS
    ax.set_ylim(-0.6, ytop)
    off = 0.015 * (xlim[1] - xlim[0])
    for x, ha, txt in ((-off, "right", r"$\leftarrow$ OSET's error smaller"),
                         (off, "left", r"ecg-kit's error smaller $\rightarrow$")):
        ax.text(x, n - 0.4 + CUE_ROWS / 2, txt, ha=ha, va="center", fontsize=S.FS_NOTE, color=S.MUTED)
    ax.set_yticks(range(n))
    ax.set_yticklabels([POINT_NAME[p] for p in reversed(pts)])
    ax.tick_params(axis="y", length=0, labelleft=show_labels)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]))
    ax.grid(axis="x", color=S.GRID, lw=0.5)
    ax.set_axisbelow(True)
    S.panel_title(ax, title, letter)


def _xlim(rows):
    """The x range of a panel: the intervals, padded, with at least SIDE_MIN of the width on each side of 0 (so
    that both readings of the axis have room and 0 is never at an edge)."""
    lo = min([r["d_rms_low"] for r in rows if np.isfinite(r["d_rms_low"])] + [0.0])
    hi = max([r["d_rms_high"] for r in rows if np.isfinite(r["d_rms_high"])] + [0.0])
    pad = 0.08 * (hi - lo or 1.0)
    lo, hi = lo - pad, hi + pad
    w = hi - lo
    side = SIDE_MIN / (1 - 2 * SIDE_MIN)
    lo, hi = min(lo, -side * max(hi, w * 0.5)), max(hi, side * max(-lo, w * 0.5))
    return lo, hi


def figure(rows, folder, name, dbs):
    """Δ RMS (OSET − ecg-kit) per measure. Human annotations: one panel per database. PTB-XL: one row of panels per
    reference, the validation list and the unseen test set side by side on a shared axis. None when the run holds
    no row of `dbs`."""
    import matplotlib.pyplot as plt

    from benchmarks.common import pagestyle as S
    rows = [r for r in rows if r["database"] in dbs]
    if not rows:
        return None
    pts = [p for p in POINTS if any(r["point"] == p for r in rows)]
    scen = [s for s in SCENARIOS if s[2] in dbs and any(r["scenario"] == s[0] for r in rows)]
    parts = [p for p in ("validation", "test") if any(r["part"] == p for r in rows)]
    word = {"validation": "Validation", "test": "Unseen test set"}
    if "ptbxl" in dbs:
        grid = [[(s, p) for p in parts] for s in scen]          # rows: references; columns: the lists
    else:
        grid = [[(s, "validation") for s in scen]]               # one row: the databases
    nr, nc = len(grid), len(grid[0])
    fig, axs = plt.subplots(nr, nc, figsize=(S.DOUBLE_IN, nr * (ROW_IN * len(pts) + 0.35) + HEAD_IN),
                            squeeze=False, sharey=True)
    k = 0
    for i, line in enumerate(grid):
        # one x axis per row of PTB-XL panels (validation and test compared on it); per panel for the databases
        lim_row = _xlim([r for r in rows if r["scenario"] == line[0][0][0]])
        for j, ((bench, _c, db, _l, title), part) in enumerate(line):
            rs = [r for r in rows if r["scenario"] == bench and r["part"] == part]
            ttl = f"{word[part]}: {title}" if "ptbxl" in dbs else title
            _panel(axs[i][j], rs, pts, lim_row if "ptbxl" in dbs else _xlim(rs), j == 0, ttl, S.LETTERS[k])
            k += 1
    for ax in axs[-1]:
        ax.set_xlabel("Δ RMS of the error, OSET wavedet − ecg-kit wavedet (ms)")
    handles = [S.handle(S.DELIN[v], label=LABEL[v]) for v in ECGKIT if any(r["ecgkit"] == v for r in rows)]
    handles.append(S.handle(S.DELIN[ECGKIT[0]], label="faded: no difference detected (95 % interval includes 0)", faded=True))
    S.bottom_legend(fig, handles, ncol=3)
    path = Path(folder) / "figures" / f"{name}.png"
    S.save(fig, path, title=None, pdf=True)
    return name


def figures(rows, folder):
    from benchmarks.common import pagestyle as S
    S.PROBLEMS.clear()
    out = [f for f in (figure(rows, folder, n, dbs) for n, dbs in FIGURES) if f]
    if S.PROBLEMS:
        raise SystemExit(f"{BENCH}: figure check failed: " + "; ".join(S.PROBLEMS))
    return out


def scope_claim(rows, part="validation", v="ecgkit_wavedet"):
    """'on X OSET's RMS is lower at a of n measures, higher at b' for each scenario of `rows` (one list part)."""
    out = []
    for bench, _c, _db, _l, title in SCENARIOS:
        vs = [verdict(r) for r in rows if r["scenario"] == bench and r["part"] == part and r["ecgkit"] == v]
        if not vs:
            continue
        lo, hi = sum(x.startswith("lower") for x in vs), sum(x.startswith("higher") for x in vs)
        name = title.split(",")[0] if "PTB-XL" not in title else "against " + title.split(", ")[1]
        txt = (f"lower at {lo} of {len(vs)} measures" if lo else f"no difference detected at any of {len(vs)} measures")
        out.append(f"{name}: {txt}" + (f", higher at {hi}" if hi else ""))
    return "; ".join(out)


def figure_md(rows, folder):
    """The two figures, each under its claim (bold, generated from the verdicts), with its caption."""
    test = any(r["part"] == "test" for r in rows)
    human = [r for r in rows if r["database"] in ("ludb", "qtdb")]
    ptb = [r for r in rows if r["database"] == "ptbxl"]
    common = ("Δ RMS = RMS of the error of OSET wavedet − RMS of the error of ecg-kit wavedet (ms), on the beats "
              "both score (error: method − reference), with its 95 % bootstrap interval; per measure, the two "
              "ecg-kit variants (as recorded; median baseline removed, 200 then 600 ms) one above the other. "
              "Hollow markers: ecg-kit is the external method; faded: the 95 % interval includes 0 (the intervals "
              "are not adjusted for the number of comparisons). Dashed line: no difference.")
    out = [("**How to read Figures 1 and 2.** Each row is one measure (a boundary, or an interval made of two "
           "boundaries). The marker is the difference of the RMS errors of the two implementations on the same beats, "
           "OSET's minus ecg-kit's, against the same reference; the line through it is its 95 % interval. If the two "
           "implementations were equally accurate, every marker would sit near the dashed zero line with its "
           "interval crossing it (drawn faded: no difference detected). A strong marker whose interval lies left of "
           "the line means OSET's error is smaller on that measure; right of it, ecg-kit's. The two markers of a row "
           "compare OSET with ecg-kit run on the signal as recorded (triangle) and after a median baseline removal "
           "(200 then 600 ms; hexagon), so that a difference due to the input alone can be told apart. "
           "The size of a difference is read against the errors themselves (the tables below give the RMS of both): "
           "a difference of 1 ms on an RMS of 20 ms is small."), ""]
    if human:
        out += [(f"**Figure 1. Against human annotations, OSET's wavedet RMS is never higher than the original's "
                 f"({scope_claim(human)}; as-recorded variant)**"), "",
                f"![Δ RMS against human annotations]({folder}/delta_rms_human.png)", "",
                (f"*{common} (a) LUDB, validation half (seen during development): 12 leads, 500 Hz, the "
                 "annotations taken across the leads, records resampled. (b) QTDB, validation half (seen): q1c, "
                 "2 leads, 250 Hz, records resampled. Each panel has its own scale.*"), ""]
    if ptb:
        lists = ("the validation list (fold 9) and the unseen test set (fold 10) side by side on a shared axis"
                 if test else "the validation list (fold 9, not seen during development)")
        claim_t = (f"validation: {scope_claim(ptb)}; unseen test set: {scope_claim(ptb, 'test')}" if test
                   else scope_claim(ptb))
        head = ("the two implementations differ by less than 1 ms in RMS on most intervals" if ptb_small(ptb)
                else "the RMS of the two implementations")
        out += [f"**Figure 2. Against GE 12SL and Uni-G on PTB-XL, {head} ({claim_t}; as-recorded variant)**", "",
                f"![Δ RMS on PTB-XL]({folder}/delta_rms_ptbxl.png)", "",
                (f"*{common} PTB-XL, {lists}: 500 Hz, one global value per record, patients resampled "
                 "(records.csv patient_id). One row per reference.*"), ""]
    return out


def ptb_small(rows):
    """Most as-recorded PTB-XL Δ RMS lie within ±1 ms (the claim of Figure 2, checked, never assumed)."""
    d = [abs(r["d_rms"]) for r in rows if r["ecgkit"] == ECGKIT[0]]
    return bool(d) and sum(x < 1.0 for x in d) > len(d) / 2


def chapter_block(rows, folder):
    """The generated block of the application chapter (README.md): the data splits, the claim, the figure and the
    tables, links relative to the application folder."""
    rel = f"{BENCH}/results/LATEST"
    return "\n".join(["## Data: training, validation and unseen test", "",
                      splits.markdown(splits.spec()["applications"][APP]), "",
                      "## Result", "", f"**{claim(rows)}**", "",
                      *figure_md(rows, "figures"), *tables(rows), *changes_md(MART["v"]),
                      f"The full report: [report.md]({rel}/report.md); the scores: [scores.csv]({rel}/scores.csv)."])


def portable_argv(argv):
    """The command line as recorded: a run folder named by its run id under $OSET_BENCH_ARCHIVE (no local path)."""
    out, nxt = [], False
    for a in argv:
        if nxt:
            sealed = Path(a).parent.name == "sealed"
            a = f"$OSET_BENCH_ARCHIVE/{'sealed/' if sealed else ''}{Path(a).name}"
        nxt = a in ("--run", "--test-run")
        out.append(a)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--run", default="", help="a run folder of the archive (default: the run being written)")
    ap.add_argument("--test-run", default="", help="the sealed run of the PTB-XL test list (once unlocked)")
    ap.add_argument("--out", default="", help="results root (default benchmarks/)")
    for flag in ("--workers", "--limit"):
        ap.add_argument(flag, default=None, help="accepted for run_all; unused (nothing is delineated)")
    ap.add_argument("--no-cache", action="store_true", help="accepted for run_all; unused")
    ap.add_argument("--allow-dirty", action="store_true", help="accepted for run_all; unused")
    args = ap.parse_args(argv)
    t0 = time.time()
    from benchmarks.common import archive
    rd = Path(args.run).expanduser() if args.run else archive.run_dir()
    if rd is None or not (Path(rd) / "manifest.json").is_file():
        print(f"{BENCH}: no run folder (--run RUN_DIR); skipped", file=sys.stderr)
        return None
    if AA.is_sealed(rd):
        raise SystemExit(f"{BENCH}: --run must be a validation run; give the sealed run as --test-run")
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    rows = score(rd, "validation", nb, seed)
    MART["v"] = martinez(rd)
    test_rd = None
    if args.test_run:
        test_rd = Path(args.test_run).expanduser()
        if config.split("ptbxl_patient_v2").get("test_locked"):
            raise SystemExit(f"{BENCH}: the PTB-XL test list is still locked (config/splits/ptbxl_patient_v2.json); "
                             "its rows are written once it has been scored and unlocked")
        rows += score(test_rd, "test", nb, seed, [s for s in SCENARIOS if s[2] == "ptbxl"], TEST_POINTS)
    if not rows:
        print(f"{BENCH}: the run holds no paired rows of {OSET} and ecg-kit; skipped", file=sys.stderr)
        return None
    folder = report.run_dir(APP, BENCH, args.out or None)
    figs = figures(rows, folder)
    man = json.loads((Path(rd) / "manifest.json").read_text())
    md = [f"# {TITLE}", "", (f"Generated by `python -m {MODULE}` from the run `{Path(rd).name}` (commit "
          f"{man.get('commit', man.get('oset_commit', '?'))})" + (f" and the sealed run `{test_rd.name}`" if test_rd
                                                                  else "") + "; nothing delineated again."), "",
          ("OSET's wavedet is a reimplementation for OSET inspired by the ecg-kit code and the authors' published "
           "papers; the reference design and implementation of wavedet are those of its authors and of ecg-kit "
           "(https://github.com/marianux/ecg-kit)."), "", "## Data", "", splits.markdown(["ludb", "qtdb", "ptbxl"]),
          "", "## Result", "", claim(rows), "", *figure_md(rows, "figures"), *tables(rows),
          *[ln.replace("](../ecg-fiducial-points/", "](../../../../ecg-fiducial-points/") for ln in changes_md(MART["v"])],
          "## Protocol", "", "Statistics, " + __doc__.split("Statistics,", 1)[1].split("The Open-Source", 1)[0].strip(),
          "",
          "## How to reproduce", "", f"`python -m {MODULE} --run RUN_DIR" + (" --test-run SEALED_RUN_DIR" if test_rd
                                                                            else "") + "`", ""]
    meta = metadata.build(APP, BENCH, ["ludb", "qtdb", "ptbxl"], {"oset": OSET, "ecgkit": list(ECGKIT)},
                          extra={"source_run": Path(rd).name, "test_run": test_rd.name if test_rd else None,
                                 "chapter": {"blocks": {"wavedet_implementations": chapter_block(rows, folder)},
                                             "figures": figs}},
                          argv=portable_argv(argv if argv is not None else sys.argv[1:]))
    folder = Path(folder)
    (folder / "report.md").write_text(report.define_unig(stats.unsigned_zero("\n".join(md).rstrip() + "\n")))
    report.write_scores(folder / "scores.csv", rows)
    meta = dict(meta, title=TITLE, headline=[claim(rows)],
                data_use=("validation (LUDB and QTDB seen during development; PTB-XL fold 9 not seen)"
                          + ("; test (PTB-XL fold 10)" if test_rd else "")),
                protocol_version=report.PROTOCOL_VERSION)
    metadata.write(folder / "metadata.json", meta)
    # (only this application's leaderboard and chapter: the other pages are the pages build's)
    report.write_leaderboards(args.out or None, apps=(APP,))
    print(f"{BENCH}: wrote {folder / 'report.md'} ({time.time() - t0:.0f} s)", file=sys.stderr)
    return rows


if __name__ == "__main__":
    main()

