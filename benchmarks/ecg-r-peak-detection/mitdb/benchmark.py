"""R-peak detection on the MIT-BIH arrhythmia database, scored beat by beat as in ANSI/AAMI EC57.

    python -m benchmarks.ecg_r_peak_detection.mitdb [--detectors all] [--workers N] [--limit N] [--no-cache] [--out DIR]
                                              [--allow-dirty]

Protocol:
- Records: five groups (config/splits/mitdb.json; review 8538c64, items 76 and 133): DS1 of de Chazal et al. 2004
  (development), DS2 (test), the non-paced records (DS1 + DS2), all records and the paced records. A group that holds
  a DS2 record is locked while the DS2 test list is (test_locked): its scores are withheld, never printed in part.
  The record counts are taken from the data.
- Reference: the cardiologists' beat labels (atr), AAMI classes N, S, V, F, Q.
- Scored span (bxb's defaults, switches of config/protocol.json): the first 5 minutes are a learning period
  (ec57_learning_period_s) and the ventricular flutter and fibrillation episodes are left out (ec57_exclude_vf);
  beats and detections in the excluded spans are not scored, and their counts are reported.
- Detection: overlap-and-discard 10 s windows over the whole record; matching one to one within 150 ms (EC57) by an
  optimal assignment (EC57 fixes the window; bxb pairs in time order, the optimal rule never pairs fewer beats).
- Metrics: Se, PPV, FN and FP per group; the class sensitivities count the missed beats of each class; the R-peak
  error of the matched beats; time per window.
- Literature: Martinez et al. 2004, Table II (no learning period, VF of 207 left out), beside each detector scored
  with the EC57 learning period and without it.
- Statistics: 95 % record-bootstrap intervals (records, not beats, are the unit: the beats of a record share its
  signal and its rhythm); paired bootstrap of each detector's Se and PPV against the pipeline (the reference row),
  Holm within each group's table and Benjamini-Hochberg across the groups. A Se or PPV is bold only when its paired
  interval excludes 0 above after Holm adjustment within the group's table (benchmarks/PROTOCOL.md). R timing: robust bias (median of the record
  medians) and robust SD (1.4826 × MAD of the record medians) beside the pooled mean and SD.

Revision History:
    2026: protocol_version 2: the five groups with the DS2 lock, the paired PPV, the bold rule, robust R timing

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import sys
import time

import matplotlib.pyplot as plt
import numpy as np

from benchmarks.common import archive, config, data, metadata, report, runner, stats, style
from benchmarks.ecg_fiducial_points import export as DX
from benchmarks.ecg_fiducial_points.literature import (
    MARTINEZ_2004_MITDB,
    MARTINEZ_2004_MITDB_BEATS,
    MARTINEZ_2004_REF,
    PAN_TOMPKINS_REF,
)
from benchmarks.ecg_r_peak_detection import detectors as D
from benchmarks.ecg_r_peak_detection import export as QX

MODULE = "benchmarks.ecg_r_peak_detection.mitdb"
TITLE = "R-peak detection: MIT-BIH arrhythmia database (cardiologists' beat labels, AAMI EC57)"
REF_DET = "pipeline"
DATA = """**MIT-BIH Arrhythmia Database** {version} ({licence}; {page}): {nrec} two-lead records of 30 min at 360 Hz
with the cardiologists' beat labels ({beats} beats of the AAMI classes). Groups: DS1 ({n1} records, development), DS2
({n2}, the test set), the {nnp} non-paced records (DS1 + DS2), all {nrec} records, and the {npaced} paced records
(in neither DS1 nor DS2). History: DS1: {hist1} DS2: {hist2}"""
LIMITS = """- The pairing rule is the optimal one-to-one assignment, not bxb's time-ordered rule; both use the EC57
  window of ±150 ms.
- The pipeline and the likelihood detector were developed with MIT-BIH results in view (see the history above), so
  the DS1 numbers are development numbers.
- peak_det_likelihood is the version with the multilead power-envelope peak search (OSET main 89b873e); an earlier
  defect moved its multilead peaks by half the peak-search window."""


def _task(rec, det, use_cache):
    return runner.cached("peaks", "mitdb", det, rec, lambda: D.raw_detections(rec, det, "mitdb"), use_cache)


def group_rows(res, recs, dets, cmp):
    """{detector: statistics} of one record group: counts, Se and PPV with their record-bootstrap intervals, the R
    timing statistics (error_stats, boot_error_ci), the class sensitivities and the paired comparison `cmp`."""
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    out = {}
    for d in dets:
        rr = [res[d][r] for r in recs if r in res[d]]
        tp, fn, fp = (np.asarray([x[k] for x in rr], float) for k in ("tp", "fn", "fp"))
        e = [v for x in rr for v in x["r_err"]]
        er = [r for r in recs if r in res[d] for _ in res[d][r]["r_err"]]
        cls = {}
        for c in D.CLASSES:
            t = np.asarray([x["cls"][c][0] for x in rr], float)
            n = np.asarray([x["cls"][c][1] for x in rr], float)
            cls[c] = (t.sum(), n.sum(), stats.boot_ratio_ci(t, n, nb, seed))
        out[d] = {"records": len(rr), "det": stats.detection(tp.sum(), fn.sum(), fp.sum()),
                  "se_ci": stats.boot_ratio_ci(tp, tp + fn, nb, seed),
                  "ppv_ci": stats.boot_ratio_ci(tp, tp + fp, nb, seed),
                  "err": stats.error_stats(e, er) if e else None,
                  "ci": stats.boot_error_ci(e, er, nb, seed) if e else {}, "cls": cls,
                  "seconds": [v for x in rr for v in x["seconds"]], "cmp": cmp.get(d)}
    return out


def _pct(v, c, spec=".2f"):
    if v is None or not np.isfinite(v):
        return "–"
    return f"{100 * v:{spec}} [{100 * c[0]:{spec}}, {100 * c[1]:{spec}}]" if all(np.isfinite(c)) else f"{100 * v:{spec}}"


def _ms(e, c, k, spec):
    if not e or not np.isfinite(e[k]):
        return "–"
    return f"{e[k]:{spec}} [{c[k][0]:{spec}}, {c[k][1]:{spec}}]" if all(np.isfinite(c[k])) else f"{e[k]:{spec}}"


def _bold(q, k):
    """The highlight rule for the detection rate k ("se" or "ppv"): its paired interval excludes 0 above after Holm
    adjustment within the group's table (stats.highlight)."""
    return bool(q) and stats.highlight(q[k]["ci"], q[k].get("p_holm"), higher=True)


def group_table(g):
    """The EC57 table of one record group (group_rows' output); every rate and error statistic with its
    record-bootstrap interval; Se and PPV bold by the rule."""
    rows = []
    for d, r in g.items():
        q, e, c = r["cmp"], r["err"], r["ci"]
        dt = r["det"]
        cell = "reference row" if d == REF_DET else (
            f"ΔSe {100 * q['se']['d']:+.2f} [{100 * q['se']['ci'][0]:+.2f}, {100 * q['se']['ci'][1]:+.2f}]; "
            f"ΔPPV {100 * q['ppv']['d']:+.2f} [{100 * q['ppv']['ci'][0]:+.2f}, {100 * q['ppv']['ci'][1]:+.2f}]; "
            f"p(ΔSe) {q['se']['p']:.4f}, Holm {q['se'].get('p_holm', float('nan')):.4f}, BH "
            f"{q['se'].get('q_bh', float('nan')):.4f}" if q else "–")
        cls = [f"{100 * t / n:.1f} [{100 * ci[0]:.1f}, {100 * ci[1]:.1f}] ({int(n)})" if n else "–"
               for t, n, ci in r["cls"].values()]
        rows.append([D.label(d), r["records"], dt["tp"] + dt["fn"], dt["tp"], dt["fn"], dt["fp"],
                     report.bold(_pct(dt["se"], r["se_ci"]), _bold(q, "se")),
                     report.bold(_pct(dt["ppv"], r["ppv_ci"]), _bold(q, "ppv")),
                     _ms(e, c, "robust_bias", "+.1f"), _ms(e, c, "robust_sd", ".1f"), _ms(e, c, "mean", "+.1f"),
                     _ms(e, c, "sd", ".1f"), *cls, float(np.median(r["seconds"])) if r["seconds"] else None, cell])
    return report.table(["Detector", "Records", "Beats", "TP", "FN", "FP", "Se % [95 % CI]", "PPV % [95 % CI]",
                         "R robust bias (ms) [95 % CI]", "R robust SD (ms) [95 % CI]",
                         "R mean, pooled (ms) [95 % CI]", "R SD, pooled (ms) [95 % CI]"]
                        + [f"Se {c} % [95 % CI] (n)" for c in D.CLASSES]
                        + ["Median time per window (s)", f"Paired vs {D.label(REF_DET)} (pct points) [95 % CI]"],
                        rows, [None, "d", "d", "d", "d", "d"] + [None] * 6 + [None] * len(D.CLASSES) + [".3f", None])


def literature(res, res_full, recs, dets, note, learning_s):
    """The literature table: Martinez et al. 2004, Table II, beside the OSET detectors with the EC57 learning period and
    without it (as the paper scored)."""
    (wt, (se0, ppv0)), (pt, (se1, ppv1)) = MARTINEZ_2004_MITDB.items()
    rows = [[wt, "48 records, first lead", str(MARTINEZ_2004_MITDB_BEATS), f"{se0:.2f}", f"{ppv0:.2f}",
             "none (entire recordings); VF of 207 left out (2 min 24 s)"],
            [pt, "MIT-BIH, as listed in Table II", "–", f"{se1:.2f}", f"{ppv1:.2f}", "as listed in Table II"]]
    for d in dets:
        for r_, lp in ((res, f"{learning_s:g} s (EC57 default)"), (res_full, "none (as the paper)")):
            rr = [r_[d][x] for x in recs if x in r_[d]]
            tp, fn, fp = (sum(x[k] for x in rr) for k in ("tp", "fn", "fp"))
            rows.append([D.label(d), f"{len(rr)} records{note}", str(tp + fn),
                         f"{100 * tp / (tp + fn):.2f}" if tp + fn else "–",
                         f"{100 * tp / (tp + fp):.2f}" if tp + fp else "–", f"{lp}; VF left out"])
    return ["### Literature: Martínez et al. 2004, Table II (MIT-BIH)", "",
            ("Se and P+ (%) of R-peak detection. The paper: the first lead of all 48 records, no learning period "
             "(\"entire recordings were considered\"), the ventricular flutter of record 207 left out; its "
             "abstract's 99.66 / 99.56 % pools MIT-BIH, QTDB and the European ST-T database and is not used. "
             "OSET detectors: the pooled group of this report, each detector with the EC57 learning period and without it; "
             "while the DS2 test list is locked its records are left out, so the record sets differ."), "",
            report.table(["Method", "Records and leads", "Beats", "Se (%)", "P+ (%)", "Learning period; VF"], rows,
                         [None] * 6), ""]


def compare(res, recs, dets):
    """{detector: {"se": paired_ratio, "ppv": paired_ratio}} of each detector against the pipeline (the reference
    row) on the records both score, with Holm-adjusted p of ΔSe and of ΔPPV within the group."""
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    out = {}
    if REF_DET not in dets:
        return out
    common = [r for r in recs if all(r in res[d] for d in dets)]
    a = res[REF_DET]
    for d in dets:
        if d == REF_DET:
            continue
        b = res[d]
        out[d] = {k: stats.paired_ratio([a[r]["tp"] for r in common], [a[r]["tp"] + a[r][x] for r in common],
                                        [b[r]["tp"] for r in common], [b[r]["tp"] + b[r][x] for r in common], nb,
                                        seed)
                  for k, x in (("se", "fn"), ("ppv", "fp"))}
    # Holm within the group's table, one rate at a time.
    ds = list(out)
    for k in ("se", "ppv"):
        for d, h in zip(ds, stats.holm([out[d][k]["p"] for d in ds])):
            out[d][k]["p_holm"] = float(h)
    return out


def figure(res, recs, dets, folder, name):
    """Per-record sensitivity against PPV, one panel per detector."""
    fig, axs = plt.subplots(1, len(dets), figsize=(style.PANEL_W_IN * len(dets), style.PANEL_H_IN + 0.3),
                            squeeze=False, sharex=True, sharey=True)
    for ax, d in zip(axs[0], dets):
        col, mk = style.method_style(D.index(d))
        se = [100 * res[d][r]["tp"] / max(1, res[d][r]["tp"] + res[d][r]["fn"]) for r in recs if r in res[d]]
        pp = [100 * res[d][r]["tp"] / max(1, res[d][r]["tp"] + res[d][r]["fp"]) for r in recs if r in res[d]]
        ax.scatter(se, pp, s=style.MARKER_PT2 * 1.5, marker=mk, color=col, alpha=0.8, lw=0)
        ax.set_title(D.label(d), fontsize=style.TITLE_PT)
        ax.set_xlabel("record Se (%)")
        ax.axhline(100, color=style.MUTED, lw=0.5)
        ax.axvline(100, color=style.MUTED, lw=0.5)
    axs[0][0].set_ylabel("record PPV (%)")
    fig.tight_layout()
    return style.save(fig, folder / "figures", name)


def _num(r, k):
    """Row value k as a float (NaN when empty)."""
    v = r.get(k)
    return float(v) if v not in (None, "") else float("nan")


def headline(scores):
    """The leaderboard lines from the rows of scores.csv: per group whose scores are printed, a table of each
    detector's Se and PPV with their intervals (bold only when the paired interval against the pipeline excludes 0
    above after Holm adjustment within the group), its R robust bias with its interval and robust SD, and its records / beats."""
    out = []
    for g in dict.fromkeys(r["group"] for r in scores):
        rows = [r for r in scores if r["group"] == g]
        cells = []
        for r in rows:
            b = lambda k, r=r: stats.highlight((_num(r, f"d_{k}_low"), _num(r, f"d_{k}_high")),
                                               _num(r, f"d_{k}_p_holm"), higher=True)
            cells.append([D.label(r["detector"]) + (" (reference row)" if r["detector"] == REF_DET else ""),
                          report.bold(_pct(_num(r, "se"), (_num(r, "se_low"), _num(r, "se_high"))), b("se")),
                          report.bold(_pct(_num(r, "ppv"), (_num(r, "ppv_low"), _num(r, "ppv_high"))), b("ppv")),
                          _ms({"x": _num(r, "r_robust_bias")}, {"x": (_num(r, "r_robust_bias_low"),
                                                                    _num(r, "r_robust_bias_high"))}, "x", "+.1f"),
                          report.fmt(_num(r, "r_robust_sd"), ".1f"), f"{r['records']} / {r['tp'] + r['fn']}"])
        out += [f"**{g}** (data use: {rows[0]['data_use']}).", "",
                report.table(["Detector", "Se % [95 % CI]", "PPV % [95 % CI]", "R robust bias (ms) [95 % CI]",
                              "R robust SD (ms)", "Records / beats"], cells, [None] * 6), ""]
    return out


DOMINANT_PART = "dominant_beats"   # the scores.csv part of the beat-class table


def dominant_tables(dom, groups):
    """The secondary table of the beat classes (never bold): per unlocked group and AAMI class, the matched beats,
    the share the pipeline kept as dominant (its QRS-shape cluster 0, per 10 s window) with its record-bootstrap
    interval, and the composition of the dominant and of the other beats. Returns (markdown lines, scores rows)."""
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    md, rows = [], []
    for g, rs, u, locked in groups:
        rs = [r for r in rs if dom.get(r)]
        if locked or not rs:
            continue
        tot_d = sum(dom[r][c][1] for r in rs for c in D.CLASSES)
        tot_o = sum(dom[r][c][0] - dom[r][c][1] for r in rs for c in D.CLASSES)
        tab = []
        for c in D.CLASSES:
            n = [dom[r][c][0] for r in rs]
            k = [dom[r][c][1] for r in rs]
            if not sum(n):
                continue
            lo, hi = stats.boot_ratio_ci(np.asarray(k, float), np.asarray(n, float), nb, seed)
            share = sum(k) / sum(n)
            tab.append([c, sum(n), sum(1 for x in n if x), f"{100 * share:.1f}" + (f" [{100 * lo:.1f}, {100 * hi:.1f}]" if np.isfinite(lo) else ""),
                        f"{100 * sum(k) / tot_d:.1f}" if tot_d else "–",
                        f"{100 * (sum(n) - sum(k)) / tot_o:.1f}" if tot_o else "–"])
            rows.append({"part": DOMINANT_PART, "group": g, "data_use": u, "detector": REF_DET, "class": c,
                         "beats": sum(n), "dominant": sum(k), "share_dominant": share, "share_low": lo,
                         "share_high": hi})
        md += [f"#### {g}", "", f"Data use: {u}.", "",
               report.table(["AAMI class", "Matched beats", "Records with the class", "Kept as dominant (%) [95 % CI]",
                             "Share of the dominant beats (%)", "Share of the other beats (%)"], tab,
                            [None, "d", "d", None, None, None]), ""]
    if not md:
        return [], []
    return ["### Beat classes kept as dominant (secondary; never bold)", "",
            (f"The beats {D.label(REF_DET)} matched (EC57 scored spans) by AAMI class: the share it kept in its "
             "dominant QRS-shape cluster (cluster 0 of each 10 s window, the beats the average beat and the "
             "delineation use) with its 95 % record-bootstrap interval, and the composition of the dominant and of "
             "the other beats. A good rhythm-agnostic delineator keeps N beats and leaves ectopic (S, V, F) beats out; "
             "S beats share the N shape, so most are kept. Compare ecg-diagnosis's delineation study, Table 5 (beat "
             "classes of MIT-BIH, 44 non-paced records): there sensitivity and PPV of its dominant classification per "
             "class; here the share kept and the composition, on the unlocked groups only (DS2 is locked), so the "
             "numbers are not the same statistic on the same records."), ""] + md, rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--detectors", default="all", help="comma-separated: " + ", ".join(D.DETECTORS))
    ap.add_argument("--workers", type=int, default=runner.DEFAULT_WORKERS)
    ap.add_argument("--limit", type=int, default=0, help="only the first N records (0: all; reported)")
    ap.add_argument("--no-cache", action="store_true")
    ap.add_argument("--out", default="")
    ap.add_argument("--allow-dirty", action="store_true", help="run on a tree with uncommitted changes (marked)")
    args = ap.parse_args(argv)
    t0 = time.time()
    msg = data.require("mitdb")
    if msg:
        print(f"mitdb: {msg}")
        return None
    # A dirty tree is refused, so every result names the code that made it.
    prov = metadata.require_clean(args.allow_dirty)
    dets = D.selected(args.detectors, "mitdb")
    sp = config.split("mitdb")
    recs = sorted(sp["lists"]["all"])
    recs = recs[:args.limit] if args.limit else recs
    # Detect on every record (cached), then score beat by beat against the reference annotations, on the EC57
    # scored spans (learning period and VF episodes left out, bxb's defaults).
    res, res_full, failed, excluded, dom = {}, {}, {}, {}, {}
    # The archive keeps every beat and detection, except those of a locked test list (DS2 while test_locked):
    # their raw outputs are archived for the replay, their rows are not.
    locked = set(sp["lists"]["test"]) if sp.get("test_locked", True) else set()
    sid = archive.scenario(archive.bench_tag(), "mitdb", "ec57", "MIT-BIH beat labels (atr)",
                           learning_period_s=config.protocol()["ec57_learning_period_s"],
                           exclude_vf=config.protocol()["ec57_exclude_vf"], locked_left_out=sorted(locked))
    lists = DX.list_membership(["mitdb"])
    for r in recs:
        archive.record_info("mitdb", r, lists=lists.get(r, []))
    DX.mitdb_record_info(recs)
    for d in dets:
        out = runner.pmap(_task, recs, (d, not args.no_cache), args.workers, f"mitdb {d}")
        res[d], res_full[d] = {}, {}
        for r, o in zip(recs, out):
            # A failed record detects nothing: its beats are counted as misses, not left out (item 70).
            if "error" in o:
                failed.setdefault(d, []).append(r)
                fs, n = data.record_shape("mitdb", r)
                o = {"fs": fs, "peaks": [], "seconds": [], "failed_windows": 0, "spans": [[0, n]]}
            spans, _ = D.ec57_spans(r, o["spans"][-1][1], o["fs"])
            beats = D.reference_beats(r, spans)
            excluded[r] = len(D.reference_beats(r)) - len(beats)
            res[d][r] = {**D.score(o, beats, spans), "seconds": o["seconds"], "failed_windows": o["failed_windows"]}
            if r not in locked:
                QX.record(sid, r, d, o, D.reference_beats(r), spans)
            if d == REF_DET:
                dom[r] = D.dominant_counts(o, beats, spans)
            # As Martinez et al. 2004 scored (Table II): no learning period, the VF episodes still left out.
            spans_f, _ = D.ec57_spans(r, o["spans"][-1][1], o["fs"], learning_s=0.0)
            res_full[d][r] = D.score(o, D.reference_beats(r, spans_f), spans_f)
    sl = config.scored_list("mitdb")
    paced = set(sp["lists"]["paced"])
    # A locked test list is never printed: a group holding any of its records is withheld whole.
    hidden = set(sp["lists"]["test"]) if sp.get("test_locked", True) else set()
    pooled = [r for r in recs if r not in hidden]
    note = " (DS2, the locked test list, left out)" if hidden else ""
    use = sp.get("data_use", {})
    ds1, ds2 = ([r for r in sp["lists"][k] if r in recs] for k in ("tune", "test"))
    # DS1 and DS2 are reported apart: DS1 is development, DS2 the test set of de Chazal et al. (items 76, 133).
    groups = [(f"DS1 (development; {len(ds1)} records)", ds1, use.get("tune", "development (DS1)")),
              (f"DS2 (test; {len(ds2)} records)", ds2, use.get("test", "test")),
              (f"The non-paced records (DS1 + DS2; {len([r for r in recs if r not in paced])} records)",
               [r for r in recs if r not in paced], "DS1 development and DS2 test"),
              (f"All records ({len(recs)})", recs, use.get("all", "every record")),
              (f"The paced records ({len([r for r in recs if r in paced])})", [r for r in recs if r in paced],
               use.get("paced", "paced records"))]
    groups = [(g, rs, u, bool(set(rs) & hidden)) for g, rs, u in groups]
    # Holm within each group's table (in compare), BH across the groups.
    cmps = {g: compare(res, rs, dets) for g, rs, _, locked in groups if not locked and rs}
    flat = [(g, d) for g in cmps for d in cmps[g]]
    for (g, d), q in zip(flat, stats.bh([cmps[g][d]["se"]["p"] for g, d in flat])):
        cmps[g][d]["se"]["q_bh"] = float(q)
    folder = report.run_dir("ecg-r-peak-detection", "mitdb", args.out or None)
    p = config.protocol()
    alpha = p["alpha"]
    res_md, scores = [], []
    for g, rs, u, locked in groups:
        res_md += [f"### {g}", "", f"Data use: {u}.", ""]
        if locked:
            res_md += [("**Scores withheld**: the group holds records of the DS2 test list, which is locked "
                        "(config/splits/mitdb.json, test_locked)."), ""]
            continue
        if not rs:
            res_md += ["No record of this group in the run (--limit).", ""]
            continue
        n_tests = len(cmps.get(g, {}))
        gr = group_rows(res, rs, dets, cmps.get(g, {}))
        res_md += [group_table(gr), "",
                   f"{n_tests} tests; {alpha * n_tests:.2f} expected below α = {alpha:g} by chance alone.", ""]
        for d, r in gr.items():
            dt, e, c, q = r["det"], r["err"], r["ci"], r["cmp"]
            row = {"group": g, "data_use": u, "detector": d, "records": r["records"], "tp": dt["tp"], "fn": dt["fn"],
                   "fp": dt["fp"], "se": dt["se"], "se_low": r["se_ci"][0], "se_high": r["se_ci"][1],
                   "ppv": dt["ppv"], "ppv_low": r["ppv_ci"][0], "ppv_high": r["ppv_ci"][1],
                   **{f"se_{k}": (t / n if n else None) for k, (t, n, _) in r["cls"].items()}}
            for k in ("robust_bias", "robust_sd", "mean", "sd") if e else ():
                row[f"r_{k}"], (row[f"r_{k}_low"], row[f"r_{k}_high"]) = e[k], c[k]
            for k in ("se", "ppv") if q else ():
                row[f"d_{k}"], (row[f"d_{k}_low"], row[f"d_{k}_high"]) = q[k]["d"], q[k]["ci"]
                row[f"d_{k}_p"], row[f"d_{k}_p_holm"] = q[k]["p"], q[k].get("p_holm")
            scores.append(row)
    dom_md, dom_rows = dominant_tables(dom, groups)
    res_md += dom_md
    res_md += literature(res, res_full, pooled, dets, note, p["ec57_learning_period_s"])
    f1 = figure(res, pooled, dets, folder, "record_se_ppv")
    res_md += ["### Figures", "", (f"**Figure 1.** Per-record Se (%) against PPV (%), one panel per detector, "
               f"{len(pooled)} records{note} (one point per record, EC57 scored spans). "
               f"![records](figures/{f1[1]})"), ""]
    head = headline(scores)
    # The counts are taken from the data.
    n_beats = sum(len(D.reference_beats(r)) for r in recs)
    md = [f"# {TITLE}", "", (f"OSET commit {prov}, run {metadata.today()}. Generated by `python -m {MODULE}` "
          f"({' '.join(sys.argv[1:]) or 'default arguments'}). Protocol: config/protocol.json "
          f"(ec57_learning_period_s = {p['ec57_learning_period_s']:g}, ec57_exclude_vf = {p['ec57_exclude_vf']}). "
          f"Review: {config.REVIEW}."), "", f"> {sl['disclosure']}", "",
          "## Summary", "", (f"{len(dets)} R-peak detectors scored beat by beat (ANSI/AAMI EC57) against the "
          f"cardiologists' beat labels. Bold: the paired 95 % interval against {D.label(REF_DET)} excludes 0 "
          "above after Holm adjustment within the group's table."), ""] + report.headline_md(head) + ["",
          "## Data", "",
          DATA.format(beats=n_beats, n1=len(sp["lists"]["tune"]), n2=len(sp["lists"]["test"]),
                      nrec=len(sp["lists"]["all"]), npaced=len(paced),
                      nnp=len([r for r in sp["lists"]["all"] if r not in paced]),
                      hist1=sp["history"]["validation"], hist2=sp["history"]["test"], **data.db_info("mitdb")), "",
          "### Counts (from the data)", "", report.table(["Stage", "Count", "Note"], [
              ["records", len(recs), f"{len(data.records('mitdb'))} in the database"],
              ["annotated beats (AAMI classes), all records", n_beats, "atr beat labels"],
              ["beats in the learning period or VF episodes", sum(excluded.values()), "not scored (EC57, bxb)"],
              ["beats scored", n_beats - sum(excluded.values()), "every one ends as TP or FN"]]
              + [[f"records failed: {D.label(d)}", len(v), ", ".join(v)] for d, v in failed.items()]
              + [[f"windows failed: {D.label(d)}", sum(x["failed_windows"] for x in res[d].values()),
                  "a failed window detects nothing"] for d in dets], [None, "d", None]), "",
          "## Methods", "", D.methods_table(dets, folder), "",
          "## Protocol", "", ("ANSI/AAMI EC57 beat-by-beat comparison: each annotated beat of the scored spans "
          f"matched one to one to a detection within ±{p['peak_match_ms']:g} ms (optimal assignment); TP, FN (missed "
          "beats, counted in their class), FP (unmatched detections in the scored spans). Se = TP / (TP + FN), PPV = "
          f"TP / (TP + FP), pooled over the group's beats. Every rate and error statistic has a 95 % "
          f"{stats.CI_METHOD} interval (B = {p['bootstrap']['resamples']}, seed {p['bootstrap']['seed']}; records, "
          "not beats, are resampled: the beats of a record share its signal and rhythm). ΔSe and ΔPPV: the paired "
          "record bootstrap of each detector against the pipeline on the same records (bold only when the interval "
          "excludes 0 above after Holm adjustment within the group's table, one rate at a time); R timing: robust bias and robust SD of the record medians, pooled mean and SD; "
          "p = 2 min(P*(d <= 0), P*(d >= 0)) "
          "over the resamples (uncentred, the inversion of the percentile interval), floored at 1 / B; Holm within "
          "each group's table, BH across the groups (the null-expected count of p < α is printed per table)."), "",
          "## Results", ""] + res_md + ["## Limitations", "", LIMITS, "", "## References", ""]
    md += report.references(("mitdb",), (
        ("ANSI/AAMI EC57:2012. Testing and reporting performance results of cardiac rhythm and ST segment "
        "measurement algorithms."),
        ("de Chazal P, O'Dwyer M, Reilly RB. Automatic classification of heartbeats using ECG morphology and "
        "heartbeat interval features. IEEE Trans Biomed Eng. 2004;51(7):1196-1206."), MARTINEZ_2004_REF,
        PAN_TOMPKINS_REF)) + [""]
    md += ["## How to reproduce", ""] + report.reproduce(MODULE, sys.argv[1:], time.time() - t0, ("mitdb",)) + [""]
    meta = metadata.build("ecg-r-peak-detection", "mitdb", ["mitdb"], {d: {"label": D.label(d), "call": D.call(d)}
                                                                  for d in dets},
                          {"groups": {g: {"records": rs, "data_use": u, "locked": lk} for g, rs, u, lk in groups},
                           "scored": {k: v for k, v in sl.items()}},
                          {"failed": failed, "excluded_beats": excluded})
    report.finish("ecg-r-peak-detection", "mitdb", folder, "\n".join(md), scores + dom_rows, meta, TITLE, head,
                  "development (DS1) and the paced records; every group holding DS2 withheld while DS2 is locked")
    print("mitdb: done", file=sys.stderr)
    return res


if __name__ == "__main__":
    main()
