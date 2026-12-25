"""R-peak detection on 12 leads: LUDB records against the cardiologists' QRS marks, pooled and per record.

    python -m benchmarks.ecg_r_peak_detection.ludb [--detectors all] [--workers N] [--limit N] [--no-cache] [--out DIR]
                                             [--allow-dirty]

Protocol:
- Records: the scored LUDB list (config/splits/ludb.json, from the test_set switch: the validation list, records
  seen during development) is the headline; the tuning list is an appendix, never bold. Every LUDB record was seen
  during the development of the pipeline, so no LUDB number here is a test number. Each record is 10 s, so results
  are reported per record as well as pooled.
- Reference beats: the QRS marks of the 12 leads grouped by overlap in time (the delineation benchmarks' reference);
  a beat's R is the median of its leads' QRS peaks. Scored span: from the first beat's earliest QRS onset to the last
  beat's latest QRS end over the leads; detections outside it fall where the cardiologists marked nothing and are
  not scored.
- Detection: each detector on the 12-lead record (config/methods.json, peak_detectors listing ludb or no database),
  including the multilead modes of peak_det_likelihood (ENV, the default; EIG; EIG-ENV with k = 1 and 3 eigen
  components, meaningful with 12 leads).
- Matching: one to one within peak_match_ms (the EC57 window) by an optimal assignment; Se, PPV, FN, FP; the R error
  (detection − reference R) of the matched beats.
- Statistics: 95 % percentile intervals of the record bootstrap; paired bootstrap of each detector against the
  default likelihood row (ENV, the reference row) on the same records, Holm within each table. A Se or PPV is bold
  only when its paired interval excludes 0 above after Holm adjustment within the table, and only on the scored
  list. R timing: robust bias (median of the
  record medians) and robust SD (1.4826 × MAD of the record medians) beside the pooled mean and SD.
- Checks: the reference offset (peak_det_likelihood on lead II alone against the reference R and against lead II's
  own QRS mark, and lead II's mark against the reference R), and the Pan-Tompkins threshold warm-up (where its false
  detections fall; a secondary row without the first pan_tompkins_warmup_s seconds).

Revision History:
    2026: protocol_version 2: the validation list as the headline, the tuning list an appendix (never bold), the
          bold rule, robust R timing; the claim that no detector was tuned on LUDB removed

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import sys
import time

import matplotlib.pyplot as plt
import numpy as np

from benchmarks.common import (
    archive,
    config,
    data,
    matching,
    metadata,
    report,
    runner,
    stats,
    style,
)
from benchmarks.common.stats import MS_PER_S
from benchmarks.ecg_fiducial_points import export as DX
from benchmarks.ecg_fiducial_points.scoring import ludb_reference
from benchmarks.ecg_r_peak_detection import detectors as D
from benchmarks.ecg_r_peak_detection import export as QX

MODULE = "benchmarks.ecg_r_peak_detection.ludb"
TITLE = "R-peak detection: LUDB, 12 leads (cardiologists' QRS marks)"
REF_DET = "likelihood"          # the default row: peak_det_likelihood with its default multilead mode ENV
LEAD_CHECK = "likelihood_lead_ii"   # the single-lead run of the reference-offset check
CHECK_LEAD = "II"               # the lead of that check (LUDB's lead names)
PT = "modified_pan_tompkins"    # the detector with a threshold warm-up
LIMITS = """- LUDB has no beat labels, so there are no class sensitivities; a beat is a group of overlapping QRS marks.
- Each record is 10 s with about 10 beats: a record's Se or PPV moves by about 10 % per beat, so the per-record
  values are coarse and the pooled values carry the comparison.
- The scored span leaves out the edges of each record, where the cardiologists did not mark the beats."""


def _task(rec, det, use_cache):
    return runner.cached("peaks", "ludb", det, rec, lambda: D.raw_detections(rec, det, "ludb"), use_cache)


def reference(rec):
    """(reference R peaks, scored span (first, last + 1)) of LUDB record `rec`, from the cardiologists' QRS marks."""
    beats = ludb_reference(rec)
    if not beats:
        return [], (0, 0)
    lo = min(b["across"]["qrs_onset"] for b in beats)
    hi = max(b["across"]["qrs_offset"] for b in beats) + 1
    return [b["id"] for b in beats], (lo, hi)


def score(o, ref, span):
    """Counts, R errors (ms) and the times of the false detections (s from the record start) of one record: the
    reference beats and the detections inside `span`, matched one to one."""
    fs = o["fs"]
    ref = [v for v in ref if span[0] <= v < span[1]]
    pk = [v for v in o["peaks"] if span[0] <= v < span[1]]
    pairs, missed, false = matching.match(ref, pk, config.protocol()["peak_match_ms"] * fs / MS_PER_S)
    matching.check_counts(len(ref), len(pk), pairs, missed, false)
    return {"tp": len(pairs), "fn": len(missed), "fp": len(false),
            "r_err": [float((pk[j] - ref[i]) * MS_PER_S / fs) for i, j in pairs],
            "fp_s": [float(pk[j] / fs) for j in false]}


def lead_peaks(rec, lead):
    """{reference R: the cardiologists' QRS peak of `lead` in that beat} for the beats whose QRS `lead` marks."""
    return {b["id"]: b["lead"][lead]["r"] for b in ludb_reference(rec) if lead in b["lead"]}


def mean_ci(e, er):
    """'mean [95 % CI] (n)' of errors `e` (ms) with the record of each in `er`."""
    p = config.protocol()
    if not len(e):
        return "–"
    c = stats.boot_error_ci(np.asarray(e, float), er, p["bootstrap"]["resamples"], p["bootstrap"]["seed"])["mean"]
    return f"{np.mean(e):+.1f} [{c[0]:+.1f}, {c[1]:+.1f}] (n = {len(e)})"


def offset_check(raw, res, recs, dets):
    """The reference-offset check: how much of the R error is the reference convention (the median of the leads'
    QRS peaks) and how much the detector. A = the lead-II detector against the reference R; B = the lead-II QRS
    mark against the reference R (the convention alone); C = the lead-II detector against the lead-II mark."""
    if LEAD_CHECK not in dets:
        return []
    a, ar, b, br, c, cr = [], [], [], [], [], []
    tol = config.protocol()["peak_match_ms"]
    for r in recs:
        o = raw[LEAD_CHECK][r]
        ms = MS_PER_S / o["fs"]
        a += res[LEAD_CHECK][r]["r_err"]
        ar += [r] * len(res[LEAD_CHECK][r]["r_err"])
        lp = lead_peaks(r, CHECK_LEAD)
        b += [(v - k) * ms for k, v in lp.items()]
        br += [r] * len(lp)
        marks = sorted(lp.values())
        pairs, _, _ = matching.match(marks, o["peaks"], tol / ms)
        c += [(o["peaks"][j] - marks[i]) * ms for i, j in pairs]
        cr += [r] * len(pairs)
    rows = [["A: lead-II detector − reference R", mean_ci(a, ar)],
            ["B: lead-II QRS mark − reference R (the convention)", mean_ci(b, br)],
            ["C: lead-II detector − lead-II QRS mark (the detector)", mean_ci(c, cr)]]
    for d in dets:
        if d == LEAD_CHECK:
            continue
        e = [v for r in recs for v in res[d][r]["r_err"]]
        rows.append([f"{D.label(d)} − reference R", mean_ci(e, [r for r in recs for _ in res[d][r]["r_err"]])])
    share = (f"On lead II the convention accounts for {np.mean(b):+.1f} ms of the detector's {np.mean(a):+.1f} ms "
             f"(A ≈ B + C; the detector against its own lead's mark is {np.mean(c):+.1f} ms)."
             if a and b and c else "")
    if b and c:
        share += (f" On lead II, about {np.mean(b):.1f} ms of the R error comes from the reference convention (the "
                  f"median of the leads' QRS peaks) and about {np.mean(c):.1f} ms from the detector against the "
                  "cardiologists' mark on the same lead.")
    return ["### Reference offset against detector offset", "",
            ("The reference R of a beat is the median of the leads' QRS peaks inside the cardiologists' QRS marks; a "
             "multilead detector gives one consensus time (an envelope or a principal component). To separate the "
             "two, peak_det_likelihood is run on lead II alone and compared with the reference R (A) and with lead "
             "II's own QRS mark (C); B is lead II's mark against the reference R, the offset of the convention "
             f"alone. Means (ms) with 95 % {stats.CI_METHOD} intervals. {share}"), "",
            report.table(["Comparison", "Mean (ms) [95 % CI] (n)"], rows, [None, None]), ""]


def warmup(raw, res, recs, warm_s):
    """The Pan-Tompkins warm-up: where its false detections fall, and its scores with the first `warm_s` seconds
    left out (beats and detections), as a secondary, labelled row."""
    if PT not in res:
        return [], None
    fp_t = [t for r in recs for t in res[PT][r]["fp_s"]]
    early = sum(1 for t in fp_t if t < warm_s)
    out = {}
    for r in recs:
        o = raw[PT][r]
        ref, span = reference(r)
        out[r] = score(o, ref, (max(span[0], round(warm_s * o["fs"])), span[1]))
    tp, fn, fp = (sum(out[r][k] for r in recs) for k in ("tp", "fn", "fp"))
    tp0, fn0, fp0 = (sum(res[PT][r][k] for r in recs) for k in ("tp", "fn", "fp"))
    most = early * 2 > len(fp_t)
    # A record with a false detection on at least half of its beats: a second peak per beat, not a warm-up.
    per_beat = [r for r in recs if res[PT][r]["fp"] * 2 >= res[PT][r]["tp"] + res[PT][r]["fn"] > 0]
    n_pb = sum(res[PT][r]["fp"] for r in per_beat)
    text = (f"{early} of {len(fp_t)} false detections of {D.label(PT)} ({100 * early / max(1, len(fp_t)):.0f} %) fall "
            f"in the first {warm_s:g} s of a record (config/protocol.json, pan_tompkins_warmup_s), while its "
            f"thresholds are learned; " + ("most of its false detections are warm-up detections. " if most else
            "the warm-up does not explain most of them. ") + (f"{n_pb} of them ({100 * n_pb / max(1, len(fp_t)):.0f} %) "
            f"are on {len(per_beat)} records with a false detection on at least half of the beats, a second "
            "detection per beat through the whole record (see the FP times in the per-record table). "
            if per_beat else "") + "The headline row keeps the warm-up; the row below "
            "leaves it out (beats and detections) and is secondary.")
    rows = [[f"{D.label(PT)} (headline)", tp0 + fn0, tp0, fn0, fp0, f"{100 * tp0 / max(1, tp0 + fn0):.2f}",
             f"{100 * tp0 / max(1, tp0 + fp0):.2f}"],
            [f"{D.label(PT)}, first {warm_s:g} s left out (secondary)", tp + fn, tp, fn, fp,
             f"{100 * tp / max(1, tp + fn):.2f}", f"{100 * tp / max(1, tp + fp):.2f}"]]
    md = ["### Pan-Tompkins threshold warm-up", "", text, "",
          report.table(["Detector", "Beats", "TP", "FN", "FP", "Se (%)", "PPV (%)"], rows,
                       [None, "d", "d", "d", "d", None, None]), ""]
    return md, {"fp_total": len(fp_t), "fp_in_warmup": early, "warmup_s": warm_s, "tp": tp, "fn": fn, "fp": fp,
                "records_fp_per_beat": per_beat}


def compare(res, recs, dets, key):
    """Paired record bootstrap of each detector against REF_DET on `key` ('se' or 'ppv'); Holm within the table."""
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    if REF_DET not in dets:
        return {}
    den = (lambda x: x["tp"] + x["fn"]) if key == "se" else (lambda x: x["tp"] + x["fp"])
    a = res[REF_DET]
    out = {d: stats.paired_ratio([a[r]["tp"] for r in recs], [den(a[r]) for r in recs],
                                 [res[d][r]["tp"] for r in recs], [den(res[d][r]) for r in recs], nb, seed)
           for d in dets if d != REF_DET}
    for d, h in zip(list(out), stats.holm([out[d]["p"] for d in out])):
        out[d]["p_holm"] = float(h)
    return out


def group_stats(res, recs, dets, may_bold):
    """{detector: statistics} of one record group: counts, Se and PPV with their intervals, the R timing
    statistics, the paired ΔSe and ΔPPV against REF_DET and the bold marks (only when `may_bold`)."""
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    cse, cppv = compare(res, recs, dets, "se"), compare(res, recs, dets, "ppv")
    out = {}
    for d in dets:
        rr = [res[d][r] for r in recs]
        tp, fn, fp = (np.asarray([x[k] for x in rr], float) for k in ("tp", "fn", "fp"))
        e = [v for x in rr for v in x["r_err"]]
        er = [r for r in recs for _ in res[d][r]["r_err"]]
        out[d] = {"records": len(rr), "det": stats.detection(tp.sum(), fn.sum(), fp.sum()),
                  "se_ci": stats.boot_ratio_ci(tp, tp + fn, nb, seed),
                  "ppv_ci": stats.boot_ratio_ci(tp, tp + fp, nb, seed),
                  "err": stats.error_stats(e, er) if e else None, "ci": stats.boot_error_ci(e, er, nb, seed) if e else {},
                  "perfect": sum(1 for x in rr if x["fn"] == 0 and x["fp"] == 0),
                  "cmp": {"se": cse.get(d), "ppv": cppv.get(d)}}
        out[d]["bold"] = {k: bool(may_bold and q and stats.highlight(q["ci"], q.get("p_holm"), higher=True))
                          for k, q in out[d]["cmp"].items()}
    return out


def _pct(v, c):
    if v is None or not np.isfinite(v):
        return "–"
    return f"{100 * v:.2f} [{100 * c[0]:.2f}, {100 * c[1]:.2f}]" if all(np.isfinite(c)) else f"{100 * v:.2f}"


def _ms(e, c, k, spec):
    if not e or not np.isfinite(e[k]):
        return "–"
    return f"{e[k]:{spec}} [{c[k][0]:{spec}}, {c[k][1]:{spec}}]" if all(np.isfinite(c[k])) else f"{e[k]:{spec}}"


def group_table(g):
    """The pooled table of one record group (group_stats' output), every rate and error statistic with its
    record-bootstrap interval; Se and PPV bold by the rule."""
    rows = []
    for d, r in g.items():
        dt, e, c = r["det"], r["err"], r["ci"]
        delta = []
        for q in r["cmp"].values():
            delta.append("reference row" if d == REF_DET else (
                f"{100 * q['d']:+.2f} [{100 * q['ci'][0]:+.2f}, {100 * q['ci'][1]:+.2f}]; p {q['p']:.4f}, Holm "
                f"{q['p_holm']:.4f}" if q else "–"))
        rows.append([D.label(d), r["records"], dt["tp"] + dt["fn"], dt["tp"], dt["fn"], dt["fp"],
                     report.bold(_pct(dt["se"], r["se_ci"]), r["bold"]["se"]),
                     report.bold(_pct(dt["ppv"], r["ppv_ci"]), r["bold"]["ppv"]),
                     _ms(e, c, "robust_bias", "+.1f"), _ms(e, c, "robust_sd", ".1f"), _ms(e, c, "mean", "+.1f"),
                     _ms(e, c, "sd", ".1f"), f"{r['perfect']} ({100 * r['perfect'] / max(1, r['records']):.0f} %)",
                     *delta])
    return report.table(["Detector", "Records", "Beats", "TP", "FN", "FP", "Se % [95 % CI]", "PPV % [95 % CI]",
                         "R robust bias (ms) [95 % CI]", "R robust SD (ms) [95 % CI]",
                         "R mean, pooled (ms) [95 % CI]", "R SD, pooled (ms) [95 % CI]",
                         "Records with no FN and no FP", f"ΔSe vs {D.label(REF_DET)} (pct points) [95 % CI]",
                         f"ΔPPV vs {D.label(REF_DET)} (pct points) [95 % CI]"],
                        rows, [None, "d", "d", "d", "d", "d"] + [None] * 9)


def score_rows(unit, data_use, g):
    """scores.csv rows of one group."""
    rows = []
    for d, r in g.items():
        dt, e, c = r["det"], r["err"], r["ci"]
        row = {"unit": unit, "data_use": data_use, "detector": d, "records": r["records"], "tp": dt["tp"],
               "fn": dt["fn"], "fp": dt["fp"], "se": dt["se"], "se_low": r["se_ci"][0], "se_high": r["se_ci"][1],
               "ppv": dt["ppv"], "ppv_low": r["ppv_ci"][0], "ppv_high": r["ppv_ci"][1],
               "bold_se": r["bold"]["se"], "bold_ppv": r["bold"]["ppv"]}
        for k in ("robust_bias", "robust_sd", "mean", "sd") if e else ():
            row[f"r_{k}"], (row[f"r_{k}_low"], row[f"r_{k}_high"]) = e[k], c[k]
        for k, q in r["cmp"].items():
            if q:
                row[f"d_{k}"], (row[f"d_{k}_low"], row[f"d_{k}_high"]) = q["d"], q["ci"]
                row[f"d_{k}_p"], row[f"d_{k}_p_holm"] = q["p"], q.get("p_holm")
        rows.append(row)
    return rows


def record_table(res, recs, dets):
    """Per record: FN / FP of every detector, for the records where any detector has an FN or an FP, and the times
    of the Pan-Tompkins false detections (s from the record start, to show its threshold warm-up)."""
    rows = []
    pt = PT in dets
    for r in recs:
        cells = [f"{res[d][r]['fn']} / {res[d][r]['fp']}" for d in dets]
        if any(res[d][r]["fn"] or res[d][r]["fp"] for d in dets):
            t = ", ".join(f"{v:.1f}" for v in res[PT][r]["fp_s"]) if pt else ""
            rows.append([r, res[dets[0]][r]["tp"] + res[dets[0]][r]["fn"]] + cells + ([t or "–"] if pt else []))
    extra = [f"{D.label(PT)}: FP times (s)"] if pt else []
    return report.table(["Record", "Beats"] + [D.label(d) for d in dets] + extra, rows,
                        [None, "d"] + [None] * (len(dets) + len(extra)))


def figure(res, recs, dets, folder, name):
    """Per-record Se and PPV, one panel per detector (each point one record, jittered for display)."""
    rng = np.random.default_rng(style.JITTER_SEED)
    fig, axs = plt.subplots(1, len(dets), figsize=(style.PANEL_W_IN * len(dets), style.PANEL_H_IN + 0.3),
                            squeeze=False, sharex=True, sharey=True)
    for ax, d in zip(axs[0], dets):
        col, mk = style.method_style(D.index(d))
        se = np.asarray([100 * res[d][r]["tp"] / max(1, res[d][r]["tp"] + res[d][r]["fn"]) for r in recs])
        pp = np.asarray([100 * res[d][r]["tp"] / max(1, res[d][r]["tp"] + res[d][r]["fp"]) for r in recs])
        # One beat in a 10 s record is about 10 %; a jitter of half a percent separates identical records.
        jit = 0.5
        ax.scatter(se + rng.uniform(-jit, jit, se.size), pp + rng.uniform(-jit, jit, pp.size),
                   s=style.MARKER_PT2 * 1.5, marker=mk, color=col, alpha=0.6, lw=0)
        ax.set_title(D.label(d), fontsize=style.TITLE_PT)
        ax.set_xlabel("record Se (%)")
    axs[0][0].set_ylabel("record PPV (%)")
    fig.tight_layout()
    return style.save(fig, folder / "figures", name)


def headline(g, unit, data_use):
    """The leaderboard lines of the scored group `g` (group_stats' output): a table of each ranked detector's Se and
    PPV with their intervals (bold by the rule), its R robust bias with its interval and robust SD, and its
    records / beats."""
    cells = [[D.label(d) + (" (reference row)" if d == REF_DET else ""),
              report.bold(_pct(r["det"]["se"], r["se_ci"]), r["bold"]["se"]),
              report.bold(_pct(r["det"]["ppv"], r["ppv_ci"]), r["bold"]["ppv"]),
              _ms(r["err"], r["ci"], "robust_bias", "+.1f"), report.fmt(r["err"]["robust_sd"] if r["err"] else None,
                                                                       ".1f"),
              f"{r['records']} / {r['det']['tp'] + r['det']['fn']}"] for d, r in g.items()]
    return [f"**{unit}** (data use: {data_use}).", "",
            report.table(["Detector", "Se % [95 % CI]", "PPV % [95 % CI]", "R robust bias (ms) [95 % CI]",
                          "R robust SD (ms)", "Records / beats"], cells, [None] * 6), ""]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--detectors", default="all", help="comma-separated: " + ", ".join(D.DETECTORS))
    ap.add_argument("--workers", type=int, default=runner.DEFAULT_WORKERS)
    ap.add_argument("--limit", type=int, default=0, help="only the first N records of each group (0: all; reported)")
    ap.add_argument("--no-cache", action="store_true")
    ap.add_argument("--out", default="")
    ap.add_argument("--allow-dirty", action="store_true", help="run on a tree with uncommitted changes (marked)")
    args = ap.parse_args(argv)
    t0 = time.time()
    msg = data.require("ludb")
    if msg:
        print(f"ludb peaks: {msg}")
        return None
    # A dirty tree is refused, so every result names the code that made it.
    prov = metadata.require_clean(args.allow_dirty)
    dets = D.selected(args.detectors, "ludb")
    sl = config.scored_list("ludb")
    scored = [str(r) for r in sl["records"]]
    tune = [str(r) for r in config.tune_list("ludb")]
    if args.limit:
        scored, tune = scored[:args.limit], tune[:args.limit]
    recs = sorted(set(scored) | set(tune), key=lambda r: (len(r), r))
    refs = {r: reference(r) for r in recs}
    # Detect on every record (cached), then match within the scored span.
    res, raw, failed = {}, {}, {}
    sid = archive.scenario(archive.bench_tag(), "ludb", "span", "LUDB QRS marks (beat groups)")
    lists = DX.list_membership(["ludb"])
    for r in recs:
        archive.record_info("ludb", r, lists=lists.get(r, []))
    for d in dets:
        out = runner.pmap(_task, recs, (d, not args.no_cache), args.workers, f"ludb {d}")
        res[d], raw[d] = {}, {}
        for r, o in zip(recs, out):
            # A failed record detects nothing: its beats are counted as misses, not left out (item 70).
            if "error" in o:
                failed.setdefault(d, []).append(r)
                o = {"fs": data.record_shape("ludb", r)[0], "peaks": []}
            raw[d][r] = o
            res[d][r] = score(o, *refs[r])
            QX.record(sid, r, d, o, [(v, "") for v in refs[r][0]], [refs[r][1]])
    checks = dets
    dets = D.ranked(dets)
    unit = f"Scored list `{sl['split']}` / {sl['list']}"
    # The scored list is the headline; the tuning list is an appendix, never bold (the pipeline was developed on it).
    shown = [] if sl["locked"] else scored
    folder = report.run_dir("ecg-r-peak-detection", "ludb", args.out or None)
    res_md, scores, head = [f"### {unit}: {len(scored)} records", "", f"Data use: {sl['data_use']}.", ""], [], []
    if sl["locked"]:
        res_md += ["**Scores withheld**: the test list is locked (config/splits/ludb.json, test_locked).", ""]
    elif scored:
        g = group_stats(res, scored, dets, True)
        res_md += [group_table(g), ""]
        scores += score_rows(unit, sl["data_use"], g)
        head = headline(g, unit, sl["data_use"])
    if shown:
        # Per record (10 s each): the FN / FP of every detector where any detector errs; every record in scores.csv.
        res_md += [f"### Per record ({unit}): FN / FP where any detector has one", "",
                   record_table(res, shown, dets), ""]
        # Two checks on the scored list: the reference convention, and the Pan-Tompkins warm-up.
        res_md += offset_check(raw, res, shown, checks)
    wmd, warm = warmup(raw, res, shown, config.protocol()["pan_tompkins_warmup_s"]) if shown else ([], None)
    res_md += wmd
    for r in shown:
        for d in dets:
            x = res[d][r]
            scores.append({"unit": f"record {r}", "detector": d, "records": 1, "tp": x["tp"], "fn": x["fn"],
                           "fp": x["fp"], "se": x["tp"] / (x["tp"] + x["fn"]) if x["tp"] + x["fn"] else None,
                           "ppv": x["tp"] / (x["tp"] + x["fp"]) if x["tp"] + x["fp"] else None})
    if shown:
        f1 = figure(res, shown, dets, folder, "record_se_ppv")
        res_md += ["### Figures", "", (f"**Figure 1.** Per-record Se (%) against PPV (%), one panel per detector, "
                   f"{len(shown)} records of the scored list; one point per record, jittered by ±0.5 % for display "
                   f"(one beat is about 10 % of a record). ![records](figures/{f1[1]})"), ""]
    if tune:
        gt = group_stats(res, tune, dets, False)
        res_md += ["## Appendix: the tuning list", "", (f"Not ranked and never bold: the {len(tune)} records of the "
                   "LUDB tuning list (data use: tuning; the pipeline's defaults were developed with LUDB in view)."),
                   "", group_table(gt), ""]
        scores += score_rows("tune", "tuning", gt)
    p = config.protocol()
    n_beats = sum(len(refs[r][0]) for r in recs)
    md = [f"# {TITLE}", "", (f"OSET commit {prov}, run {metadata.today()}. Generated by `python -m {MODULE}` "
          f"({' '.join(sys.argv[1:]) or 'default arguments'}). Protocol: config/protocol.json. Review: "
          f"{config.REVIEW}."), "", f"> {sl['disclosure']}", "",
          "## Summary", "", (f"{len(dets)} R-peak detectors on the 12-lead LUDB records, scored beat by beat "
          "against the cardiologists' QRS marks, pooled and per record. Bold: the paired 95 % interval against "
          f"{D.label(REF_DET)} excludes 0 above after Holm adjustment within the table."), ""] + report.headline_md(head) + ["",
          "## Data", "", (f"**Lobachevsky University Electrocardiography Database (LUDB)** "
          f"{data.db_info('ludb')['version']} ({data.db_info('ludb')['licence']}; {data.db_info('ludb')['page']}): "
          f"{len(data.records('ludb'))} records, 12 leads, 10 s, 500 Hz, with the cardiologists' QRS onsets, peaks "
          "and ends marked lead by lead. Data use: every record was seen during the development of the pipeline; the "
          "scored list is validation (records seen during development), the tuning list an appendix."), "",
          "### Counts (from the data)", "", report.table(["Stage", "Count", "Note"], [
              ["records", len(recs), f"{len(data.records('ludb'))} in the database"],
              ["reference beats", n_beats, "groups of overlapping QRS marks; every one ends as TP or FN"],
              ["records in the scored list", len(scored), f"{sl['split']} / {sl['list']}"],
              ["records in the tuning list", len(tune), "appendix, never bold"]]
              + [[f"records failed: {D.label(d)}", len(v), ", ".join(v)] for d, v in failed.items()],
              [None, "d", None]), "",
          "## Methods", "", D.methods_table(checks, folder), "",
          "## Protocol", "", ("Reference beats: the QRS marks of the 12 leads grouped by overlap in time; a beat's "
          "R is the median of its leads' QRS peaks. Scored span: from the earliest QRS onset of the first beat to the "
          "latest QRS end of the last beat; detections outside it are not scored. Each reference beat is matched one "
          f"to one to a detection within ±{p['peak_match_ms']:g} ms (optimal assignment): TP, FN (missed beats), FP "
          "(unmatched detections in the span). Se = TP / (TP + FN), PPV = TP / (TP + FP), pooled over the group's "
          "beats; the R error is detection − reference R (ms). Every rate and error statistic has a 95 % "
          f"{stats.CI_METHOD} interval (B = {p['bootstrap']['resamples']}, seed {p['bootstrap']['seed']}). ΔSe and "
          f"ΔPPV: the paired record bootstrap of each detector against {D.label(REF_DET)} on the same records; "
          "p = 2 min(P*(d <= 0), P*(d >= 0)) over the resamples (uncentred, the inversion of the percentile "
          "interval), floored at 1 / B; Holm within each table."), "",
          "## Results", ""] + res_md + ["## Limitations", "", LIMITS, "", "## References", ""]
    md += report.references(("ludb",), (
        ("ANSI/AAMI EC57:2012. Testing and reporting performance results of cardiac rhythm and ST segment "
         "measurement algorithms."),)) + [""]
    md += ["## How to reproduce", ""] + report.reproduce(MODULE, sys.argv[1:], time.time() - t0, ("ludb",)) + [""]
    meta = metadata.build("ecg-r-peak-detection", "ludb", ["ludb"], {d: {"label": D.label(d), "call": D.call(d)}
                                                                for d in dets},
                          {"groups": {unit: scored, "tune": tune}, "scored": dict(sl)},
                          {"failed": failed, "pan_tompkins_warmup": warm})
    report.finish("ecg-r-peak-detection", "ludb", folder, "\n".join(md), scores, meta, TITLE, head, sl["data_use"])
    print("ludb peaks: done", file=sys.stderr)
    return res


if __name__ == "__main__":
    main()
