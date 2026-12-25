"""Noise robustness of delineation on the MIT-BIH noise stress test: the R peaks of each method against the
annotated beats per SNR (the headline: accuracy), and each method's global points on the noisy windows against its
own points on the same clean windows (secondary: stability, not accuracy).

    python -m benchmarks.ecg_fiducial_points.nstdb [--methods all] [--workers N] [--limit N] [--no-cache] [--out DIR]
                                           [--allow-dirty]

Protocol:
- Records: the noisy records 118e24 ... 119e_6 (config/splits/nstdb.json) and their clean MIT-BIH records.
- Windows: every 10 s window lying wholly inside a noisy two-minute segment, at the same samples on the clean and the
  noisy record (--limit keeps the first N windows of each record).
- R peaks (the headline): each window's R peaks (the delineation's "r") against the beat labels of the record's .atr
  annotation inside the window (MIT-BIH beat codes; the noisy records carry the clean record's beat labels), paired
  one to one within peak_match_ms (benchmarks.common.matching.match): Se and PPV, and the R timing error (method -
  annotation, ms) with the robust bias (median of the window medians), robust SD (1.4826 × MAD of the window
  medians), pooled mean, SD and RMS; on the clean windows and per SNR. The paired comparison with the reference row
  (Per-beat median (OSET)) resamples the same windows; bold only when its interval excludes 0 after Holm
  adjustment within the table (lower error, or higher Se or PPV).
  The beat labels mark the beat, not the R peak: the timing bias states the convention difference and is not an
  error of either.
- Self-consistency (secondary, never bold): the method's own global points on the clean window as its reference
  (stability, not accuracy: no cardiologist marks the fiducial points of these records).
- Matching (self-consistency): by window. A point found on the clean window but not on the noisy one, or deviating by more than the
  point tolerance, is a miss; a point found only on the noisy window, or beyond the tolerance, a false detection.
- Statistics: those of the framework, per SNR; the bootstrap resamples windows, since there are two records only.

Revision History:
    2026: protocol_version 2: R-peak accuracy against the beat annotations as the headline; self-consistency is a
          secondary stability table, never bold

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys

import numpy as np

from benchmarks.common import config, data, matching, metadata, report, stats
from benchmarks.common.external import records as external
from benchmarks.ecg_fiducial_points import framework, raw
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.scoring import FIDS, INTERVALS, KEYS, Rows

MODULE = "benchmarks.ecg_fiducial_points.nstdb"
TITLE = "Delineation: noise robustness, MIT-BIH noise stress test (R peaks against the beat labels)"
CLEAN = "clean"                 # the condition name of the clean windows
FIG_SNR_DB = 6                  # dB: the SNR of the agreement figures
DATA = """**MIT-BIH Noise Stress Test Database (NSTDB)** {n[version]} ({n[licence]}; {n[page]}): records 118 and
119 of the MIT-BIH arrhythmia database ({m[version]}, {m[licence]}) with noise added at 24, 18, 12, 6, 0 and -6 dB
SNR in alternate two-minute segments from the fifth minute. Noise type: {noise}. Windows: the {nw} 10 s windows
per record lying wholly inside a noisy segment; each is delineated on the clean record and on its noisy copies."""
LIMITS = """- Only the R peaks have a reference here (the beat labels); the other points are scored for stability
  only (self-consistency: a method that is stable but wrong scores well). Their accuracy is ranked against the
  cardiologists in the LUDB, QTDB and P-wave benchmarks.
- The beat labels are placed near the R peak but by their own convention: the R timing bias includes it.
- Two records (two subjects): the bootstrap resamples windows, which understates the between-subject uncertainty.
- One noise type (electrode motion) is available as noisy records in the database."""


def window_points(w, fs):
    """{point: ms from the average beat's R peak, interval: ms} of a window's global points."""
    g, c = w["global"], w["avg_center"]
    ms = 1000.0 / fs
    v = {k: (g[k] - c) * ms for k in FIDS if g.get(k) is not None and c is not None}
    for k, (a, b) in INTERVALS.items():
        if a in v and b in v:
            v[k] = v[b] - v[a]
    return v


def rows_of(clean_raw, noisy_raw, noisy):
    """Rows of one noisy record against its clean record, keyed (window, noisy record, point): ref the clean value,
    val the noisy value (NaN where the method gives none)."""
    rows = Rows()
    fs = clean_raw["fs"]
    for wc, wn in zip(clean_raw["windows"], noisy_raw["windows"]):
        a, b = window_points(wc, fs), window_points(wn, fs)
        for k in KEYS:
            if k in a or k in b:
                rows.add(f"{noisy[:3]}:{wc['start']}", wc["start"], noisy, k, "", a.get(k, np.nan), b.get(k, np.nan),
                         True, -1)
    return rows


def r_rows(out, recs, starts_db, fs, tol_ms):
    """Per window (id, tp, fn, fp) and the R timing errors {(window, beat): (window, ms)} of one method's raw
    outputs `out` on records `recs` ({record: database}), against each record's beat labels inside the window."""
    w_len = int(config.protocol()["window_s"] * fs)
    tol = tol_ms * fs / 1000.0
    counts, err = [], {}
    for rec, db in recs.items():
        s, y = data.ann(db, rec, "atr")
        beats = np.asarray([a for a, b in zip(s, y) if b in data.BEAT_CODES], float)
        o = out.get(rec, {"error": "missing"})
        for i, st in enumerate(starts_db):
            ref = beats[(beats >= st) & (beats < st + w_len)]
            det = [] if "error" in o else o["windows"][i]["r"]
            pairs, missed, false = matching.match(ref, det, tol)
            matching.check_counts(ref.size, len(det), pairs, missed, false)
            wid = f"{rec}:{st}"
            counts.append((wid, len(pairs), len(missed), len(false)))
            for a, b in pairs:
                err[(wid, a)] = (wid, (det[b] - ref[a]) * 1000.0 / fs)
    return counts, err


def archive_tables(rows, raw_out, r_methods, cleans, noisy, starts, fs, snrs):
    """The archive tables (benchmarks/common/archive.py): the R peaks against the beat labels per window (the
    detections table; record "<record>:<window start>", as r_rows matches them) of the clean and noisy records, and
    the self-consistency rows per SNR (per_beat with time_base "none": the reference is the method's own clean
    output; record = the window id, lead = the noisy record)."""
    from benchmarks.common import archive
    if not archive.recording():
        return
    from benchmarks.ecg_fiducial_points import export
    from benchmarks.ecg_r_peak_detection import export as QX
    w_len = int(config.protocol()["window_s"] * fs)
    for cond in [CLEAN] + snrs:
        recs = ({c: "mitdb" for c in cleans} if cond == CLEAN else
                {r: "nstdb" for r in noisy if data.nstdb_info(r)[1] == cond})
        cname = CLEAN if cond == CLEAN else f"snr_{cond}"
        sid = archive.scenario(archive.bench_tag(), "nstdb", f"r_{cname}", "MIT-BIH beat labels (atr), per window",
                               snr_dB=None if cond == CLEAN else cond, window_s=config.protocol()["window_s"])
        for rec, db in recs.items():
            s, y = data.ann(db, rec, "atr")
            info = data.nstdb_info(rec) if db == "nstdb" else (rec, None, "")
            archive.record_info(db, rec, lists=["nstdb"])
            for m in r_methods:
                o = raw_out[m].get(rec, {"error": "missing"})
                for i, st in enumerate(starts):
                    beats = [(int(a), b) for a, b in zip(s, y) if b in data.BEAT_CODES and st <= a < st + w_len]
                    det = [] if "error" in o else list(o["windows"][i]["r"])
                    QX.record(sid, rec, m, {"fs": fs, "peaks": det}, beats, snr=info[1], noise=info[2] or None,
                              unit=str(st))
    for snr in snrs:
        recs = [r for r in noisy if data.nstdb_info(r)[1] == snr]
        sub = {m: {c: v[np.isin(a["lead"], recs)] for c, v in a.items()} for m, a in rows.items()}
        export.delineation(f"consistency_snr_{snr}", "nstdb", sub, fs, reference="the method's own clean window",
                           time_base="none", params={"snr_dB": snr})


def r_evaluate(per_method, n_boot, seed):
    """{method: statistics} of one condition: Se, PPV with their window-bootstrap intervals, the R timing error
    statistics (error_stats, boot_error_ci; windows as the unit) and the paired comparison with the reference row."""
    out = {}
    ref = per_method.get(M.DEFAULT)
    for m, (counts, err) in per_method.items():
        tp, fn, fp = (np.asarray([c[i] for c in counts], float) for i in (1, 2, 3))
        e = list(err.values())
        r = {"det": stats.detection(tp.sum(), fn.sum(), fp.sum()), "windows": len(counts), "beats": int(tp.sum() + fn.sum()),
             "se_ci": stats.boot_ratio_ci(tp, tp + fn, n_boot, seed), "ppv_ci": stats.boot_ratio_ci(tp, tp + fp, n_boot, seed),
             "err": stats.error_stats([v[1] for v in e], [v[0] for v in e]),
             "ci": stats.boot_error_ci([v[1] for v in e], [v[0] for v in e], n_boot, seed), "cmp": None}
        if ref is not None and m != M.DEFAULT:
            rc = {c[0]: c for c in ref[0]}
            ws = [c[0] for c in counts if c[0] in rc]
            mc = {c[0]: c for c in counts}
            d = stats.paired(ref[1], err, n_boot, seed)
            for name, den in (("se", lambda c: c[1] + c[2]), ("ppv", lambda c: c[1] + c[3])):
                pr = stats.paired_ratio([rc[w][1] for w in ws], [den(rc[w]) for w in ws],
                                        [mc[w][1] for w in ws], [den(mc[w]) for w in ws], n_boot, seed)
                d[f"d_{name}"], d[f"d_{name}_ci"], d[f"d_{name}_p"] = pr["d"], pr["ci"], pr["p"]
            r["cmp"] = d
        out[m] = r
    # Holm within the condition's table (the methods compared with the reference row, one statistic at a time).
    stats.holm_family([r["cmp"] for r in out.values()])
    return out


def r_cells(m, r, label_suffix=""):
    """One row of the R table: label, Se, PPV, robust bias, robust SD, RMS, windows / beats; bold by the highlight
    rule (stats.highlight: Holm within the condition's table)."""
    d = r["cmp"] or {}
    b = lambda k, higher=False: stats.highlight(d.get(f"{k}_ci"), d.get(f"{k}_p_holm"), higher)
    e, c = r["err"], r["ci"]
    return [M.label(m) + label_suffix,
            report.bold(framework.pct_ci(r["det"]["se"], r["se_ci"]), b("d_se", True)),
            report.bold(framework.pct_ci(r["det"]["ppv"], r["ppv_ci"]), b("d_ppv", True)),
            report.bold(framework.ci(e["robust_bias"], c["robust_bias"]) if e else "–", b("d_rbias")),
            report.bold(framework.ci(e["robust_sd"], c["robust_sd"], ".1f") if e else "–", b("d_rsd")),
            report.bold(framework.ci(e["rms"], c["rms"], ".1f") if e else "–", b("d_rms")),
            f"{r['windows']} / {r['beats']}"]


R_HEADER = ["Method", "Se (%) [95 % CI]", "PPV (%) [95 % CI]", "Robust bias (ms) [95 % CI]", "Robust SD (ms) [95 % CI]",
            "RMS (ms, pooled) [95 % CI]", "Windows / beats"]


def r_score_rows(cond, ev):
    """scores.csv rows (part "r_peaks") of one condition."""
    rows = []
    for m, r in ev.items():
        row = {"part": "r_peaks", "condition": cond, "method": m, "windows": r["windows"], "beats": r["beats"],
               **{f"det_{k}": v for k, v in r["det"].items()},
               "se_low": r["se_ci"][0], "se_high": r["se_ci"][1], "ppv_low": r["ppv_ci"][0], "ppv_high": r["ppv_ci"][1]}
        if r["err"]:
            row.update({f"err_{k}": v for k, v in r["err"].items()})
        for k, c in r["ci"].items():
            row[f"ci_{k}_low"], row[f"ci_{k}_high"] = c
        for k, v in (r["cmp"] or {}).items():
            if k.endswith("_ci"):
                row[f"{k[:-3]}_low"], row[f"{k[:-3]}_high"] = v
            elif k.startswith("d_"):
                row[k] = v
        rows.append(row)
    return rows


def headline(r_ev):
    """The leaderboard lines: the R-peak table at FIG_SNR_DB (Se, PPV, robust bias, robust SD, RMS; bold by the
    rule against the reference row)."""
    if FIG_SNR_DB not in r_ev:
        return []
    ev = r_ev[FIG_SNR_DB]
    return [(f"**R peaks at {FIG_SNR_DB} dB SNR against the beat labels** (paired within the pairing tolerance; "
             "windows as the bootstrap unit)."), "",
            report.table(R_HEADER, [r_cells(m, r, " (reference row)" if m == M.DEFAULT else "")
                                    for m, r in ev.items()], [None] * len(R_HEADER)), ""]


def main(argv=None):
    args = framework.parser(__doc__).parse_args(argv)
    msg = data.require("nstdb", "mitdb")
    if msg:
        print(f"nstdb: {msg}")
        return None
    prov = metadata.require_clean(args.allow_dirty)
    methods = framework.select_methods(args)
    # The external methods are given the pipeline's R peaks: their R peaks are not theirs, so they are left out of the
    # R-peak tables and scored in the self-consistency of the points only.
    r_methods = [m for m in methods if not M.is_external(m)]
    sl, _ = framework.scored_and_tune("nstdb", argparse_nolimit(args))
    noisy = [str(r) for r in sl["records"]]
    cleans = sorted({data.nstdb_info(r)[0] for r in noisy})
    fs, n = data.record_shape("mitdb", cleans[0])
    starts = raw.nstdb_starts(fs, n)
    starts = starts[:args.limit] if args.limit else starts
    snrs = sorted({data.nstdb_info(r)[1] for r in noisy}, reverse=True)
    noise = sorted({data.nstdb_info(r)[2] for r in noisy})
    rows, ev, failed, raw_out = {}, {}, {}, {}
    # Delineate the same windows of the clean and the noisy records, then pair them window by window.
    for m in methods:
        out = framework.raw_outputs(
            "nstdb_windows", "nstdb", raw.nstdb_record, cleans + noisy, [m], args, (starts,),
            ext_fn=external.nstdb_record,
            prefetch=lambda m, recs: external.prefetch_nstdb(recs, m, starts, not args.no_cache,
                                                             lambda t: print(t, file=sys.stderr), args.workers))[m]
        raw_out[m] = out
        rr = Rows()
        for r in noisy:
            c = data.nstdb_info(r)[0]
            # Without its clean output a noisy record has no reference; a failed noisy record misses every point.
            if "error" in out[c]:
                failed.setdefault(m, []).append(c)
                continue
            noisy_out = out[r]
            if "error" in noisy_out:
                failed.setdefault(m, []).append(r)
                noisy_out = {"windows": [{"global": {}, "avg_center": None}] * len(out[c]["windows"])}
            rr.extend(rows_of(out[c], noisy_out, r))
        rows[m] = rr.arrays()
    prot = config.protocol()
    tol = prot["point_tolerance_ms"]
    nb, seed = prot["bootstrap"]["resamples"], prot["bootstrap"]["seed"]
    res, scores, head = [], [], []
    folder = report.run_dir("ecg-fiducial-points", "nstdb", args.out or None)
    # The headline: R peaks against the beat labels, on the clean windows and per SNR.
    r_ev, r_res = {}, ["### R peaks against the beat labels (the headline)", "",
                       ("Se and PPV of each method's R peaks against the beat labels of the record's .atr inside "
                        f"each window, paired within {prot['peak_match_ms']:g} ms; the R timing error (method − "
                        "annotation, ms): robust bias and robust SD over the window medians, RMS pooled. Δ against "
                        f"{M.label(M.DEFAULT)} on the same resampled windows; bold only when its 95 % interval "
                        "excludes 0 after Holm adjustment within the table (the methods compared, one statistic at "
                        "a time), on the side of a lower error or a higher Se or PPV."
                        + (" The external methods are given the pipeline's R peaks, so they are not in these tables "
                           "(their R peaks are OSET's); they are scored in the self-consistency below."
                           if len(r_methods) < len(methods) else "")), ""]
    for cond in [CLEAN] + snrs:
        recs = ({c: "mitdb" for c in cleans} if cond == CLEAN else
                {r: "nstdb" for r in noisy if data.nstdb_info(r)[1] == cond})
        per = {m: r_rows(raw_out[m], recs, starts, fs, prot["peak_match_ms"]) for m in r_methods}
        r_ev[cond] = r_evaluate(per, nb, seed)
        r_res += [f"#### {'Clean records' if cond == CLEAN else f'{cond} dB'}", "",
                  report.table(R_HEADER, [r_cells(m, r) for m, r in r_ev[cond].items()], [None] * len(R_HEADER)), ""]
        scores += r_score_rows(cond, r_ev[cond])
    archive_tables(rows, raw_out, r_methods, cleans, noisy, starts, fs, snrs)
    head = headline(r_ev)
    res += r_res + ["### Self-consistency of the global points (stability, not accuracy; never bold)", "",
                    ("Each method against its own output on the same clean window: a stable but wrong method scores "
                     "well, so no cell of these tables is bold."), ""]
    # One table per SNR: the noise level is the variable of this benchmark.
    for snr in snrs:
        recs = [r for r in noisy if data.nstdb_info(r)[1] == snr]
        sub = {m: {c: v[np.isin(a["lead"], recs)] for c, v in a.items()} for m, a in rows.items()}
        ev[snr] = framework.evaluate(sub, KEYS)
        cmp = framework.compare(sub, KEYS)
        res += [f"#### {snr} dB ({', '.join(noise)})", "", framework.overview(ev[snr], KEYS, methods), ""]
        for k in ("qrs_onset", "t_offset", "QT"):
            res += framework.point_tables(ev[snr], cmp, k, methods, {}, fs, tol[k], may_bold=False)
        scores += [dict(r, snr_db=snr) for r in framework.score_rows(ev[snr], cmp, KEYS, methods, f"{snr} dB")]
    if FIG_SNR_DB in ev:
        res += [f"#### Figures of the self-consistency ({FIG_SNR_DB} dB)", ""] + framework.figures(
            ev[FIG_SNR_DB], ("qrs_onset", "t_offset", "QT"), methods, folder, "own clean window", fs, {},
            f"{TITLE}, {FIG_SNR_DB} dB") + [""]
    res += ["The other points are in scores.csv (every point, every SNR).", ""]
    md = framework.header(TITLE, MODULE, prov, sl)
    md += framework.summary(head, sl, len(methods), "Noise robustness: the R peaks against the beat labels per SNR "
                            "(accuracy); the other points for stability only (each method against its own output on "
                            "the same clean window).")
    md += ["## Data", "", DATA.format(n=data.db_info("nstdb"), m=data.db_info("mitdb"), noise=", ".join(noise),
                                      nw=len(starts)), "", "### Counts (from the data)", "",
           framework.consort([("noisy records", len(noisy), ", ".join(noisy)), ("clean records", len(cleans),
                              ", ".join(cleans)), ("windows per record", len(starts), "inside noisy segments")]
                             + [(f"records failed: {M.label(m)}", len(v), ", ".join(v)) for m, v in failed.items()]),
           "", "## Methods", "", framework.methods_table(methods, folder), "", "## Protocol", "", framework.metrics_text(), "",
           "## Results", "", ("Two parts: the R peaks against the beat labels (accuracy, the headline), then the "
           "self-consistency of the global points (the reference of each method is its own output on the clean "
           "window; RMS (pooled) of noisy − clean (ms) / Se (%) of the clean points kept within tolerance)."),
           ""] + res
    md += ["## Limitations", "", LIMITS, "", "## References", ""] + report.references(("nstdb", "mitdb")) + [""]
    md += ["## How to reproduce", ""] + report.reproduce(MODULE, sys.argv[1:], framework.elapsed(),
                                                         ("nstdb", "mitdb")) + [""]
    meta = metadata.build("ecg-fiducial-points", "nstdb", ["nstdb", "mitdb"], M.parameter_record(methods),
                          {"records": noisy, "clean": cleans}, {"window_starts": starts, "snrs_db": snrs,
                                                                 "noise": noise, "failed": failed,
                                                                 "skipped_external": dict(framework.SKIPPED)})
    report.finish("ecg-fiducial-points", "nstdb", folder, "\n".join(md), scores, meta, TITLE, head,
                  sl.get("data_use"))
    print("nstdb: done", file=sys.stderr)
    return rows


def argparse_nolimit(args):
    """args with --limit off: --limit cuts the windows here, not the records."""
    import copy
    a = copy.copy(args)
    a.limit = 0
    return a


if __name__ == "__main__":
    main()
