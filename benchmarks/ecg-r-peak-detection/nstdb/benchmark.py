"""R-peak detection under noise: the MIT-BIH noise stress test, per SNR and noise type, against the clean record's
beat labels.

    python -m benchmarks.ecg_r_peak_detection.nstdb [--detectors all] [--workers N] [--no-cache] [--out DIR]
                                              [--allow-dirty]

Protocol:
- Records: the noisy records 118e24 ... 119e_6 (config/splits/nstdb.json), and the clean records 118 and 119 as the
  noise-free baseline.
- Scored span: the noisy two-minute segments (every four minutes from the fifth minute), the same samples on the clean
  record; the minutes between them are not scored.
- Reference: the cardiologists' beat labels of the clean record (the noise does not move the beats).
- Detection and matching: as the MIT-BIH benchmark (overlap-and-discard 10 s windows inside each segment; ANSI/AAMI
  EC57 one-to-one matching within 150 ms).
- Statistics: Se and PPV pooled over the segments of both records; 95 % intervals from a bootstrap of the segments
  (two records only, so the segment is the resampled unit); the paired ΔSe and ΔPPV of each detector against the
  pipeline (the reference row) on the same resampled segments. A Se or PPV is bold only when its paired interval
  excludes 0 above after Holm adjustment within the SNR's column (the detectors compared; benchmarks/PROTOCOL.md).

Revision History:
    2026: protocol_version 2: the paired comparison with the pipeline and the bold rule

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import sys
import time

import matplotlib.pyplot as plt
import numpy as np

from benchmarks.common import archive, config, data, metadata, report, runner, stats, style
from benchmarks.ecg_r_peak_detection import detectors as D
from benchmarks.ecg_r_peak_detection import export as QX

MODULE = "benchmarks.ecg_r_peak_detection.nstdb"
TITLE = "R-peak detection: noise stress test (MIT-BIH 118 and 119, cardiologists' beat labels)"
CLEAN_SNR = "clean"
HEADLINE_SNR_DB = 6             # dB: the SNR of the leaderboard line
REF_DET = "pipeline"            # the reference row of the paired comparisons
LIMITS = """- Two records (two subjects) and one noise type (electrode motion, the noisy records of the database).
- The intervals resample the 12 noisy segments of the two records, not subjects."""


def _task(item, det, use_cache):
    rec, db, spans = item
    return runner.cached("peaks_nstdb", db, det, rec, lambda: D.raw_detections(rec, det, db, spans), use_cache)


def _num(r, k):
    v = r.get(k)
    return float(v) if v not in (None, "") else float("nan")


def _cell(v, lo, hi, bold):
    if not np.isfinite(v):
        return "–"
    return report.bold(f"{100 * v:.2f} [{100 * lo:.2f}, {100 * hi:.2f}]" if np.isfinite(lo) and np.isfinite(hi)
                       else f"{100 * v:.2f}", bold)


def _bold(r, k):
    return stats.highlight((_num(r, f"d_{k}_low"), _num(r, f"d_{k}_high")), _num(r, f"d_{k}_p_holm"), higher=True)


def headline(scores):
    """The leaderboard lines from the rows of scores.csv: at HEADLINE_SNR_DB, each detector's Se and PPV with their
    intervals, bold only when its paired interval against the pipeline excludes 0 above after Holm adjustment within
    the SNR's column, and its segments / beats."""
    rows = [r for r in scores if str(r["snr"]) == str(HEADLINE_SNR_DB)]
    if not rows:
        return []
    cells = [[D.label(r["detector"]) + (" (reference row)" if r["detector"] == REF_DET else ""),
              _cell(_num(r, "se"), _num(r, "se_low"), _num(r, "se_high"), _bold(r, "se")),
              _cell(_num(r, "ppv"), _num(r, "ppv_low"), _num(r, "ppv_high"), _bold(r, "ppv")),
              f"{r['units']} / {int(r['tp']) + int(r['fn'])}"] for r in rows]
    return [(f"**{HEADLINE_SNR_DB} dB SNR, electrode motion** (data use: validation, records seen during "
             "development; segments as the bootstrap unit)."), "",
            report.table(["Detector", "Se % [95 % CI]", "PPV % [95 % CI]", "Segments / beats"], cells, [None] * 4), ""]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--detectors", default="all", help="comma-separated: " + ", ".join(D.DETECTORS))
    ap.add_argument("--workers", type=int, default=runner.DEFAULT_WORKERS)
    ap.add_argument("--no-cache", action="store_true")
    ap.add_argument("--out", default="")
    ap.add_argument("--allow-dirty", action="store_true", help="run on a tree with uncommitted changes (marked)")
    args = ap.parse_args(argv)
    t0 = time.time()
    msg = data.require("nstdb", "mitdb")
    if msg:
        print(f"nstdb: {msg}")
        return None
    prov = metadata.require_clean(args.allow_dirty)
    dets = D.selected(args.detectors, "nstdb")
    sl = config.scored_list("nstdb")
    noisy = [str(r) for r in sl["records"]]
    cleans = sorted({data.nstdb_info(r)[0] for r in noisy})
    fs, n = data.record_shape("mitdb", cleans[0])
    spans = data.nstdb_noisy_spans(fs, n)
    items = [(c, "mitdb", spans) for c in cleans] + [(r, "nstdb", spans) for r in noisy]
    snr_of = {r: data.nstdb_info(r)[1] for r in noisy}
    noise = sorted({data.nstdb_info(r)[2] for r in noisy})
    snrs = [CLEAN_SNR] + sorted(set(snr_of.values()), reverse=True)
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    res = {}
    for d in dets:
        out = runner.pmap(_task, items, (d, not args.no_cache), args.workers, f"nstdb {d}")
        per = {}
        for (rec, db, _), o in zip(items, out):
            if "error" in o:
                o = {"fs": fs, "peaks": []}  # a failed record detects nothing: its beats are misses
            clean = rec if db == "mitdb" else data.nstdb_info(rec)[0]
            key = CLEAN_SNR if db == "mitdb" else snr_of[rec]
            # One unit per noisy segment: counts per (record, segment) for the bootstrap.
            for lo, hi in spans:
                pk = [v for v in o["peaks"] if lo <= v < hi]
                sc = D.score({"fs": o["fs"], "peaks": pk}, D.reference_beats(clean, [(lo, hi)]))
                per.setdefault(key, []).append((sc["tp"], sc["fn"], sc["fp"]))
                QX.record(archive.scenario(archive.bench_tag(), "nstdb", f"snr_{key}", "MIT-BIH beat labels (atr)",
                                           snr_dB=key, noise=None if db == "mitdb" else data.nstdb_info(rec)[2],
                                           clean_record=clean),
                          rec, d, {"fs": o["fs"], "peaks": pk}, D.reference_beats(clean, [(lo, hi)]), None,
                          snr=None if db == "mitdb" else float(key), noise=None if db == "mitdb" else data.nstdb_info(rec)[2],
                          unit=lo)
        for key, v in per.items():
            tp, fn, fp = (np.asarray(c, float) for c in zip(*v))
            res[(d, key)] = {"tp": int(tp.sum()), "fn": int(fn.sum()), "fp": int(fp.sum()), "units": len(v),
                             "per_unit": (tp, fn, fp),
                             "se": tp.sum() / (tp.sum() + fn.sum()), "ppv": tp.sum() / (tp.sum() + fp.sum()),
                             "se_ci": stats.boot_ratio_ci(tp, tp + fn, nb, seed),
                             "ppv_ci": stats.boot_ratio_ci(tp, tp + fp, nb, seed)}
    # The paired comparison with the pipeline on the same segments (the units are in the same order per detector).
    for (d, s), v in res.items():
        a = res.get((REF_DET, s))
        if d == REF_DET or a is None:
            continue
        for k, j in (("se", 1), ("ppv", 2)):
            q = stats.paired_ratio(a["per_unit"][0], a["per_unit"][0] + a["per_unit"][j], v["per_unit"][0],
                                   v["per_unit"][0] + v["per_unit"][j], nb, seed)
            v[f"d_{k}"], v[f"d_{k}_ci"], v[f"d_{k}_p"] = q["d"], q["ci"], q["p"]
    # Holm within each column of a table (the detectors compared with the pipeline at one SNR, one rate at a time).
    for s in snrs:
        for k in ("se", "ppv"):
            vs = [v for (d, s2), v in res.items() if s2 == s and f"d_{k}_p" in v]
            for v, h in zip(vs, stats.holm([v[f"d_{k}_p"] for v in vs])):
                v[f"d_{k}_p_holm"] = float(h)
    lab = ["clean" if s == CLEAN_SNR else f"{s} dB" for s in snrs]
    tabs, scores = [], []
    for what, key in (("Sensitivity", "se"), ("PPV", "ppv")):
        rows = [[D.label(d) + (" (reference row)" if d == REF_DET else "")]
                + [_cell(res[(d, s)][key], *res[(d, s)][key + "_ci"],
                         stats.highlight(res[(d, s)].get(f"d_{key}_ci"), res[(d, s)].get(f"d_{key}_p_holm"),
                                         higher=True)) if (d, s) in res else "–"
                   for s in snrs] for d in dets]
        tabs += [f"### {what} (%) [95 % CI], {', '.join(noise)}", "",
                 (f"Bold: the paired 95 % interval of the difference with {D.label(REF_DET)} on the same resampled "
                  "segments excludes 0 above after Holm adjustment within the column (the detectors compared at "
                  "one SNR)."), "",
                 report.table(["Detector"] + lab, rows, [None] * (len(snrs) + 1)), ""]
    for (d, s), v in res.items():
        row = {"detector": d, "snr": s, **{k: v[k] for k in ("tp", "fn", "fp", "se", "ppv", "units")},
               "se_low": v["se_ci"][0], "se_high": v["se_ci"][1], "ppv_low": v["ppv_ci"][0],
               "ppv_high": v["ppv_ci"][1]}
        for k in ("se", "ppv"):
            if f"d_{k}" in v:
                row[f"d_{k}"], (row[f"d_{k}_low"], row[f"d_{k}_high"]) = v[f"d_{k}"], v[f"d_{k}_ci"]
                row[f"d_{k}_p"], row[f"d_{k}_p_holm"] = v[f"d_{k}_p"], v.get(f"d_{k}_p_holm")
        scores.append(row)
    folder = report.run_dir("ecg-r-peak-detection", "nstdb", args.out or None)
    num = [s for s in snrs if s != CLEAN_SNR]
    fig, axs = plt.subplots(1, 2, figsize=(2 * style.PANEL_W_IN, style.PANEL_H_IN + 0.4), sharex=True)
    for ax, key, yl in ((axs[0], "se", "Se (%)"), (axs[1], "ppv", "PPV (%)")):
        for d in dets:
            col, mk = style.method_style(D.index(d))
            y = [100 * res[(d, s)][key] for s in num]
            lo = [100 * res[(d, s)][key + "_ci"][0] for s in num]
            hi = [100 * res[(d, s)][key + "_ci"][1] for s in num]
            ax.plot(num, y, marker=mk, color=col, ms=4, lw=1.2, label=D.label(d))
            ax.fill_between(num, lo, hi, color=col, alpha=style.CI_ALPHA, lw=0)
        ax.set_xlabel("SNR (dB)")
        ax.set_ylabel(yl)
        ax.invert_xaxis()
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.legend(*axs[0].get_legend_handles_labels(), frameon=False, loc="lower center", ncol=min(len(dets), style.GRID_COLS))
    _pdf, png = style.save(fig, folder / "figures", "se_ppv_vs_snr")
    head = headline(scores)
    md = [f"# {TITLE}", "", (f"OSET commit {prov}, run {metadata.today()}. Generated by `python -m {MODULE}` "
          f"({' '.join(sys.argv[1:]) or 'default arguments'}). Protocol: config/protocol.json. Review: "
          f"{config.REVIEW}."), "", f"> {sl['disclosure']}", "", "## Summary", "",
          (f"{len(dets)} R-peak detectors under electrode-motion noise, scored beat by beat (EC57) against the "
          "cardiologists' beat labels."), ""] + report.headline_md(head) + ["", "## Data", "",
          (f"**MIT-BIH Noise Stress Test Database** {data.db_info('nstdb')['version']} "
           f"({data.db_info('nstdb')['licence']}; {data.db_info('nstdb')['page']}): records {', '.join(cleans)} of "
           f"the MIT-BIH arrhythmia database with {', '.join(noise)} noise at {', '.join(str(s) for s in num)} dB "
           f"in {len(spans)} two-minute segments per record ({len(noisy)} noisy records). Reference: the beat "
           "labels of the clean records in the same segments."), "", "### Counts (from the data)", "",
          report.table(["Stage", "Count", "Note"], [
              ["noisy records", len(noisy), ", ".join(noisy)], ["clean records", len(cleans), ", ".join(cleans)],
              ["noisy segments per record", len(spans), "two minutes each"],
              ["beats per record in the segments", sum(len(D.reference_beats(c, spans)) for c in cleans),
               "summed over the clean records; every one ends as TP or FN"]], [None, "d", None]), "",
          "## Methods", "", D.methods_table(dets, folder), "",
          "## Protocol", "", ("ANSI/AAMI EC57 beat-by-beat matching within ±150 ms (optimal one-to-one "
          "assignment); the noisy segments start after the first 5 minutes, so the EC57 learning period is outside "
          "them, and records 118 and 119 have no ventricular flutter. Se and PPV pooled over the segments, with 95 % "
          f"{stats.CI_METHOD} intervals (B = {config.protocol()['bootstrap']['resamples']}, seed "
          f"{config.protocol()['bootstrap']['seed']}; the unit is the (record, segment): the segments of one noisy "
          "record are separated by clean stretches). 'clean': the same segments of the clean records (the "
          "noise-free baseline)."), "", "## Results", ""] + tabs + [
          "### Figures", "", (f"**Figure 1.** Se (%, left) and PPV (%, right) against the SNR (dB) of the noisy "
          f"records, one curve per detector; bands: 95 % {stats.CI_METHOD} intervals; {len(noisy)} noisy records, "
          f"{len(spans)} segments each. ![snr](figures/{png})"), "", "## Limitations", "",
          LIMITS, "", "## References", ""] + report.references(("nstdb", "mitdb"), (
              ("ANSI/AAMI EC57:2012. Testing and reporting performance results of cardiac rhythm and ST segment "
              "measurement algorithms."),)) + ["", "## How to reproduce", ""] + report.reproduce(
                  MODULE, sys.argv[1:], time.time() - t0, ("nstdb", "mitdb")) + [""]
    meta = metadata.build("ecg-r-peak-detection", "nstdb", ["nstdb", "mitdb"], {d: D.call(d) for d in dets},
                          {"records": noisy, "clean": cleans}, {"spans": spans, "noise": noise})
    report.finish("ecg-r-peak-detection", "nstdb", folder, "\n".join(md), scores, meta, TITLE, head, sl.get("data_use"))
    print("nstdb peaks: done", file=sys.stderr)
    return res


if __name__ == "__main__":
    main()
