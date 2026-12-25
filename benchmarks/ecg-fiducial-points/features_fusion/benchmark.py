"""Fused features against features from fused points: the global PR, P duration, QRS duration and QT of
oset.ecg.features.ecg_features_12lead read from the fused global points (the default) or fused directly across
delineators (fuse_features=True), against the cardiologists first and GE 12SL second, on records not used to fit
either calibration.

    python -m benchmarks.ecg_fiducial_points.features_fusion [--workers N] [--limit N] [--no-cache] [--out DIR]
                                                         [--allow-dirty]

Protocol:
- Methods (per reference, each calibrated to it on its training records only, with the shipped calibrations as
  shipped; config/methods.json, feature_fusion_methods):
  * "Fused points (OSET)" (the default features, the reference row of this benchmark):
    oset.ecg.delineation.ecg_delineate_12lead(x, fs, leads, bayes_reference=<ref>), the default delineation whose
    global points are the Bayesian fusion of several delineators, the intervals read from its global points
    (oset.ecg.features.ecg_features_12lead.method_intervals, as ecg_features_12lead with global_intervals
    "global_points"); computed by benchmarks.ecg_fiducial_points.features_calibrate (values "default");
  * "Fused features (OSET)": every delineator of the feature calibration
    (oset/data/ecg_features_12lead_fusion_<ref>.json) run on the record by ecg_delineate_12lead with its stored
    parameters, each interval fused across them with oset.generic.statistics.fusion_blue(row, calibration,
    gate=40.0), as ecg_features_12lead with fuse_features=True computes it (``fused`` below);
  * "Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET)" (context only):
    ecg_delineate_12lead(x, fs, leads, fiducial_source="per_beat_median", delineator={"t_end_rule": "fusion",
    "p_end_edge_rule": "knee"}) without any fusion, the method named "ours" in the point-fusion calibration; it is
    not the delineation benchmarks' "Per-beat median (OSET)" (whose delineator options are the defaults).
- Records and references (one value per record and interval; the record is the unit of every statistic and of the
  bootstrap, so every RMS here is over records):
  * cardiologists: the LUDB validation list (config/splits/ludb.json; the reference interval of a record is the
    median over its reference beats of the interval between the earliest onset and the latest end over the 12
    leads) and the QTDB validation list (qtdb.json; the processed windows of the delineation benchmarks over the
    annotated beats, each method's interval the median over the windows holding q1c beats, the reference the
    median over those beats; the fused features of a QTDB record fuse these per-record method values, the values
    the calibration was fitted on). LUDB and QTDB have no unseen test data (every record was seen during
    development): these are validation numbers on records seen during development;
  * 12SL: the validation list of the configured PTB-XL split (ptbxl_split, by default ptbxl_patient_v2: fold 9,
    no patient of a list used during development), against GE 12SL's global intervals (PTB-XL+). The test list is
    never scored here. (The run of 2026-12-20 scored the locked legacy test list, which is therefore spent.)
  The calibrations were fitted on the tuning lists only (LUDB and QTDB "tune", PTB-XL legacy "tune"); no scored
  record was used to fit them. The cardiologists' calibrations are the shipped ones, fitted on the LUDB and QTDB
  tuning halves; the cross-fitted score of the point fusion is benchmarks.ecg_fiducial_points.ludb_crossfit.
- Statistics (one value per record): robust bias (the median error) and robust SD (1.4826 × MAD), the mean, the SD
  and the RMS over records, with 95 % record-bootstrap intervals; the paired comparison of each method with the
  fused points on the records both give (benchmarks.common.stats.paired), bold only when its interval excludes 0
  after Holm adjustment within the table (the methods compared, one statistic at a time); misses (a record where the reference gives the interval and a method does not) are counted,
  not scored. Two methods with identical values on every record are reported as one.

Revision History:
    2026: First release (ecg-diagnosis migration, step 4b)
    2026: protocol_version 2: validation lists only (the locked PTB-XL test list is never scored), robust
          statistics, the bold rule, the identical-output check, a distinct label for the per-beat median

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import sys
import time
import warnings

import numpy as np

from benchmarks.common import archive, config, data, metadata, models, report, runner, stats
from benchmarks.common.stats import paired
from benchmarks.ecg_fiducial_points import features_calibrate as FC

MODULE = "benchmarks.ecg_fiducial_points.features_fusion"
TITLE = "Delineation: fused features against features from fused points"
BENCH = "features_fusion"
INTERVALS = tuple(FC.REF_POINTS)
LABELS = {"PR_interval_ms": "PR", "P_dur_ms": "P duration", "QRS_dur_ms": "QRS duration", "QT_interval_ms": "QT"}
#: key -> the method's entry of config/methods.json (feature_fusion_methods: label, function, kwargs, training)
SPECS = {m["key"]: m for m in config.methods()["feature_fusion_methods"]}
METHODS = tuple(SPECS)          # "fused_points", "fused_features", "per_beat_median"
METHOD_LABELS = {k: m["label"] for k, m in SPECS.items()}
#: the name of the per-beat median in the shipped calibrations (ecg_features_12lead's fused_method default)
CAL_PER_BEAT_MEDIAN = "ours"
GATE_MS = SPECS["fused_features"]["kwargs"]["gate"]     # ms: the outlier gate (ecg_features_12lead's default 40)
#: the reference row of this benchmark's paired comparisons: the default features of ecg_features_12lead
REF_ROW = "fused_points"


def sets():
    """(reference, database, split file, list) in the order of the report: cardiologists first, then 12SL; only
    validation lists (the PTB-XL list of the ptbxl_split switch)."""
    return (("cardiologists", "ludb", "ludb", "validation"), ("cardiologists", "qtdb", "qtdb", "validation"),
            ("12sl", "ptbxl", config.ptbxl_split_name(), "validation"))


DB_LABEL = {"ludb": "LUDB", "qtdb": "QTDB", "ptbxl": "PTB-XL"}


def fused(units, reference):
    """The fused features of every unit ("Fused features (OSET)"): oset.generic.statistics.fusion_blue(row,
    calibration, gate=GATE_MS) over the methods of the shipped feature calibration, fused only where the per-beat
    median gives the interval (ecg_features_12lead._fuse on the stored method values)."""
    from oset.ecg.features.ecg_features_12lead import _load_feature_calibration
    from oset.generic.statistics.fusion_blue import fusion_blue
    cal = _load_feature_calibration(None, reference)
    out = []
    for u in units:
        f = {}
        for q, c in cal["quantities"].items():
            row = np.array([np.nan if u["values"][m][q] is None else u["values"][m][q] for m in c["method_names"]])
            if CAL_PER_BEAT_MEDIAN in c["method_names"] and u["values"][CAL_PER_BEAT_MEDIAN][q] is None:
                f[q] = None     # the wave's presence is the per-beat median's, as in ecg_features_12lead
                continue
            est = fusion_blue(row, c, gate=GATE_MS)[0]
            f[q] = float(est) if np.isfinite(est) else None
        out.append(f)
    return out


def errors(units, reference, sid=None):
    """{method: {interval: {key: (record, error ms)}}} and the misses {method: {interval: count}}; with `sid` (an
    archive scenario) every (record, interval, method) value is written to the archive's values table."""
    fu = fused(units, reference)
    t = archive.table("values") if sid else None
    err = {m: {q: {} for q in INTERVALS} for m in METHODS}
    miss = {m: dict.fromkeys(INTERVALS, 0) for m in METHODS}
    for u, f in zip(units, fu):
        vals = {"fused_points": u["values"]["default"], "fused_features": f,
                "per_beat_median": u["values"][CAL_PER_BEAT_MEDIAN]}
        for q in INTERVALS:
            r = u["ref"][q]
            if r is None:
                continue
            for m in METHODS:
                v = vals[m][q]
                if t is not None:
                    x = np.nan if v is None else v
                    t.add(scenario_id=sid, record=u["rec"], lead="global", method=m, entry=q, unit="ms",
                          ref_value=r, method_value=x, error=x - r)
                if v is None:
                    miss[m][q] += 1
                else:
                    err[m][q][(u["db"], u["rec"], q)] = (u["rec"], v - r)
    return err, miss


def evaluate_set(err, miss, n_boot, seed):
    """{interval: {method: {err statistics, ci, paired comparison with REF_ROW, misses}}} and the identical pairs
    {interval: {method: twin}} of one (reference, database) set."""
    out, twins = {}, {}
    for q in INTERVALS:
        out[q], twins[q] = {}, {}
        seen = {}
        for m in METHODS:
            vals = err[m][q]
            sig = tuple(sorted((k, round(v[1], 6)) for k, v in vals.items()))
            if sig in seen and vals:
                twins[q][m] = seen[sig]
            seen.setdefault(sig, m)
            recs = [v[0] for v in vals.values()]
            e = [v[1] for v in vals.values()]
            out[q][m] = {"err": stats.error_stats(e, recs), "ci": stats.boot_error_ci(e, recs, n_boot, seed),
                         "miss": miss[m][q],
                         "cmp": (paired(err[REF_ROW][q], vals, n_boot, seed)
                                 if m != REF_ROW and m not in twins[q] else None)}
        # Holm within the interval's table (the methods compared with REF_ROW, one statistic at a time).
        stats.holm_family([out[q][m]["cmp"] for m in out[q]])
    return out, twins


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--workers", type=int, default=runner.DEFAULT_WORKERS)
    ap.add_argument("--limit", type=int, default=0, help="only the first N records of each list (0: all; reported)")
    ap.add_argument("--no-cache", action="store_true")
    ap.add_argument("--out", default="")
    ap.add_argument("--allow-dirty", action="store_true")
    args = ap.parse_args(argv)
    t0 = time.time()
    msg = data.require("ludb", "qtdb", "ptbxl", "ptbxl_plus")
    if msg:
        print(f"{BENCH}: {msg}")
        return None
    prov = metadata.require_clean(args.allow_dirty)
    prot = config.protocol()
    n_boot, seed = prot["bootstrap"]["resamples"], prot["bootstrap"]["seed"]
    results, lists, scores = [], [], []
    for ref, db, split, which in sets():
        sp = config.split(split)
        recs = [str(r) for r in sp["lists"][which]][:args.limit or None]
        methods = FC.point_methods(ref)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            units, failed = FC.collect(db, recs, methods, ref, args.workers, not args.no_cache)
        sid = (archive.scenario(archive.bench_tag(), db, f"{ref}_{which}", ref, split=f"{split}/{which}")
               if archive.recording() else None)
        err, miss = errors(units, ref, sid)
        ev, twins = evaluate_set(err, miss, n_boot, seed)
        lists.append((ref, db, split, which, len(recs), len(units), failed, sp["history"][which],
                      config.data_use(split, which)))
        results.append((ref, db, ev, twins))
        for q in INTERVALS:
            for m in METHODS:
                r = ev[q][m]
                row = {"reference": ref, "database": db, "list": f"{split}/{which}", "interval": q, "method": m,
                       "miss": r["miss"], "identical_to": twins[q].get(m)}
                if r["err"]:
                    row.update({f"err_{k}": v for k, v in r["err"].items()})
                for k, c in r["ci"].items():
                    row[f"ci_{k}_low"], row[f"ci_{k}_high"] = c
                c = r["cmp"]
                if c:
                    row.update({"common_records": c["records"], "d_rms": c["d_rms"], "d_rms_low": c["d_rms_ci"][0],
                                "d_rms_high": c["d_rms_ci"][1], "d_rbias": c["d_rbias"],
                                "d_rbias_low": c["d_rbias_ci"][0], "d_rbias_high": c["d_rbias_ci"][1],
                                "d_rsd": c["d_rsd"], "d_rsd_low": c["d_rsd_ci"][0], "d_rsd_high": c["d_rsd_ci"][1],
                                "p": c["p"]})
                    for k in ("d_rms", "d_rbias", "d_rsd"):
                        row[f"{k}_p"], row[f"{k}_p_holm"] = c.get(f"{k}_p"), c.get(f"{k}_p_holm")
                scores.append(row)
    folder = report.run_dir("ecg-fiducial-points", BENCH, args.out or None)
    md = _report(results, lists, prov, args, time.time() - t0, folder)
    meta = metadata.build("ecg-fiducial-points", BENCH, ["ludb", "qtdb", "ptbxl", "ptbxl_plus"], list(METHODS),
                          split={f"{s[1]}": f"{s[2]}/{s[3]}" for s in sets()}, argv=argv,
                          extra={"gate_ms": GATE_MS, "calibrations": {r: report.rel(FC.OUT[r], data.NEW)
                                                                      for r in FC.REFERENCES}})
    report.finish("ecg-fiducial-points", BENCH, folder, md, scores, meta, TITLE, headline(scores),
                  "validation (LUDB and QTDB: records seen during development; PTB-XL: records not seen)")
    print(f"{BENCH}: done", file=sys.stderr)
    return results


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def _ci(r, key, spec="+.1f"):
    v, lo, hi = _f(r.get(f"err_{key}")), _f(r.get(f"ci_{key}_low")), _f(r.get(f"ci_{key}_high"))
    if not np.isfinite(v):
        return "–"
    return f"{v:{spec}} [{lo:{spec}}, {hi:{spec}}]" if np.isfinite(lo) and np.isfinite(hi) else f"{v:{spec}}"


def _highlight(r, key):
    return stats.highlight((_f(r.get(f"{key}_low")), _f(r.get(f"{key}_high"))), _f(r.get(f"{key}_p_holm")))


def _rows(scores, ref, db, q):
    return [r for r in scores if r["reference"] == ref and r["database"] == db and r["interval"] == q]


def headline(scores):
    """The leaderboard lines from the rows of scores.csv: per reference, database and interval (QRS duration and
    QT), each method's RMS over records and robust bias with their intervals, its robust SD and its records; bold
    only when its paired interval against the fused points excludes 0 after Holm adjustment within the table
    (stats.highlight); a method identical to
    another is listed once."""
    out = []
    keys = dict.fromkeys((r["reference"], r["database"]) for r in scores)
    for ref, db in keys:
        for q in ("QRS_dur_ms", "QT_interval_ms"):
            rows = [r for r in _rows(scores, ref, db, q) if not r.get("identical_to")]
            if not rows:
                continue
            cells = [[METHOD_LABELS[r["method"]] + (" (reference row)" if r["method"] == REF_ROW else ""),
                      report.bold(_ci(r, "rms", ".2f"), _highlight(r, "d_rms")),
                      report.bold(_ci(r, "robust_bias", "+.2f"), _highlight(r, "d_rbias")),
                      report.bold(f"{_f(r.get('err_robust_sd')):.2f}", _highlight(r, "d_rsd")),
                      f"{int(_f(r.get('err_records')))}" if np.isfinite(_f(r.get("err_records"))) else "0"]
                     for r in rows]
            same = [f"{METHOD_LABELS[r['method']]} is identical to {METHOD_LABELS[r['identical_to']]}"
                    for r in _rows(scores, ref, db, q) if r.get("identical_to")]
            out += [f"**{'Cardiologists' if ref == 'cardiologists' else '12SL'}, {DB_LABEL[db]}, {LABELS[q]}** "
                    f"(one value per record; RMS over records)." + (f" {'; '.join(same)}." if same else ""), "",
                    report.table(["Method", "RMS over records (ms) [95 % CI]", "Robust bias (ms) [95 % CI]",
                                  "Robust SD (ms)", "Records"], cells, [None] * 5), ""]
    return out


def methods_section(folder):
    """The Methods section: every method's label, OSET function (linked from the report's `folder`), keyword
    arguments and training (config/methods.json, feature_fusion_methods)."""
    rows = [[m["label"], models.function_cell(m["function"], folder), f"`{models.kwargs_text(m['kwargs'])}`; "
             + m["note"], m.get("training", "–")] for m in SPECS.values()]
    return ["## Methods", "", ("Per reference `<ref>` (`12sl` or `cardiologists`), each interval read from the "
            "method's global points by `oset.ecg.features.ecg_features_12lead.method_intervals` "
            "(config/methods.json, feature_fusion_methods; the code: `benchmarks/ecg-fiducial-points/"
            "features_calibrate.py` runs the delineations, `fused` in this benchmark the feature fusion). The "
            "calibrations are the shipped ones, as shipped (their sha256 in metadata.json)."), "",
            report.table(["Method", "OSET function", "Keyword arguments", "Training"], rows, [None] * 4), ""]


def _cell(e, c, k, spec):
    """value [95 % CI] of statistic k, or the value alone, or "–"."""
    if not e or not np.isfinite(e[k]):
        return "–"
    return f"{e[k]:{spec}} [{c[k][0]:{spec}}, {c[k][1]:{spec}}]" if all(np.isfinite(c[k])) else f"{e[k]:{spec}}"


def _dcell(d, k):
    """the paired difference k [95 % CI], bold by the highlight rule (benchmarks.common.stats.highlight)."""
    if not d or not np.isfinite(d[k]):
        return "–"
    lo, hi = d[k + "_ci"]
    return report.bold(f"{d[k]:+.2f} [{lo:+.2f}, {hi:+.2f}]", stats.highlight(d[k + "_ci"], d.get(k + "_p_holm")))


def _report(results, lists, prov, args, seconds, folder):
    lines = [f"# {TITLE}", "", (f"OSET {prov}, {metadata.today()}. Protocol: benchmarks/PROTOCOL.md (protocol_version "
                                f"{config.protocol()['protocol_version']}); {config.REVIEW}; this benchmark's "
                                "protocol is in the module docstring of `benchmarks/ecg-fiducial-points/features_fusion/"
                                "benchmark.py`."), ""]
    lines += ["## Summary", "", ("The global intervals of `ecg_features_12lead` read from the fused global points (the "
              "default, the reference row here) and fused directly across the delineators (`fuse_features=True`), "
              "against the cardiologists (LUDB and QTDB validation lists, records seen during development) and GE "
              "12SL (the PTB-XL validation list, records not seen during development). One value per record: every "
              "RMS is over records. A negative difference means the method is closer to the reference than the "
              "fused points; bold only when its paired 95 % interval excludes 0 after Holm adjustment within the "
              "table (the methods compared, one statistic at a time)."), ""]
    lines += report.headline_md(headline_rows(results)) + [""]
    lines += ["## Records", ""]
    for ref, db, split, which, n, n_units, failed, hist, use in lists:
        lines.append(f"- {ref}: `{split}` / {which}, {n} records listed, {n_units} scored"
                     + (f", {len(failed)} failed ({', '.join(f['rec'] for f in failed[:5])})" if failed else "")
                     + f". Data use: {use} (split history: {hist}).")
    if args.limit:
        lines.append(f"- Only the first {args.limit} records of each list were scored (--limit).")
    for ref, db, split, which, n, *_ in lists:
        note = data.nominal_gain_note(db, [str(r) for r in config.split(split)["lists"][which]][:n],
                                      f"{db.upper()} ({which} list)") if db == "qtdb" else ""
        if note:
            lines.append(f"- {note}")
    lines += [""] + methods_section(folder)
    lines += ["## Results", "", ("Per reference, database and interval: each method's robust bias (the median error "
              "over records) and robust SD (1.4826 × MAD over records), its mean, SD and RMS over records, each with "
              "its 95 % record-bootstrap interval, and its paired differences with the fused points on the records "
              f"both give (Δ = method − fused points; Δ abs. robust bias compares magnitudes). "
              f"{METHOD_LABELS['per_beat_median']} (no fusion) is a context row."), ""]
    for ref, db, ev, twins in results:
        rows = []
        for q in INTERVALS:
            for m in METHODS:
                r = ev[q][m]
                e, c, d = r["err"], r["ci"], r["cmp"]
                lab = METHOD_LABELS[m] + (f" (identical to {METHOD_LABELS[twins[q][m]]})" if m in twins[q] else "")
                rows.append([LABELS[q], lab, e["records"] if e else 0]
                            + [_cell(e, c, k, sp) for k, sp in (("robust_bias", "+.2f"), ("robust_sd", ".2f"),
                                                                ("mean", "+.2f"), ("sd", ".2f"), ("rms", ".2f"))]
                            + [_dcell(d, k) for k in ("d_rms", "d_rbias", "d_rsd")] + [r["miss"]])
        lines += [f"### {'Cardiologists' if ref == 'cardiologists' else '12SL'}, {DB_LABEL[db]}", "",
                  report.table(["Interval", "Method", "Records", "Robust bias (ms) [95 % CI]",
                                "Robust SD (ms) [95 % CI]", "Mean over records (ms) [95 % CI]",
                                "SD over records (ms) [95 % CI]", "RMS over records (ms) [95 % CI]",
                                "ΔRMS vs fused points (ms) [95 % CI]", "Δ abs. robust bias vs fused points (ms) [95 % CI]",
                                "Δrobust SD vs fused points (ms) [95 % CI]", "Misses"], rows,
                               [None, None, "d"] + [None] * 8 + ["d"]), ""]
    lines += ["## Limitations", "",
              ("- The cardiologists' lists are validation lists on records seen during development (no fresh LUDB or "
               "QTDB records exist); the cardiologists' calibrations are the shipped ones, fitted on the tuning "
               "halves; the point fusion is cross-fitted in ludb_crossfit, the feature fusion is not."),
              ("- The cardiologists' feature calibration pools LUDB (500 Hz, the across-lead convention) and QTDB "
               "(250 Hz, two leads, annotator q1c); with 152 training records it is univariate (the methods' error "
               "covariance is not estimated), so its weights assume independent methods."),
              ("- On QTDB the fused features fuse each method's median over the record's windows (the values the "
               "calibration was fitted on), not the fusion of each window."),
              "- 12SL is an algorithm: concordance with it, not accuracy.", ""]
    lines += ["## References", ""] + report.references(["ludb", "qtdb", "ptbxl", "ptbxl_plus"]) + [""]
    lines += ["## How to reproduce", ""] + report.reproduce(MODULE, sys.argv[1:], seconds,
                                                             ["ludb", "qtdb", "ptbxl", "ptbxl_plus"])
    return "\n".join(lines)


def headline_rows(results):
    """The scores rows of `results` as headline reads them (the same rows main writes to scores.csv)."""
    out = []
    for ref, db, ev, twins in results:
        for q in INTERVALS:
            for m in METHODS:
                r = ev[q][m]
                row = {"reference": ref, "database": db, "interval": q, "method": m, "identical_to": twins[q].get(m)}
                if r["err"]:
                    row.update({f"err_{k}": v for k, v in r["err"].items()})
                for k, c in r["ci"].items():
                    row[f"ci_{k}_low"], row[f"ci_{k}_high"] = c
                if r["cmp"]:
                    for k in ("d_rms", "d_rbias", "d_rsd"):
                        row[f"{k}_low"], row[f"{k}_high"] = r["cmp"][f"{k}_ci"]
                        row[f"{k}_p_holm"] = r["cmp"].get(f"{k}_p_holm")
                out.append(row)
    return headline(out)


if __name__ == "__main__":
    main()
