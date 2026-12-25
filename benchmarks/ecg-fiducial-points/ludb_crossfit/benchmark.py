"""LUDB, 5-fold record-level cross-fitting: the Bayesian fusion trained against the cardiologists, each LUDB record
scored with a calibration fitted on the four folds that do not hold it, beside every other method on the same 200
records.

    python -m benchmarks.ecg_fiducial_points.ludb_crossfit [--methods all] [--workers N] [--limit N] [--no-cache]
                                                       [--out DIR] [--allow-dirty]

Protocol (config/protocol.json, crossfit):
- Folds: config/splits/ludb_crossfit.json, the 200 LUDB record names sorted as strings, permuted with
  numpy.random.default_rng(seed).permutation (seed 0), the i-th record of the permutation in fold (i mod 5) + 1
  (benchmarks.config.build_splits.fold_assignment): 5 disjoint folds of 40 records covering LUDB. The fold lists are
  frozen (their sha256 in protocol.json, frozen_lists).
- Training errors (benchmarks/ecg-fiducial-points/bayes_calibrate.py, training_errors with the records given): every
  method of the shipped cardiologists' calibration (the per-beat median "ours", wavedet and the third method per
  wave, with their stored parameters) on every record, one error per record and point (the median over its matched
  beats), computed once.
- Calibrations: per fold k, bayes_calibrate.fit_calibration on the training errors of the other four folds (160
  records), with the methods and third methods of the shipped calibration, written to
  results/<run>/crossfit/fold_<k>.json (benchmark-only files; the shipped calibrations are read, never written).
- Scoring: each record of fold k delineated by ecg_delineate_12lead(x, fs, leads, fiducial_source="bayes",
  bayes_reference="cardiologists", bayes_calibration=<fold_k.json>) and scored as benchmarks.ecg_fiducial_points.
  ludb_across scores (the across-lead reference beats, the statistics of the framework, the record bootstrap), with
  the per-beat median as the reference row.
- Every other method of --methods (the delineators and the external methods, as in ludb_across) is scored on the
  same 200 records, from the same raw outputs as ludb_lead and ludb_across (the delineation cache and the run
  archive are shared: no method runs again when those benchmarks ran first), so that the paired comparison of the
  cross-fitted fusion with each method exists: Δ = fusion − method on the keys both score, the same resampled
  records, Holm within each point's table (the methods compared, one statistic at a time).
- --limit N keeps the first N records of each fold (for the fit and the scoring).

Data use: every LUDB record was seen during development; cross-fitting only keeps each scored record out of the
calibration that scores it. The third method per wave was chosen on the LUDB tuning half before this benchmark and is
not re-selected per fold: that selection is not cross-fitted (stated in the report).

Revision History:
    2026: First release (protocol_version 2)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys
import time

from benchmarks.common import archive, config, data, metadata, report, runner
from benchmarks.ecg_fiducial_points import framework, ludb, raw
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.ludb_crossfit import crossfit as CF
from benchmarks.ecg_fiducial_points.scoring import KEYS, Rows, ludb_rows

MODULE = "benchmarks.ecg_fiducial_points.ludb_crossfit"
BENCH = "ludb_crossfit"
TITLE = "Delineation: LUDB, 5-fold cross-fitted Bayesian fusion (cardiologists, across leads)"
HEADLINE_KEYS = ("qrs_onset", "qrs_offset", "t_offset", "QT")
HEADLINE_LABEL = "LUDB across, cross-fitted"
#: the methods of this benchmark (config/methods.json, crossfit_methods): the reference row first
SPECS = {m["key"]: m for m in config.methods()["crossfit_methods"]}
CROSSFIT = "bayes_cardiologists_crossfit"
STAGE = "crossfit"              # the cache stage of the cross-fitted delineations
SHA_CHARS = 12                  # characters of a fold calibration's digest in its cache name
REFERENCE = """Reference: **the cardiologists, across leads**, as in ludb_across: per reference beat, the earliest
onset and the latest end over the leads that mark the beat (peaks: the median over those leads)."""
LIMITS = """- Every LUDB record was seen during development: these are cross-fitted validation numbers, not test numbers.
- The methods fused and the third method per wave were chosen on the LUDB tuning half before this benchmark; only the
  fusion's statistics (bias, SD, covariance, weights) are refitted per fold, the selection is not.
- The point fusion only: the feature fusion (ecg_features_12lead, fuse_features=True) is not cross-fitted.
- 10 s records: about 11 beats each; the record is the unit of the bootstrap ({nscored} records scored)."""


def register():
    """Add the methods of this benchmark to benchmarks.ecg_fiducial_points.methods (labels, parameter records, figure
    slots), the cross-fitted fusion with a placeholder calibration (each fold's file is passed per record).
    Returns the keys added, for unregister."""
    added = []
    for k, s in SPECS.items():
        if k not in M.METHODS:
            M.METHODS[k] = (s["label"], s["kwargs"], s.get("training"))
            M.SPECS[k] = s
            added.append(k)
    return added


def unregister(keys):
    """Remove the methods register added, so that benchmarks run after this one in the same process (run_all)
    keep their own method lists."""
    for k in keys:
        M.METHODS.pop(k, None)
        M.SPECS.pop(k, None)


def fusion_comparisons(rows, methods, recs):
    """{point: {method: stats.paired of the cross-fitted fusion against the method}} (Δ = fusion − method on the keys
    both score, the same resampled records), Holm within each point's table (stats.holm_family)."""
    from benchmarks.common import stats
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    out = {}
    for k in KEYS:
        f = framework.keyed(rows[CROSSFIT], k, recs)
        out[k] = {m: stats.paired(framework.keyed(rows[m], k, recs), f, nb, seed) for m in methods if m != CROSSFIT}
        stats.holm_family(list(out[k].values()))
    return out


_CMP = {}                       # (id of rows, methods) -> fusion_comparisons (computed once for the page and the rows)


def _comparisons(rows, methods, recs):
    key = (id(rows), tuple(methods))
    if key not in _CMP:
        _CMP.clear()
        _CMP[key] = fusion_comparisons(rows, methods, recs)
    return _CMP[key]


def fusion_vs_methods(rows, methods, recs):
    """The report section: per point, the cross-fitted fusion paired with every other method on the same records."""
    from benchmarks.common import stats
    cmp = _comparisons(rows, methods, recs)
    alpha = config.protocol()["alpha"]
    lines = [f"### The cross-fitted fusion against every method (paired, the same {len(set(recs))} records)", "",
             (f"Δ = {M.label(CROSSFIT)} − method on the keys both score (ms; the same resampled records; Δ abs. "
              "robust bias compares the magnitudes). Holm within each point's table (the methods compared, one "
              f"statistic at a time; α = {alpha:g}); the wording states the Holm-adjusted ΔRMS: 'lower by' means "
              "a smaller fusion error. Every record was seen during development (validation numbers)."), ""]
    for k in KEYS:
        c = cmp[k]
        if not c:
            continue
        body = [[M.label(m), q["n"], q["records"], framework.ci(q["d_rms"], q["d_rms_ci"]),
                 framework.ci(q["d_rbias"], q["d_rbias_ci"]), framework.ci(q["d_rsd"], q["d_rsd_ci"]),
                 stats.verdict(q["d_rms"], q["d_rms_ci"], q.get("d_rms_p_holm")), q["d_rms_p"], q.get("d_rms_p_holm")]
                for m, q in c.items()]
        lines += [f"**{framework.LABELS[k]}** ({len(c)} comparisons per statistic in the Holm family).", "",
                  report.table(["Method", "Common pairs", "Records", "ΔRMS (ms) [95 % CI]",
                                "Δ abs. robust bias (ms) [95 % CI]", "Δrobust SD (ms) [95 % CI]",
                                "Fusion ΔRMS, Holm", "p (ΔRMS)", "p (Holm)"], body,
                               [None, "d", "d", None, None, None, None, ".4f", ".4f"]), ""]
    return lines


def fusion_vs_methods_rows(rows, methods, recs):
    """scores.csv rows (part "fusion_vs_methods"): the paired differences with their raw and Holm-adjusted p."""
    out = []
    for k, c in _comparisons(rows, methods, recs).items():
        for m, q in c.items():
            row = {"part": "fusion_vs_methods", "method": m, "point": k, "fusion": CROSSFIT, "common_pairs": q["n"],
                   "records": q["records"]}
            for d in ("d_rms", "d_sd", "d_rbias", "d_rsd"):
                row[d], (row[f"{d}_low"], row[f"{d}_high"]) = q[d], q[f"{d}_ci"]
                row[f"{d}_p"], row[f"{d}_p_holm"] = q.get(f"{d}_p"), q.get(f"{d}_p_holm")
            out.append(row)
    return out


def delineate_record(rec, cal_path):
    """The raw output (raw.record's layout, one window) of the cross-fitted fusion on LUDB record `rec` with the
    calibration `cal_path`."""
    from oset.ecg.delineation import ecg_delineate_12lead
    try:
        x, fs, names = data.read_record("ludb", rec)
        with raw.fusion_trace() as tr:
            t0 = time.perf_counter()
            out = ecg_delineate_12lead(x, fs, names, fiducial_source="bayes", bayes_reference=CF.REFERENCE,
                                       bayes_calibration=str(cal_path))
            sec = time.perf_counter() - t0
        n = int(x.shape[1])
        return {"db": "ludb", "rec": rec, "method": CROSSFIT, "fs": fs, "names": names, "n": n, "span": [0, n],
                "windows": [raw.window_output(out, 0, (0, n), tr)], "seconds": [sec]}
    except Exception as e:      # noqa: BLE001 - a failed record is reported, not fatal
        return raw._failed(e)


def _task(rec, cal_path, sha, use_cache):
    return runner.cached(STAGE, "ludb", f"{CROSSFIT}_{sha}", rec, lambda: delineate_record(rec, cal_path), use_cache)


def main(argv=None):
    added = register()
    try:
        return _main(argv)
    finally:
        unregister(added)


def _main(argv):
    args = framework.parser(__doc__).parse_args(argv)
    msg = data.require("ludb")
    if msg:
        print(f"{BENCH}: {msg}")
        return None
    prov = metadata.require_clean(args.allow_dirty)
    prot = config.protocol()["crossfit"]
    sp = config.split(prot["split"])
    fold_list = [(k, v[:args.limit or None]) for k, v in CF.folds(sp)]
    recs = sorted((r for _, v in fold_list for r in v), key=int)
    folder = report.run_dir("ecg-fiducial-points", BENCH, args.out or None)
    # Training errors once, a calibration per fold, then each record delineated with its fold's calibration.
    te = CF.training_errors(recs, args.workers)
    paths = CF.fit_folds(te, fold_list, folder / "crossfit")
    # Every method on the same records (the raw outputs of ludb_lead and ludb_across: cached, archived).
    others = [m for m in framework.select_methods(args) if m != CROSSFIT]
    if M.DEFAULT not in others:
        others.insert(0, M.DEFAULT)
    from benchmarks.common.external import records as external
    out = framework.raw_outputs("delin", "ludb", raw.ludb_record, recs, others, args, ext_fn=external.ludb_record,
                                prefetch=framework.prefetcher("ludb", args))
    out[CROSSFIT] = {}
    for k, frecs in fold_list:
        path, digest = paths[k]
        res = runner.pmap(_task, frecs, (path, digest[:SHA_CHARS], not args.no_cache), args.workers,
                          f"{STAGE} {k}")
        out[CROSSFIT].update({r: o for r, o in zip(frecs, res)})
    # The cross-fitted fusion right after the 12SL-trained fusion (or after the reference row).
    methods = list(others)
    methods.insert(methods.index("bayes") + 1 if "bayes" in methods else methods.index(M.DEFAULT) + 1, CROSSFIT)
    rows, failed = {}, {}
    for m in methods:
        a = Rows()
        for rec in recs:
            o = out[m][rec]
            if "error" in o:
                failed.setdefault(m, []).append(rec)
                o = {"fs": ludb.LUDB_FS, "windows": [], "failure": archive.failure_kind(o)}
            a.extend(ludb_rows(o, rec)[0])
        rows[m] = a.arrays()
    if archive.recording():
        from benchmarks.ecg_fiducial_points import export
        from benchmarks.ecg_fiducial_points.scoring import ludb_reference
        export.ludb_record_info([str(r) for r in recs], ludb.LUDB_FS)
        export.delineation("across_crossfit", "ludb", rows, ludb.LUDB_FS, out,
                           reference="cardiologists (LUDB, across-lead extremes)",
                           ref_ctx={str(r): export.ludb_ref_context(ludb_reference(str(r)), ludb.LUDB_FS) for r in recs},
                           params={"seed": prot["seed"],
                                   "folds": {k: {"records": [str(r) for r in v], "calibration_sha256": paths[k][1]}
                                             for k, v in fold_list}},
                           lists=export.list_membership(["ludb", "ludb_crossfit"]))
    sl = {"split": prot["split"], "list": "all folds", "records": recs, "locked": False,
          "data_use": config.data_use(prot["split"], fold_list[0][0]), "history": sp["history"]["all"],
          "disclosure": (f"Scored list: `{prot['split']}`, every fold ({len(recs)} records), each record scored "
                         "with the calibration fitted on the other folds. Data use: "
                         f"{config.data_use(prot['split'], fold_list[0][0])}.")}
    if args.limit:
        sl["disclosure"] += f" Subset: the first {args.limit} records of each fold (--limit {args.limit})."
    consort = [("records scored", len(recs), f"{len(fold_list)} folds"),
               *[(f"fold {k.split('_')[1]}", len(v), "scored with the calibration of the other folds")
                 for k, v in fold_list],
               ("training records per calibration", len(recs) - len(fold_list[0][1]), "the other folds"),
               ("records failed in the training errors", len(te["failed"]), "left out of the fits")]
    consort += [(f"records failed: {M.label(m)}", len(v), "every point a miss") for m, v in failed.items()]
    spec = {"application": "ecg-fiducial-points", "benchmark": BENCH, "module": MODULE, "title": TITLE, "dbs": ("ludb",),
            "keys": KEYS, "ref_label": "cardiologists, across leads (LUDB)",
            "convention": "LUDB across leads: one row per (reference beat, point), the method's global beat points",
            "data": (ludb.DATA.format(nrec=len(data.records("ludb")), ntune=len(config.split("ludb")["lists"]["tune"]),
                                      nval=len(config.split("ludb")["lists"]["validation"]), **data.db_info("ludb"))
                     + "\n\n" + ludb.REF_BEATS),
            "reference": REFERENCE, "limitations": LIMITS.format(nscored=len(recs)), "consort": consort,
            "headline_keys": HEADLINE_KEYS, "headline_label": HEADLINE_LABEL,
            "summary": ("The cardiologist-trained Bayesian fusion, 5-fold cross-fitted on LUDB (each record scored "
                        "with a calibration that never saw it), against the untrained per-beat median and, paired, "
                        "against every other method on the same 200 records."),
            "extra": fusion_vs_methods(rows, methods, recs),
            "scores_extra": fusion_vs_methods_rows(rows, methods, recs),
            "meta": {"failed": failed, "crossfit": {"folds": {k: v for k, v in fold_list}, "seed": prot["seed"],
                                                    # (not taped: written under this run's results folder,
                                                    # fitted again identically in a replay)
                                                    "calibrations": {k: metadata.file_record.__wrapped_untaped__(p)
                                                                     for k, (p, _) in paths.items()},
                                                    "training_failed": te["failed"]}}}
    framework.write_report(spec, args, prov, methods, rows, sl, [], ludb.LUDB_FS)
    print(f"{BENCH}: done", file=sys.stderr)
    return rows


if __name__ == "__main__":
    main()
