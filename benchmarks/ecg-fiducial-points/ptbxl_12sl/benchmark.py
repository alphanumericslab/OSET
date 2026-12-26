"""PTB-XL against GE 12SL (PTB-XL+): the global PR, P duration, QRS duration and QT of every record of the scored
PTB-XL list.

    python -m benchmarks.ecg_fiducial_points.ptbxl_12sl [--methods all] [--tune-methods LIST] [--workers N] [--limit N]
                                                [--no-cache] [--out DIR] [--allow-dirty]

Protocol:
- Records: the ptbxl_split switch of config/protocol.json picks the split: ``by_patient_v2`` (the default and the
  only option; config/splits/ptbxl_patient_v2.json): strat_fold 10 the test pool (scored once on 2026-12-25;
  spent), 9 the validation pool, 1-8 the training pool, every patient of a previously used list left out, its
  lists frozen by their sha256. The options ``legacy_lists`` and ``by_patient`` are withdrawn (the legacy test list
  is spent). The test_set switch then picks the validation or the test list; the training pool is never
  delineated here.
- Reference: GE 12SL's global intervals (second in the reference order: concordance with a program, not truth).
- Matching: one value per record (beat id 0). A record whose delineation fails or an interval the method does not
  give counts as a miss (Se), never as an exclusion; a 12SL value of 0 is "not measured" (no
  reference point).
- Statistics: those of the framework; the record is the unit of the bootstrap (one value per record here).
- The rows of a trained method on its own training records are in sample: they are counted and reported apart
  (with ptbxl_patient_v2 there are none: the 12SL-trained fusion's training records and their patients are left
  out of every pool).
- Calibration: the shipped one, as shipped (its sha256 in metadata.json). When the benchmark-only refit on the v2
  training pool has been run (python -m benchmarks.ecg_fiducial_points.ptbxl_12sl.refit_12sl; config/protocol.json,
  refit_12sl), the fusion with the refitted calibration is scored beside it on the same records (config/methods.json,
  refit_methods), its records, seed and sha256 stated.
- The cardiologist-trained fusion (config/methods.json, cross_reference_methods; the shipped calibration, fitted on
  the LUDB tuning half) is scored beside the 12SL-trained one, out of sample: every fusion calibration against every
  reference (on LUDB the 12SL-trained fusion is scored by ludb_lead and ludb_across, the cardiologist-trained one
  cross-fitted by ludb_crossfit).
- External comparison methods (config/methods.json, external_delineators): ecg-kit 1.0's wavedet and NeuroKit2's
  ecg_delineate, given the pipeline's R peaks (benchmarks/common/external); compared methods, never references.
- ECGDeli (config/methods.json, precomputed_delineators; benchmarks/common/external/ecgdeli.py): a compared method
  whose points were computed by the PTB-XL+ authors and are read, never run; a record's global interval is the
  median over its beats of the interval of ECGDeli's own global (multilead) points, the definition chosen on the
  PTB-XL v2 training pool (never on a scored record) among three (the others, shown in an appendix: the extremes
  of its 12 lead points per beat, and PTB-XL+'s "Global" feature, the largest per-lead interval). A record without
  its points, or an interval it does not give, is a miss. It is never a reference and never the reference row.
  ecg-12lead-measurements/ptbxl_12sl reads ECGDeli's global intervals with the same loader and definition.
- Appendix pages (benchmarks.ecg_fiducial_points.extras): the secondary metrics (trimmed SD, Pearson r, median |error|,
  the IEC 60601-2-25 tolerances), the strata (heart rate, wide QRS and bundle branch block, atrial fibrillation or
  flutter, paced, the size of the reference QT), the training errors of the calibrations and the ECGDeli
  definitions; never bold.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import csv
import hashlib
import json
import sys
import time

import numpy as np

from benchmarks.common import archive, config, data, metadata, report, runner, stats
from benchmarks.common.external import ecgdeli
from benchmarks.common.external import records as external
from benchmarks.ecg_fiducial_points import export, extras, framework, raw
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.scoring import (
    FIDS,
    INTERVALS,
    LABELS,
    Rows,
    ptbxl_bounds,
    ptbxl_rows,
)

MODULE = "benchmarks.ecg_fiducial_points.ptbxl_12sl"
TITLE = "Delineation: PTB-XL against GE 12SL"
KEYS = tuple(INTERVALS)
PTBXL_FS = 500.0                # Hz: the records500 sampling rate
#: the methods run on the tuning list by default (LSIM is not trained: its tuning rows add nothing but time)
TUNE_METHODS = "bayes,per_beat_median,average,wavedet"
HEADLINE_LABEL = "12SL"
IN_SAMPLE_NOTE = " The 12SL-trained fusion's rows on its training records are in sample (counted above)."
DATA = """**PTB-XL** {version} ({licence}; {page}): 21 799 12-lead records of 10 s at 500 Hz (`records500`). The
reference is **GE 12SL's global intervals** from **PTB-XL+** {plus_version} ({plus_licence};
`features/12sl_features.csv`: `PR_Int_Global`, `P_Dur_Global`, `QRS_Dur_Global`, `QT_Int_Global`). Split:
`config/splits/{split}.json` ({derivation})."""
REFERENCE = """Reference: **GE 12SL** (second in the reference order; convention: 12SL's global intervals from its
own median beats). 12SL is concordance with a commercial program, not truth, and its conventions differ from the
cardiologists'; the rankings against the cardiologists come first."""
LIMITS = """- 12SL is an algorithm: this benchmark measures concordance with it, not accuracy. Read it after the
  cardiologist benchmarks (LUDB, QTDB, P waves), which can rank the methods differently.
- 12SL points are not compared (they lie on 12SL's own time axis); only the intervals are.
- One value per record: the record is both the pair and the bootstrap unit.
- The split is by patient (ptbxl_patient_v2): no patient of a list used during development is in any pool; the
  counts of the pools and of the patients left out are in config/splits/ptbxl_patient_v2.json."""


#: the reference of this benchmark: its key (the archive's scenario), benchmark and module names, the table of its
#: global intervals ({ecg_id: {interval: ms or None}}) and its texts; ecg_fiducial_points.ptbxl_unig runs the same
#: benchmark (run) against Uni-G with its own REF
REF = {"key": "12sl", "benchmark": "ptbxl_12sl", "module": MODULE, "title": TITLE, "label": "12SL",
       "ref_label": "GE 12SL (PTB-XL+)", "table": None, "data": DATA, "reference": REFERENCE, "limits": LIMITS,
       "headline_label": HEADLINE_LABEL, "in_sample_note": IN_SAMPLE_NOTE,
       "convention": "12SL global: each method's global intervals of the record against 12SL's global intervals",
       "hook": None}


def ref_table(ref):
    """{ecg_id: {interval: ms or None}} of reference `ref` (REF)."""
    from benchmarks.ecg_fiducial_points.scoring import sl_table
    return sl_table() if ref["table"] is None else ref["table"]()


#: the fusion with the benchmark-only 12SL refit (config/methods.json, refit_methods)
REFIT_SPEC = config.methods()["refit_methods"][0]
REFIT = REFIT_SPEC["key"]
REFIT_STAGE = "refit_12sl"      # the cache stage of its delineations
SHA_CHARS = 12                  # characters of the refit calibration's sha256 in its cache name and the report


def refit_path():
    """The refit calibration written by refit_12sl (config/protocol.json, refit_12sl.out), whether or not it exists."""
    return config.CONFIG.parent / config.protocol()["refit_12sl"]["out"] / "refit_12sl.json"


def refit_record(eid, cal_path):
    """The raw output (raw.ptbxl_record's layout) of the 12SL-trained fusion with the calibration `cal_path` on PTB-XL
    record `eid`: ecg_delineate_12lead(x, fs, leads, fiducial_source='bayes', bayes_reference='12sl',
    bayes_calibration=cal_path), numpy's global random state reset as methods.delineate does."""
    from oset.ecg.delineation import ecg_delineate_12lead
    try:
        x, fs, names = data.read_record("ptbxl", str(eid))
        np.random.seed(M.LSIM_SEED)
        with raw.fusion_trace() as tr:
            t0 = time.perf_counter()
            out = ecg_delineate_12lead(x, fs, names, fiducial_source="bayes", bayes_reference="12sl",
                                       bayes_calibration=str(cal_path))
            sec = time.perf_counter() - t0
        n = int(x.shape[1])
        return {"db": "ptbxl", "rec": str(eid), "method": REFIT, "fs": fs, "names": names, "n": n, "span": [0, n],
                "windows": [raw.window_output(out, 0, (0, n), tr)], "seconds": [sec]}
    except Exception as e:      # noqa: BLE001 - a failed record is reported, not fatal
        return raw._failed(e)


def _refit_task(eid, cal_path, tag, use_cache):
    return runner.cached(REFIT_STAGE, "ptbxl", f"{REFIT}_{tag}", str(eid), lambda: refit_record(eid, cal_path),
                         use_cache)


def register_refit():
    """(the refit's information, or None when refit_12sl has not been run): the fusion with the refit calibration
    added to benchmarks.ecg_fiducial_points.methods (label, keyword arguments, training with its records and sha256)."""
    path = refit_path()
    if not path.is_file():
        return None
    cal = json.loads(path.read_text())
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    info = {"path": str(path.relative_to(data.NEW)), "sha256": sha, "refit": cal.get("refit", {}),
            "split": cal.get("provenance", {}).get("split")}
    r = info["refit"]
    seed = f", seed {r['seed']}" if r.get("seed") is not None else ""
    training = (f"{REFIT_SPEC['training']}: {r.get('records')} records of {r.get('split')} / {r.get('list')}"
                f"{seed} (calibration sha256 {sha[:SHA_CHARS]})")
    M.METHODS[REFIT] = (REFIT_SPEC["label"], REFIT_SPEC["kwargs"], training)
    M.SPECS[REFIT] = REFIT_SPEC
    return info


def unregister_refit():
    M.METHODS.pop(REFIT, None)
    M.SPECS.pop(REFIT, None)


def refit_table(rows, scored):
    """The paired comparison of the refit calibration with the shipped one (Δ = refit − shipped, the same records
    and keys, record bootstrap); not a ranking against the reference row, and never bold."""
    from benchmarks.common import stats
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    out = []
    for k in KEYS:
        q = stats.paired(framework.keyed(rows["bayes"], k, scored), framework.keyed(rows[REFIT], k, scored), nb, seed)
        out.append([LABELS[k], q["n"], framework.ci(q["d_rms"], q["d_rms_ci"]), framework.ci(q["d_sd"], q["d_sd_ci"]),
                    framework.ci(q["d_rbias"], q["d_rbias_ci"]), framework.ci(q["d_rsd"], q["d_rsd_ci"]), q["p"]])
    return ["### The 12SL refit against the shipped calibration", "",
            (f"Δ = {REFIT_SPEC['label']} − {M.label('bayes')} on the records and keys both score (ms; the same "
             f"resampled records for both, B = {nb}, seed {seed}; Δ abs. robust bias compares the magnitudes). A "
             "comparison of two calibrations of one method, not against the reference row: never bold."), "",
            report.table(["Interval", "Common records", "ΔRMS (ms) [95 % CI]", "ΔSD pooled (ms) [95 % CI]",
                          "Δ abs. robust bias (ms) [95 % CI]", "Δrobust SD (ms) [95 % CI]", "p (bootstrap, ΔRMS)"], out,
                         [None, "d", None, None, None, None, ".4f"]), ""]


def refit_summary(refit):
    """The summary sentence on the 12SL refit (or that it was not run)."""
    if not refit:
        return ("The benchmark-only 12SL refit on the PTB-XL v2 training pool has not been run (refit_12sl); only "
                "the shipped calibration is scored.")
    r = refit["refit"]
    seed = f", seed {r['seed']}" if r.get("seed") is not None else ""
    return (f"Two calibrations of the 12SL-trained Bayesian fusion are scored on the same records: the shipped one "
            f"(fitted on the 400 legacy tuning records) and the benchmark-only refit on {r.get('records')} records of "
            f"the PTB-XL v2 training pool (`{r.get('split')}` / {r.get('list')}{seed}; "
            f"`{refit['path']}`, sha256 {refit['sha256'][:SHA_CHARS]}), whose patients are disjoint from the scored "
            "list's.")


@archive.taped("ptbxl_12sl.patients")
def patients():
    with open(data.db_dir("ptbxl") / "ptbxl_database.csv", newline="") as f:
        return {r["ecg_id"]: r["patient_id"] for r in csv.DictReader(f)}


def main(argv=None):
    return run(argv, REF)


def run(argv, ref):
    """The benchmark against reference `ref` (REF, or ptbxl_unig's)."""
    try:
        return _main(argv, ref)
    finally:
        unregister_refit()
        M.unregister(ecgdeli.KEY)
        M.unregister_cross()


def ecgdeli_rows(scored, args, ref=REF):
    """(Rows of ECGDeli on the scored records, {record: {definition: {interval: ms}}}, failed records): the scored
    definition (ecgdeli.SCORED) against the reference; a record without ECGDeli's points is a miss (detected
    False)."""
    tab = ref_table(ref)
    res = runner.pmap(ecgdeli.task, scored, (True,), args.workers, "ecgdeli: read")
    rr, defs, failed = Rows(), {}, []
    for eid, o in zip(scored, res):
        if "error" in o:
            failed.append(eid)
            o = {}
        defs[eid] = ecgdeli.definitions(eid, o)
        got = o.get(ecgdeli.SCORED)
        rv = tab.get(int(eid), {})
        for k in KEYS:
            a, v = rv.get(k), (got or {}).get(k)
            if a is None and v is None:
                continue
            rr.add(str(eid), 0, "global", k, "", np.nan if a is None else a, np.nan if v is None else v,
                   got is not None, -1)
    return rr.arrays(), defs, failed


def ecgdeli_page(defs, scored, folder, ref=REF):
    """The ECGDeli definitions appendix: per interval and definition, the records with a value (coverage) and the
    robust bias, robust SD and RMS against the reference with their record-bootstrap intervals; never ranked, never
    bold."""
    tab, lab = ref_table(ref), ref["label"]
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    rows, cov = [], []
    for k in KEYS:
        n_ref = sum(1 for r in scored if tab.get(int(r), {}).get(k) is not None)
        for d in ecgdeli.DEFINITIONS:
            e_, r_ = [], []
            n_val = 0
            for r in scored:
                v = defs[r].get(d, {}).get(k)
                a = tab.get(int(r), {}).get(k)
                n_val += v is not None
                if v is not None and a is not None:
                    e_.append(v - a)
                    r_.append(r)
            e = stats.error_stats(e_, r_)
            c = stats.boot_error_ci(e_, r_, nb, seed) if e else {}
            rows.append([LABELS[k], d + (" (scored)" if d == ecgdeli.SCORED else ""), f"{n_val} / {len(scored)}",
                         e["n"] if e else 0, framework.ci(e["robust_bias"], c.get("robust_bias")) if e else "–",
                         framework.ci(e["robust_sd"], c.get("robust_sd"), ".1f") if e else "–",
                         framework.ci(e["rms"], c.get("rms"), ".1f") if e else "–"])
            if d == ecgdeli.SCORED:
                cov.append((k, n_val, n_ref))
    head = ["Interval", "Definition", "Records with a value", f"Pairs with {lab}", "Robust bias (ms) [95 % CI]",
            "Robust SD (ms) [95 % CI]", "RMS (pooled) (ms) [95 % CI]"]
    lines = [(f"How a global interval is derived from ECGDeli's points changes its agreement with {lab}. The "
              "definitions (benchmarks/common/external/ecgdeli.py):"), ""]
    lines += [f"- **{d}**: {t}." for d, t in ecgdeli.DEFINITIONS.items()]
    lines += ["", (f"The scored definition, {ecgdeli.SCORED}, was chosen on {ecgdeli.SELECTION_RECORDS} records of "
                   "the PTB-XL v2 training pool (never on a scored record; `python -m "
                   "benchmarks.common.external.ecgdeli`); the table shows the three on the scored list for "
                   "transparency only: not ranked, never bold, and not a choice made on these records."), "",
              report.table(head, rows, [None] * len(head)), "",
              f"LaTeX: [{extras.tex_name('ecgdeli.md')}]({extras.tex_name('ecgdeli.md')})."]
    report.write_page(folder, "ecgdeli.md", "ECGDeli: the global interval definitions", lines)
    extras.write_tex(folder, extras.tex_name("ecgdeli.md"), head, rows, f"ECGDeli definitions against {lab}")
    md = ["### ECGDeli: coverage and the global definitions", "",
          ("Records of the scored list with an ECGDeli value (" + "; ".join(f"{LABELS[k]} {n} of {len(scored)} "
           f"({m} with a {lab} value)" for k, n, m in cov) + "). The interval definitions and their agreement "
           f"with {lab}: [ecgdeli.md](ecgdeli.md)."), ""]
    return md, cov


def _main(argv, ref):
    ap = framework.parser(ref.get("doc") or __doc__)
    ap.add_argument("--tune-methods", default=TUNE_METHODS, help="methods run on the tuning list ('' for none)")
    args = ap.parse_args(argv)
    msg = data.require("ptbxl", "ptbxl_plus")
    if msg:
        print(f"{ref['benchmark']}: {msg}")
        return None
    prov = metadata.require_clean(args.allow_dirty)
    refit = register_refit()
    M.register(ecgdeli.KEY)
    # The cardiologist-trained fusion, scored against this commercial reference (the calibration x reference grid).
    M.register_cross("ptbxl")
    methods = framework.select_methods(args)
    if REFIT in methods:
        # the refit row right after the shipped fusion
        methods.remove(REFIT)
        methods.insert(methods.index("bayes") + 1 if "bayes" in methods else 0, REFIT)
    else:
        refit = None
    for m in M.CROSS:
        if m in methods:
            # the other fusion calibrations right after the 12SL-trained fusion (and its refit)
            methods.remove(m)
            after = [x for x in ("bayes", REFIT) if x in methods]
            methods.insert(methods.index(after[-1]) + 1 if after else 0, m)
    name = config.ptbxl_split_name()
    sl, tune = framework.scored_and_tune(name, args)
    tmeth = [m for m in M.selected(args.tune_methods) if m in methods] if args.tune_methods else []
    if name in ("ptbxl_by_patient", "ptbxl_patient_v2"):    # a training pool of 15k+ records: not delineated
        tune = []
    scored = [str(r) for r in sl["records"]]
    rows, failed, bounds, all_out = {}, {}, {}, {}
    deli_defs, deli_cov = None, []
    for m in methods:
        items = scored + ([str(r) for r in tune] if m in tmeth else [])
        if M.is_precomputed(m):
            rows[m], deli_defs, bad = ecgdeli_rows(scored, args, ref)
            if bad:
                failed[m] = bad
            continue
        if m == REFIT:
            res = runner.pmap(_refit_task, items, (refit_path(), refit["sha256"][:SHA_CHARS], not args.no_cache),
                              args.workers, f"{REFIT_STAGE} {m}")
            out = dict(zip(items, res))
        else:
            out = framework.raw_outputs("delin", "ptbxl", raw.ptbxl_record, items, [m], args,
                                        ext_fn=external.ptbxl_record, prefetch=framework.prefetcher("ptbxl", args))[m]
        all_out[m] = out
        rr = Rows()
        for eid in items:
            o = out[eid]
            bad = archive.failure_kind(o) if "error" in o else False
            if bad:
                failed.setdefault(m, []).append(eid)
            else:
                for k, b in ptbxl_bounds(o).items():
                    bounds.setdefault(m, {}).setdefault(k, []).append(b)
            rr.extend(ptbxl_rows(o, eid, bad, ref["table"] and ref_table(ref)))
        rows[m] = rr.arrays()
    # the rows of a trained method on its training records are in sample: counted, and their patients too
    pat = patients()
    sp = config.split(name)
    lines = []
    for m in methods:
        tr = M.training_ids(m)
        if tr:
            tp = {pat.get(i) for i in tr}
            lines.append((f"scored records in the training list of {M.label(m)}", sum(1 for r in scored if r in tr),
                          "in sample for it"))
            lines.append(("scored records whose patient is in that training list", sum(
                1 for r in scored if pat.get(r) in tp), "patient overlap"))
    over = sp.get("patient_overlaps", {})
    consort = [("PTB-XL records", sum(1 for _ in pat), "ptbxl_database.csv"),
               ("records in the scored list", len(scored), f"{name} / {sl['list']}"),
               ("records in the tuning list (delineated)", len(tune), "appendix; methods " + ", ".join(tmeth))]
    consort += lines + [(f"patients shared, {k}", v["patients"], f"{v['records']} records shared")
                        for k, v in over.items()]
    consort += [(f"{k} pool: eligible records", v["records"],
                 (f"{v['patients']} patients; {v['excluded_records_used_patient']} records of "
                  f"{v['excluded_patients_used']} patients of the used lists left out"))
                for k, v in sp.get("counts", {}).items()]
    if deli_defs is not None:
        consort += [(f"records with an ECGDeli value: {LABELS[k]}",
                     sum(1 for r in scored if deli_defs[r].get(ecgdeli.SCORED, {}).get(k) is not None),
                     f"of {len(scored)}; the others are misses of ECGDeli") for k in KEYS]
    consort += [(f"records failed: {M.label(m)}", len(v), "counted as misses: " + ", ".join(v[:5]))
                for m, v in failed.items()]
    btab = report.table(["Method"] + [LABELS[k] for k in FIDS],
                        [[M.label(m)] + [framework.bound_cell((float(np.mean(bounds[m][k])), len(bounds[m][k])))
                                         if bounds.get(m, {}).get(k) else "–" for k in FIDS] for m in methods],
                        [None] * (1 + len(FIDS)))
    extra = ["### Diagnostics: global points on a search bound (all delineated records)", "", btab, ""]
    if refit and "bayes" in rows and REFIT in rows and not sl["locked"]:
        extra += refit_table(rows, scored)
    groups, no_p = extras.ptbxl_strata(scored)
    cal_paths = [("Shipped", data.NEW / p) for p in config.protocol()["shipped_calibrations"]]
    if refit:
        cal_paths.append(("Benchmark-only refit on the PTB-XL v2 training pool", refit_path()))
    appendices = [lambda ev, folder: extras.secondary(ev, KEYS, methods, folder),
                  lambda ev, folder: extras.strata(rows, KEYS, methods, scored, groups, no_p, folder, TITLE),
                  lambda ev, folder: (extras.calibration(cal_paths, folder), [])]
    if deli_defs is not None:
        def _deli(ev, folder):
            md, cov = ecgdeli_page(deli_defs, scored, folder, ref)
            deli_cov.extend(cov)
            return md, [{"part": "ecgdeli_coverage", "point": k, "records_with_value": n, "records_with_reference": r}
                        for k, n, r in cov]
        appendices.append(_deli)
    info = data.db_info("ptbxl")
    plus = data.db_info("ptbxl_plus")
    spec = {"application": "ecg-fiducial-points", "benchmark": ref["benchmark"], "module": ref["module"],
            "title": ref["title"], "dbs": ("ptbxl", "ptbxl_plus"), "keys": KEYS, "ref_label": ref["ref_label"],
            "convention": ref["convention"],
            "data": ref["data"].format(split=name, derivation=sp["derivation"], plus_version=plus["version"],
                                       plus_licence=plus["licence"], **info),
            "reference": ref["reference"], "limitations": ref["limits"], "extra": extra, "consort": consort,
            "in_sample_note": ref["in_sample_note"],
            "summary": refit_summary(refit),
            "meta": {"failed": failed, "tune_methods": tmeth, "split_file": name, "refit_12sl": refit,
                     "ecgdeli": {"definition": ecgdeli.SCORED, "coverage": deli_cov} if deli_defs is not None else None},
            "headline_label": ref["headline_label"], "appendices": appendices,
            "references": ecgdeli.REFERENCES if deli_defs is not None else ()}
    # The archive: every method's intervals against the reference, its points and the records' context (the
    # method tables, annotation files and representative beats under the 12SL scenario only: they do not depend on
    # the reference).
    export.delineation(ref["key"], "ptbxl", rows, PTBXL_FS, all_out if ref is REF else None,
                       reference=ref["ref_label"], time_base="none",
                       params={"split": name, "list": sl["list"], "refit": bool(refit)},
                       lists=export.list_membership([name]))
    export.ptbxl_record_info(sorted({r for o in all_out.values() for r in o} | set(scored)))
    # The reference row of the paired comparisons: this benchmark's pre-registered row (config/protocol.json,
    # reference_method_by_scenario) when the run scored it, else reference_method (stated in the report).
    M.use_reference_row(ref["benchmark"], set(rows))
    try:
        if ref["hook"]:
            # the reference's own parts (ptbxl_unig: the aligned global points, Uni-G against 12SL)
            ref["hook"](spec, args, methods, rows, all_out, scored, sl, name)
        framework.write_report(spec, args, prov, methods, rows, sl, tune, PTBXL_FS)
    finally:
        M.reset_reference_row()
    print(f"{ref['benchmark']}: done", file=sys.stderr)
    return rows


if __name__ == "__main__":
    main()
