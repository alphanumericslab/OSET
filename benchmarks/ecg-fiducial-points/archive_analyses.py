"""Post-hoc analyses of the delineation benchmarks from a run archive alone (no data read, no method run): bias-corrected
baselines, the paired fusion-against-method tables, the spread decomposition with repeated-measures limits of
agreement, and the paired best-against-second comparison per point and reference.

    python -m benchmarks.ecg_fiducial_points.archive_analyses --run RUN_DIR [--out DIR]

`RUN_DIR` is a run folder of the archive ($OSET_BENCH_ARCHIVE/<run_id>, benchmarks/common/archive.py); the output
(default RUN_DIR/analyses/) is report.md, the summary tables (gzipped CSV, one row per scenario, method and point),
calibrated_per_beat.csv.gz and patient_bootstrap.csv. The input is the archive's per_beat tables of the scenarios of SCENARIOS, its
records.csv (list memberships, the PTB-XL de-identified patient ids) and the frozen splits of config/splits; every
error is method − reference on the pairs within the pairing tolerance (per_beat ``matched``), as the benchmarks
score them. A run holding records of a locked test list is refused, except a sealed run (archive.py, the run that
scores the locked list), whose analyses are written inside its own folder of the archive only; a sealed run also
gets the resample index arrays of the patient-clustered bootstrap (analyses/patient_bootstrap_indices.npz, as the
suite's bootstrap_indices.npz of the records).

Analyses:

- **Bias-corrected baselines** (table ``calibrated``; bias correction): every method minus its per-point bias, the
  robust bias (median of the per-record median errors) estimated on training folds only. LUDB: the 5 record folds of the cross-fitted fusion
  (config/splits/ludb_crossfit.json), each record corrected with the offset fitted on the four other folds, the same
  cross-fit as the fusion. PTB-XL (12SL and Uni-G): the benchmark keeps no method output on the tuning list (the v2
  training pool is not delineated), so the offset is cross-fitted within the validation list by patient-grouped
  folds: the patients sorted, permuted with numpy default_rng(seed) and dealt into the folds
  (config.build_splits.fold_assignment; folds and seed of config/protocol.json, crossfit), every record of a patient
  in its patient's fold. Per method and point: the raw and the bias-corrected mean, SD, robust bias, robust SD and RMS
  with their record-bootstrap intervals; the paired bias-corrected − raw difference; and the paired bias-corrected method − fusion
  difference for each fusion of the scenario (LUDB: the cross-fitted cardiologist-trained fusion; PTB-XL: the
  12SL-trained fusion, its refit and the cardiologist-trained fusion where the run scored them).
- **Fusion against each method** (``fusion_vs_methods``): Δ = fusion − method, paired on the keys both score.
- **Spread decomposition** (``spread``), on the scored list (LUDB validation, the PTB-XL validation list):
  the between-record SD (of the record means) and the within-record SD (pooled over records with at least 2 errors),
  and the repeated-measures limits of agreement of Bland and Altman (2007), beats nested in records (LUDB lead by
  lead: the record's beats and leads): from the one-way analysis of variance of the errors by record, sigma_w^2 =
  MS_within and sigma_b^2 = max(0, (MS_between − MS_within) / lambda), lambda = (N^2 − sum n_i^2) / ((k − 1) N);
  limits = mean ± 1.96 (sigma_b^2 + sigma_w^2)^1/2, the mean over all errors. Their 95 % intervals: the record
  bootstrap of the protocol (records resampled, a record drawn twice counting as two records). With one error per
  record (PTB-XL) the within-record part is undefined and the limits are the usual ones.
- **Best against second** (``best_vs_second``): per scenario and point, on the scored list, the methods ranked by
  their pooled RMS (methods with identical errors counted once); Δ = best − second, paired on the keys both score.
  The pair is chosen and tested on the same records: the intervals are optimistic (a pre-registration of the pair
  for a later test list, not a test), and they are not adjusted for the number of pairs (the count is printed).

- **Patient-clustered bootstrap** (``patient_bootstrap``), for every PTB-XL scenario of PATIENT_SCENARIOS (GE 12SL
  and Uni-G, the list the run scored: validation or test): the intervals of the suite with the **patients** as the
  resampled units (records.csv patient_id; a record without one is its own patient), a sensitivity beside the
  record intervals (the highlight rule stays the record bootstrap's). The patients are drawn with replacement with
  the protocol's seed scheme and number of resamples (numpy default_rng(seed), PCG64; percentile intervals), every
  record of a drawn patient counting as often as its patient is drawn; the patients are numbered in the order of
  their first record (stats.cluster_index), so with one record per patient the intervals are the record intervals.
  Per method and measure: the mean, SD, RMS, robust bias and robust SD with their 95 % intervals, and the paired
  differences against the reference row on the same resampled patients with their 95 % intervals (not adjusted
  for the number of comparisons; the count of comparisons of each table is written); a method identical to an earlier one on every key is not
  compared again. The reference row is the suite's, read from the run's scores.csv (reference_row;
  ``suite_reference_rows``; with --rescored the table of the run scored again; reference_method for a run that predates the column), so the record and the patient
  intervals share it; without a scores.csv, the benchmark's row of config/protocol.json reference_method_by_scenario
  (both its scenarios). A table without that row falls back to reference_method; every row names the row used
  (reference_row), and report.md says where the pre-registered row was not used.

Statistics: benchmarks.common.stats (record bootstrap, B and seed of config/protocol.json; paired differences on the
same resampled records, each with its 95 % interval, not adjusted for the number of comparisons; the unadjusted
bootstrap p is written and printed nowhere); the
wording "lower by X ms (95 % CI a to b ms)" or "no difference detected" (stats.verdict); no minimum effect size.

References: Bland JM, Altman DG. Agreement between methods of measurement with multiple observations per
individual. J Biopharm Stat 2007;17(4):571-582. doi:10.1080/10543400701329422.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import csv
import gzip
import json
import sys
from pathlib import Path

import numpy as np

from benchmarks import current_name, legacy_name
from benchmarks.common import archive, config, report, stats
from benchmarks.config.build_splits import fold_assignment

APP = "ecg-fiducial-points"
#: (benchmark, condition, scored list (split, list) or None for every record of the scenario, bias-correction folds)
SCENARIOS = (("ludb_crossfit", "across_crossfit", ("ludb", "validation"), "ludb"),
             ("ludb_across", "across", ("ludb", "validation"), "ludb"),
             ("ludb_lead", "lead", ("ludb", "validation"), "ludb"),
             ("ptbxl_12sl", "12sl", None, "patient"),
             ("ptbxl_unig", "unig", None, "patient"),
             ("ptbxl_unig", "unig_points", None, "patient"))
#: the fusions a bias-corrected method is compared with, per database, in this order (those the run scored)
FUSIONS = {"ludb": ("bayes_cardiologists_crossfit",), "ptbxl": ("bayes", "bayes_refit_v2", "bayes_cardiologists")}
#: the scenario that holds a fusion another scenario of the same database lacks (the cross-fitted fusion of LUDB)
FUSION_SOURCE = {("ludb", "bayes_cardiologists_crossfit"): "across_crossfit"}
#: conditions whose rows a fusion may be borrowed into (the same reference beats and convention)
BORROW_INTO = {"across_crossfit": ("across",)}
LOA_Z = stats.LOA_Z
MIN_WITHIN = stats.MIN_WITHIN
SUMMARY_STATS = ("mean", "sd", "robust_bias", "robust_sd", "rms")
#: the PTB-XL scenarios of the patient-clustered bootstrap: (benchmark, condition)
PATIENT_SCENARIOS = (("ptbxl_12sl", "12sl"), ("ptbxl_unig", "unig"), ("ptbxl_unig", "unig_points"))
#: the resampled unit of patient_bootstrap.csv, as its rows state it
PATIENT_UNIT = "patient"
PATIENT_UNIT_TEXT = ("patients (records.csv patient_id; a record without one is its own patient) resampled with "
                     "replacement, every record of a drawn patient counting as often as its patient is drawn")
PATIENT_TABLE = "patient_bootstrap.csv"
PATIENT_INDICES = "patient_bootstrap_indices.npz"


def _f(v):
    return float(v) if v not in ("", None) else float("nan")


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def load_scenarios(rd):
    """{scenario id: scenarios.csv row (params decoded)} of the run."""
    out = {}
    for r in read_csv(rd / "scenarios.csv"):
        r["params"] = json.loads(r.get("params_json") or "{}")
        # (a run archived before the renaming of benchmarks.RENAMED: its ids and sections under the new names)
        r["scenario_id"], r["benchmark"] = current_name(r["scenario_id"]), current_name(r["benchmark"])
        out[r["scenario_id"]] = r
    return out


def load_errors(rd, bench, sids, additions=False):
    """{scenario id: {method: {key: (record, error ms)}}} of the matched pairs of benchmark `bench`, key (record,
    reference beat, lead, point); {} when the run holds no such table. `additions`: the methods that an addition
    of the run scored on the same benchmark (its per-beat table ``<benchmark>+<addition>``, e.g. the fusion
    calibrated to Uni-G) are added to the scenario; a method the run itself scored keeps the run's errors."""
    path = archive.archived_file(rd / "per_beat" / f"{APP}.{bench}{archive.TABLE_EXT}")
    out = {}
    if not path.is_file():
        return out

    def read(file, into, own):
        with gzip.open(file, "rt", newline="") as f:
            for r in csv.DictReader(ln for ln in f if not ln.startswith("#")):
                sid = current_name(r["scenario_id"])
                if not own:                             # "<app>.<benchmark>+<addition>/..." is the benchmark's scenario
                    head, _, tail = sid.partition("/")
                    sid = f"{head.split('+', 1)[0]}/{tail}"
                if sid not in sids or r["matched"] != "1":
                    continue
                e = _f(r["error_ms"])
                if not np.isfinite(e):
                    continue
                key = (r["record"], int(r["ref_beat"]), r["lead"], r["fiducial"])
                into.setdefault(sid, {}).setdefault(r["method"], {})[key] = (r["record"], e)

    read(path, out, True)
    if additions:
        for file in sorted((rd / "per_beat").glob(f"{APP}.{bench}+*{archive.TABLE_EXT}")):
            more = {}
            read(file, more, False)
            for sid, ms in more.items():
                for m, ev in ms.items():
                    out.setdefault(sid, {}).setdefault(m, ev)
    return out


def by_point(errs):
    """{point: {key: (record, error)}} of one method's errors."""
    out = {}
    for key, v in errs.items():
        out.setdefault(key[3], {})[key] = v
    return out


def locked_records():
    """The record names of every locked test list of config/splits (never analyzed)."""
    out = set()
    for f in sorted((config.CONFIG / "splits").glob("*.json")):
        sp = json.loads(f.read_text())
        if sp.get("test_locked"):
            out |= {(sp.get("database"), str(r)) for r in sp.get("lists", {}).get("test", [])}
    return out


def folds_ludb():
    """{record: fold} of the LUDB cross-fit (config/splits/ludb_crossfit.json)."""
    sp = config.split(config.protocol()["crossfit"]["split"])
    return {str(r): int(k.split("_")[1]) for k, v in sp["lists"].items() for r in v}


def folds_patient(records, recinfo):
    """{record: fold}: the patients of `records` (records.csv patient_id; a record without one is its own patient)
    dealt into the folds of config/protocol.json, crossfit (fold_assignment)."""
    cf = config.protocol()["crossfit"]
    pat = {r: (recinfo.get(r, {}).get("patient_id") or f"record:{r}") for r in records}
    fa = fold_assignment(sorted(set(pat.values())), cf["folds"], cf["seed"])
    return {r: fa[p] for r, p in pat.items()}


def robust_bias(errs):
    """The median over records of each record's median error, of {key: (record, error)} (NaN when empty)."""
    if not errs:
        return float("nan")
    rec = np.asarray([v[0] for v in errs.values()])
    e = np.asarray([v[1] for v in errs.values()], float)
    _, med = stats.record_medians(e, rec)
    return float(np.median(med)) if med.size else float("nan")


def calibrate(errs, folds):
    """({key: (record, bias-corrected error)}, {key: (fold, offset ms)}, {fold: offset ms}): each error minus the robust
    bias fitted on the records of the other folds (a record outside the folds is left out)."""
    keyed = {}
    for key, v in errs.items():
        f = folds.get(v[0])
        if f is not None:
            keyed[key] = (f, v)
    offs = {}
    for f in sorted({f for f, _ in keyed.values()}):
        offs[f] = robust_bias({k: v for k, (g, v) in keyed.items() if g != f})
    cal, used = {}, {}
    for key, (f, (rec, e)) in keyed.items():
        if np.isfinite(offs[f]):
            cal[key] = (rec, e - offs[f])
            used[key] = (f, offs[f])
    return cal, used, offs


def summary(errs, nb, seed, clusters=None):
    """{stat: value, stat_low, stat_high} of SUMMARY_STATS, n and records, of {key: (record, error)}; with
    `clusters` ({record: patient}) the intervals resample the patients, and their count is given (patients)."""
    if not errs:
        return {}
    rec = [v[0] for v in errs.values()]
    e = [v[1] for v in errs.values()]
    s = stats.error_stats(e, rec)
    c = stats.boot_error_ci(e, rec, nb, seed, clusters=clusters)
    out = {"n": s["n"], "records": s["records"]}
    if clusters is not None:
        out["patients"] = len({clusters.get(str(r), f"record:{r}") for r in set(rec)})
    for k in SUMMARY_STATS:
        out[k], (out[f"{k}_low"], out[f"{k}_high"]) = s[k], c[k]
    return out


def paired_row(q, prefix=""):
    """The flat fields of a stats.paired result (differences, intervals, unadjusted bootstrap p)."""
    out = {f"{prefix}common_pairs": q["n"], f"{prefix}common_records": q["records"]}
    for d in ("d_rms", "d_sd", "d_rbias", "d_rsd"):
        out[f"{prefix}{d}"], (out[f"{prefix}{d}_low"], out[f"{prefix}{d}_high"]) = q[d], q[f"{d}_ci"]
        out[f"{prefix}{d}_p"] = q.get(f"{d}_p")
    return out


def rm_loa(err, rec, nb, seed):
    """The spread decomposition of errors `err` of records `rec`: mean, between-record SD (of the record means),
    within-record SD (pooled), the repeated-measures SD and limits of agreement (Bland and Altman 2007), and the 95 %
    record-bootstrap intervals of the SDs and of the limits."""
    e = np.asarray(err, float)
    r = np.asarray(rec)
    recs, inv = np.unique(r, return_inverse=True)
    k = recs.size
    n = np.bincount(inv, minlength=k).astype(float)
    s1, s2 = np.bincount(inv, e, k), np.bincount(inv, e ** 2, k)

    def parts(w):
        # w: (B x k) record counts; one resample per row (the plain estimate: w = 1)
        with np.errstate(invalid="ignore", divide="ignore"):
            N, K = w @ n, w.sum(axis=1)
            mean = (w @ s1) / N
            ss_w = w @ (s2 - s1 ** 2 / n)
            ss_b = w @ (s1 ** 2 / n) - N * mean ** 2
            ms_w = ss_w / (N - K)
            ms_b = ss_b / (K - 1)
            lam = (N ** 2 - w @ n ** 2) / ((K - 1) * N)
            var_w = np.where(N > K, ms_w, np.nan)
            var_b = np.maximum(0.0, (ms_b - np.nan_to_num(var_w)) / lam)
            tot = np.sqrt(var_b + np.nan_to_num(var_w))
            # between-record SD of the record means, within-record SD pooled over records with >= MIN_WITHIN errors
            rm = s1 / n
            mw = (w @ rm) / K
            between = np.sqrt(np.maximum(w @ (rm ** 2) / K - mw ** 2, 0.0) * K / (K - 1))
            has = n >= MIN_WITHIN
            within = np.sqrt((w[:, has] @ (s2 - s1 ** 2 / n)[has]) / (w[:, has] @ (n[has] - 1)))
        return {"mean": mean, "between_sd": between, "within_sd": within, "sd_rm": tot,
                "loa_lo": mean - LOA_Z * tot, "loa_hi": mean + LOA_Z * tot, "sigma_b": np.sqrt(var_b),
                "sigma_w": np.sqrt(var_w)}

    est = {key: float(v[0]) for key, v in parts(np.ones((1, k))).items()}
    out = {"n": int(e.size), "records": int(k), "multi": int((n >= MIN_WITHIN).sum()), **est}
    pooled_sd = float(e.std(ddof=1)) if e.size > 1 else float("nan")
    out.update(loa_naive_lo=float(e.mean() - LOA_Z * pooled_sd), loa_naive_hi=float(e.mean() + LOA_Z * pooled_sd))
    if k >= 2:
        b = parts(stats._weights(k, nb, seed))
        for key in ("between_sd", "within_sd", "sd_rm", "loa_lo", "loa_hi"):
            out[f"{key}_low"], out[f"{key}_high"] = stats._ci(np.asarray(b[key], float))
    return out


def patient_clusters(recs, recinfo):
    """{record: patient} of `recs` (records.csv patient_id; a record without one is its own patient)."""
    return {str(r): (recinfo.get(str(r), {}).get("patient_id") or f"record:{r}") for r in recs}


def reference_row_of(bench):
    """(the pre-registered reference row of benchmark `bench`, the fallback): config/protocol.json
    reference_method_by_scenario, else reference_method (as benchmarks.ecg_fiducial_points.methods)."""
    p = config.protocol()
    return p.get("reference_method_by_scenario", {}).get(bench, p["reference_method"]), p["reference_method"]


def suite_reference_rows(rd, bench, scored_list, rescored=None):
    """{measure: the reference row of the suite's comparisons} of benchmark `bench` in run `rd` (its scores.csv,
    column reference_row, the rows of the scored list and of its points; reference_method for a run that predates
    the column); None when the run holds no scores.csv of the benchmark. `rescored`: the benchmarks folder holding
    the reports of the run scored again from its archive; the table of that report is read in place of the run's
    stored one, so the patient intervals share the reference row of the record intervals that the reports and the
    pages print (a run archived under an earlier protocol version stored another row)."""
    f = Path(rescored) / APP / bench / "results" / "LATEST" / "scores.csv" if rescored else None
    if f is None or not f.is_file():
        for app in (APP, legacy_name(APP)):
            f = rd / "results" / app / bench / "scores.csv"
            if f.is_file():
                break
        else:
            return None
    out = {}
    with open(f, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    for r in rows:
        if r.get("part") in (scored_list, f"points/{scored_list}"):
            out.setdefault(r["point"], r.get("reference_row") or config.protocol()["reference_method"])
    return out


def patient_bootstrap(sid, scen_row, errs, recinfo, nb, seed, bench="", suite_refs=None):
    """The rows of patient_bootstrap.csv of one PTB-XL scenario of benchmark `bench`: per method and measure,
    SUMMARY_STATS with their patient-clustered intervals, and the paired differences against the reference row
    (unadjusted 95 % intervals; `comparisons`: their count in the measure's table); every row names the row used (reference_row). The row is the suite's
    (`suite_refs`, ``suite_reference_rows``: the record and the patient intervals share it), else the benchmark's
    pre-registered row (``reference_row_of``), and reference_method where the table lacks it."""
    want, default = reference_row_of(bench)
    recs = {v[0] for ev in errs.values() for v in ev.values()}
    clusters = patient_clusters(recs, recinfo)
    pts = {m: by_point(ev) for m, ev in errs.items()}
    twins = identical_methods(errs)
    rows = []
    for k in sorted({k for p in pts.values() for k in p}):
        ms = [m for m in pts if k in pts[m]]
        # the suite's row of this table (else the pre-registered one) when the table holds it, else reference_method
        ref = (suite_refs or {}).get(k, want)
        ref = ref if ref in ms else default
        fam = []
        for m in ms:
            row = {"scenario_id": sid, "reference": scen_row["condition"], "list": scen_row["params"].get("list", ""),
                   "method": m, "fiducial": k, "unit": PATIENT_UNIT, "unit_definition": PATIENT_UNIT_TEXT,
                   "reference_row": ref, "identical_to": twins.get(m, ""),
                   **summary(pts[m][k], nb, seed, clusters)}
            if m != ref and m not in twins and ref in pts and k in pts[ref]:
                q = stats.paired(pts[ref][k], pts[m][k], nb, seed, clusters=clusters)
                fam.append(q)
                row["_q"] = q
            rows.append(row)
        for row in rows[-len(ms):]:
            q = row.pop("_q", None)
            if q is not None:
                row.update(paired_row(q, "vs_ref_"))
                row["vs_ref_common_patients"] = q.get("clusters")
                row["comparisons"] = len(fam)
    return rows


def identical_methods(errs_by_method):
    """{method: the earlier method with the same errors on every key} (counted once in a ranking)."""
    seen, out = {}, {}
    for m, ev in errs_by_method.items():
        sig = tuple(sorted((k, round(v[1], 6)) for k, v in ev.items()))
        if sig in seen and sig:
            out[m] = seen[sig]
        else:
            seen.setdefault(sig, m)
    return out


def _rms(ev):
    e = np.asarray([v[1] for v in ev.values()], float)
    return float(np.sqrt(np.mean(e ** 2))) if e.size else float("nan")


def is_sealed(rd):
    """The run folder `rd` is a sealed run (the run that scores a locked test list, under the archive's sealed/)."""
    return bool(archive.manifest(rd).get("sealed")) or Path(rd).parent.name == archive.SEALED


def analyse(rd, nb, seed, rescored=None):
    """Every analysis of run folder `rd`: {table name: [rows]} and the report's notes. `rescored`: see
    ``suite_reference_rows``."""
    scen = load_scenarios(rd)
    recinfo = {r["record"]: r for r in read_csv(rd / "records.csv")} if (rd / "records.csv").is_file() else {}
    # A sealed run scores the locked list by design: its analyses stay inside its folder of the archive (main).
    locked = set() if is_sealed(rd) else locked_records()
    tables = {"calibrated": [], "calibrated_per_beat": [], "fusion_vs_methods": [], "spread": [], "best_vs_second": [],
              "patient_bootstrap": []}
    notes, data = [], {}
    for bench, cond, scored, fold_kind in SCENARIOS:
        sid = next((s for s, r in scen.items() if r["benchmark"] == f"{APP}/{bench}" and r["condition"] == cond),
                   None)
        if sid is None:
            continue
        data.setdefault(bench, load_errors(rd, bench, {s for s, r in scen.items()
                                                        if r["benchmark"] == f"{APP}/{bench}"}))
        if sid not in data[bench]:
            continue
        db = scen[sid]["database"]
        errs = dict(data[bench][sid])
        bad = {(db, v[0]) for ev in errs.values() for v in ev.values()} & locked
        if bad:
            raise SystemExit(f"{sid}: the run holds {len(bad)} records of a locked test list; not analyzed")
        # A fusion this scenario lacks, from the scenario of the same database that holds it (same reference beats).
        for fu in FUSIONS.get(db, ()):
            src = FUSION_SOURCE.get((db, fu))
            if fu in errs or not src or cond not in BORROW_INTO.get(src, ()):
                continue
            ssid = next((s for s, r in scen.items() if r["database"] == db and r["condition"] == src), None)
            if ssid:
                sb = scen[ssid]["benchmark"].split("/", 1)[1]
                data.setdefault(sb, load_errors(rd, sb, {ssid}))
                if fu in data[sb].get(ssid, {}):
                    errs[fu] = data[sb][ssid][fu]
                    notes.append(f"{sid}: {fu} taken from {ssid} (the same reference beats)")
        recs = sorted({v[0] for ev in errs.values() for v in ev.values()}, key=lambda x: (len(x), x))
        folds = folds_ludb() if fold_kind == "ludb" else folds_patient(recs, recinfo)
        fold_text = ("the 5 LUDB record folds of the cross-fitted fusion" if fold_kind == "ludb" else
                     "patient-grouped folds within the scored list (no method output on the tuning list)")
        scored_set = set(recs) if scored is None else {str(r) for r in config.split(scored[0])["lists"][scored[1]]}
        pts = {m: by_point(ev) for m, ev in errs.items()}
        points = sorted({k for p in pts.values() for k in p})
        fusions = [f for f in FUSIONS.get(db, ()) if f in pts]
        for k in points:
            ms = [m for m in pts if k in pts[m]]
            cal_rows, raw_cal, cal_fus, fus_m = [], [], {f: [] for f in fusions}, {f: [] for f in fusions}
            for m in ms:
                ev = pts[m][k]
                cal, used, offs = calibrate(ev, folds)
                for key, (rec, ce) in cal.items():
                    tables["calibrated_per_beat"].append({
                        "scenario_id": sid, "record": rec, "lead": key[2], "ref_beat": key[1], "method": m,
                        "fiducial": k, "error_ms": ev[key][1], "fold": used[key][0], "offset_ms": used[key][1],
                        "calibrated_error_ms": ce})
                row = {"scenario_id": sid, "method": m, "fiducial": k, "folds": fold_text,
                       "offsets_ms": json.dumps({str(f): round(o, 4) for f, o in offs.items()})}
                row.update({f"raw_{a}": b for a, b in summary(ev, nb, seed).items()})
                row.update({f"cal_{a}": b for a, b in summary(cal, nb, seed).items()})
                q = stats.paired(ev, cal, nb, seed)
                raw_cal.append(q)
                row["_rc"] = q
                for f in fusions:
                    if f == m:
                        continue
                    qf = stats.paired(pts[f][k], cal, nb, seed)
                    cal_fus[f].append(qf)
                    row.setdefault("_cf", {})[f] = qf
                    qm = stats.paired(ev, pts[f][k], nb, seed)
                    fus_m[f].append(qm)
                    tables["fusion_vs_methods"].append({"scenario_id": sid, "fusion": f, "method": m, "fiducial": k,
                                                        "_q": qm})
                cal_rows.append(row)
            for row in cal_rows:
                row.update(paired_row(row.pop("_rc"), "cal_vs_raw_"))
                for f, qf in row.pop("_cf", {}).items():
                    row.update(paired_row(qf, f"cal_vs_{f}_"))
                row["comparisons"] = len(raw_cal)
                tables["calibrated"].append(row)
            # Spread, and the best against the second, on the scored list.
            sc = {m: {key: v for key, v in pts[m][k].items() if v[0] in scored_set} for m in ms}
            for m in ms:
                ev = sc[m]
                if not ev:
                    continue
                d = rm_loa([v[1] for v in ev.values()], [v[0] for v in ev.values()], nb, seed)
                tables["spread"].append({"scenario_id": sid, "method": m, "fiducial": k, **d})
            twins = identical_methods({m: sc[m] for m in ms if sc[m]})
            rank = sorted((m for m in ms if sc[m] and m not in twins), key=lambda m: _rms(sc[m]))
            if len(rank) >= 2:
                q = stats.paired(sc[rank[1]], sc[rank[0]], nb, seed)
                tables["best_vs_second"].append({"scenario_id": sid, "fiducial": k, "best": rank[0],
                                                 "second": rank[1], "best_rms": _rms(sc[rank[0]]),
                                                 "second_rms": _rms(sc[rank[1]]), "candidates": len(rank),
                                                 "_q": q})
    # The patient-clustered intervals of the PTB-XL scenarios (a sensitivity beside the suite's record intervals).
    for bench, cond in PATIENT_SCENARIOS:
        sid = next((s for s, r in scen.items() if r["benchmark"] == f"{APP}/{bench}" and r["condition"] == cond),
                   None)
        if sid is None:
            continue
        # with the methods of the run's additions (the fusion calibrated to Uni-G is the pre-registered row there)
        errs = load_errors(rd, bench, {s for s, r in scen.items() if r["benchmark"] == f"{APP}/{bench}"},
                           additions=True).get(sid)
        if not errs:
            continue
        bad = {(scen[sid]["database"], v[0]) for ev in errs.values() for v in ev.values()} & locked
        if bad:
            raise SystemExit(f"{sid}: the run holds {len(bad)} records of a locked test list; not analyzed")
        tables["patient_bootstrap"] += patient_bootstrap(sid, scen[sid], errs, recinfo, nb, seed, bench, suite_reference_rows(
            rd, bench, scen[sid]["params"].get("list", "validation"), rescored))
    # The count of (scenario, point) pairs of the run with an interval (the comparisons made).
    fam = sum(1 for r in tables["best_vs_second"] if all(np.isfinite(r["_q"]["d_rms_ci"])))
    for r in tables["best_vs_second"]:
        r.update(paired_row(r.pop("_q")))
        r["comparisons"] = fam
    for r in tables["fusion_vs_methods"]:
        r.update(paired_row(r.pop("_q")))
    return tables, notes


def write_table(path, rows):
    """Rows (dicts) as a gzipped CSV (the union of their keys, first-seen order)."""
    cols = list(dict.fromkeys(k for r in rows for k in r))
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([archive._cell(r.get(c)) for c in cols])


def write_csv(path, rows):
    """Rows (dicts) as a plain CSV (the union of their keys, first-seen order)."""
    cols = list(dict.fromkeys(k for r in rows for k in r))
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([archive._cell(r.get(c)) for c in cols])


def _ci(r, k, spec="+.1f"):
    v, lo, hi = r.get(k), r.get(f"{k}_low"), r.get(f"{k}_high")
    if v is None or not np.isfinite(v):
        return "–"
    if lo is None or not (np.isfinite(lo) and np.isfinite(hi)):
        return format(v, spec)
    return f"{format(v, spec)} [{format(lo, spec)}, {format(hi, spec)}]"


def _verdict(r, prefix, d="d_rms"):
    return stats.verdict(r.get(f"{prefix}{d}"), (r.get(f"{prefix}{d}_low"), r.get(f"{prefix}{d}_high")))


def report_md(rd, tables, notes, nb, seed):
    """The markdown report of the analyses (summary tables; the full rows are in the CSV files)."""
    p = config.protocol()
    lines = [f"# Post-hoc analyses of the delineation archive: {rd.name}", "",
             ("From the run archive alone (no data read, no method run): benchmarks/ecg-fiducial-points/"
              "archive_analyses.py (its docstring is the protocol of these analyses). Errors: method − reference "
              f"(ms) on the pairs within the pairing tolerance; record bootstrap B = {nb}, seed {seed}; every paired "
              "difference with its 95 % interval; \"lower by\" / \"no difference detected\" state whether that "
              "interval excludes 0. The intervals are not adjusted for the number of comparisons (a share of "
              f"{p['alpha']:g} of them is expected to exclude 0 by chance when no method differs); no minimal "
              "relevant difference."), ""]
    lines += [f"- {n}" for n in notes] + ([""] if notes else [])
    lines += ["## Bias-corrected baselines", "",
              ("Bias correction: each method minus its per-point bias (the robust bias estimated on the training folds only; LUDB: the "
               "folds of the cross-fitted fusion; PTB-XL: patient-grouped folds within the validation list, since "
               "no method output exists on the tuning list). Δ bias-corrected − raw and Δ bias-corrected − fusion paired on the same "
               "keys and resampled records; the count of comparisons of each (scenario, point) table is given."), ""]
    rows = []
    for r in tables["calibrated"]:
        fus = [c[len("cal_vs_"):-len("_d_rms")] for c in r if c.startswith("cal_vs_") and c.endswith("_d_rms")
               and not c.startswith("cal_vs_raw_")]
        rows.append([r["scenario_id"], r["method"], r["fiducial"], _ci(r, "raw_rms", ".1f"),
                     _ci(r, "cal_rms", ".1f"), _ci(r, "raw_robust_bias"), _ci(r, "cal_robust_sd", ".1f"),
                     _verdict(r, "cal_vs_raw_"),
                     "; ".join(f"{f}: {_verdict(r, f'cal_vs_{f}_')}" for f in fus) or "–", r["comparisons"]])
    lines += [report.table(["Scenario", "Method", "Point", "RMS raw (ms) [95 % CI]", "RMS bias-corrected (ms) [95 % CI]",
                            "Robust bias raw (ms)", "Robust SD bias-corrected (ms)", "Bias-corrected − raw, ΔRMS in words",
                            "Bias-corrected − fusion, ΔRMS in words", "Comparisons in the table"], rows,
                           [None] * 9 + ["d"]), ""]
    lines += ["## Fusion against each method", "", ("Δ = fusion − method (raw errors), paired on the keys both score, "
              "with its 95 % interval (unadjusted)."), ""]
    rows = [[r["scenario_id"], r["fusion"], r["method"], r["fiducial"], r["common_records"], _ci(r, "d_rms", "+.2f"),
             _verdict(r, "")] for r in tables["fusion_vs_methods"]]
    lines += [report.table(["Scenario", "Fusion", "Method", "Point", "Records", "ΔRMS (ms) [95 % CI]",
                            "ΔRMS in words"], rows, [None, None, None, None, "d", None, None]), ""]
    lines += ["## Spread decomposition and repeated-measures limits of agreement", "",
              ("On the scored list: between-record SD (of the record means), within-record SD (pooled), and the "
               "limits of agreement of Bland and Altman (2007) with beats nested in records, beside the naive "
               "limits that treat every beat as independent; 95 % record-bootstrap intervals."), ""]
    rows = [[r["scenario_id"], r["method"], r["fiducial"], f"{r['n']} / {r['records']}", _ci(r, "between_sd", ".1f"),
             _ci(r, "within_sd", ".1f"), _ci(r, "loa_lo", "+.1f"), _ci(r, "loa_hi", "+.1f"),
             f"{r['loa_naive_lo']:+.1f} / {r['loa_naive_hi']:+.1f}"] for r in tables["spread"]]
    lines += [report.table(["Scenario", "Method", "Point", "Errors / records", "Between-record SD (ms)",
                            "Within-record SD (ms)", "Lower limit (ms)", "Upper limit (ms)", "Naive limits (ms)"],
                           rows, [None] * 9), ""]
    fam = tables["best_vs_second"][0]["comparisons"] if tables["best_vs_second"] else 0
    lines += ["## Best against second", "",
              (f"Per scenario and point, on the scored list, the two methods of smallest pooled RMS; Δ = best − "
               f"second on the keys both score, with its 95 % interval, not adjusted for the {fam} pairs of this run. "
               "Chosen and tested on the same records: optimistic intervals (the pair to test on a later test "
               "list)."), ""]
    rows = [[r["scenario_id"], r["fiducial"], r["best"], r["second"], r["candidates"], r["common_records"],
             _ci(r, "d_rms", "+.2f"), _verdict(r, "")]
            for r in tables["best_vs_second"]]
    lines += [report.table(["Scenario", "Point", "Best", "Second", "Candidates", "Records", "ΔRMS (ms) [95 % CI]",
                            "ΔRMS in words"], rows,
                           [None, None, None, None, "d", "d", None, None]), ""]
    used = {}
    for r in tables["patient_bootstrap"]:
        used.setdefault(r["scenario_id"], set()).add(r["reference_row"])
    ref_lines = []
    for sid, rows_used in used.items():
        want, default = reference_row_of(sid.split("/", 1)[0].split(".", 1)[-1])
        txt = f"{sid}: {', '.join(sorted(rows_used))}"
        if want not in rows_used:
            txt += (f" (not the pre-registered row {want} of config/protocol.json reference_method_by_scenario: the "
                    "run's tables lack it, or were scored before the map, and the suite's row is used, so the record "
                    "and the patient intervals share it)")
        elif len(rows_used) > 1:
            txt += f" (the tables without {want} fall back to reference_method {default})"
        ref_lines.append(f"- Reference row, {txt}.")
    lines += ["## Patient-clustered bootstrap (PTB-XL)", "",
              (f"The suite's intervals with the patients as the resampled units ({PATIENT_UNIT_TEXT}; B = {nb}, seed "
               f"{seed}, percentile intervals): a sensitivity beside the record intervals of the reports, whose "
               "highlight rule stays the record bootstrap's. ΔRMS = method − reference row (the suite's row of the "
               "benchmark, below; column reference_row) on the same resampled patients, with its 95 % interval "
               f"(unadjusted). Every column: {PATIENT_TABLE}."), ""] + ref_lines + ([""] if ref_lines else [])
    rows = [[r["scenario_id"], r["method"], r["fiducial"], f"{r.get('patients', '–')} / {r.get('records', '–')}",
             _ci(r, "mean"), _ci(r, "sd", ".1f"), _ci(r, "robust_bias"), _ci(r, "robust_sd", ".1f"),
             _ci(r, "vs_ref_d_rms", "+.2f") if "vs_ref_d_rms" in r else "reference row" if not r["identical_to"]
             and r["method"] == r["reference_row"] else "–",
             _verdict(r, "vs_ref_") if "vs_ref_d_rms" in r else "–"] for r in tables["patient_bootstrap"]]
    lines += [report.table(["Scenario", "Method", "Measure", "Patients / records", "Mean (ms) [95 % CI, patients]",
                            "SD (ms) [95 % CI, patients]", "Robust bias (ms) [95 % CI, patients]",
                            "Robust SD (ms) [95 % CI, patients]", "ΔRMS vs reference row (ms) [95 % CI, patients]",
                            "ΔRMS in words (patients)"], rows, [None] * 10), ""]
    lines += ["## References", "", ("Bland JM, Altman DG. Agreement between methods of measurement with multiple "
              "observations per individual. J Biopharm Stat 2007;17(4):571-582. doi:10.1080/10543400701329422."), ""]
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--run", required=True, help="the run folder of the archive")
    ap.add_argument("--out", default="", help="output folder (default RUN/analyses)")
    ap.add_argument("--rescored", default="", help=("the benchmarks folder holding the reports of the run scored "
                                                    "again from its archive: the reference rows of the patient "
                                                    "bootstrap are read from those tables (default: the run's)"))
    args = ap.parse_args(argv)
    rd = Path(args.run).expanduser().resolve()
    if not (rd / "manifest.json").is_file():
        raise SystemExit(f"{rd}: not a run folder (no manifest.json)")
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    out = (Path(args.out).expanduser() if args.out else rd / "analyses").resolve()
    sealed = is_sealed(rd)
    if sealed and not out.is_relative_to(rd):
        raise SystemExit(f"{rd}: a sealed run; its analyses are written inside its own folder only")
    tables, notes = analyse(rd, nb, seed, args.rescored or None)
    out.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        if name == "patient_bootstrap":
            write_csv(out / PATIENT_TABLE, rows)
        else:
            write_table(out / f"{name}{archive.TABLE_EXT}", rows)
    if sealed:
        units = sorted({int(r[c]) for r in tables["patient_bootstrap"] for c in ("patients", "vs_ref_common_patients")
                        if isinstance(r.get(c), (int, np.integer)) and r[c] >= 2})
        idx = archive.write_bootstrap_indices(out, units, PATIENT_INDICES)
        notes.append(f"sealed run: the patient resample indices in {idx['file']} (sha256 {idx['sha256']}; arrays "
                     "n<patients>, the patients numbered in the order of their first record)")
    (out / "report.md").write_text(report_md(rd, tables, notes, nb, seed))
    print(f"archive_analyses: {out}", file=sys.stderr)
    return tables


if __name__ == "__main__":
    main()
