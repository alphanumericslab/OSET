"""Sensitivity analysis of the per-beat median: the same per-beat points merged by the median (the method as it is),
the mean and the 20 % trimmed mean.

    python -m benchmarks.ecg_fiducial_points.per_beat_merge delineate --db qtdb --store DIR --run RUN_DIR [--workers N]
    python -m benchmarks.ecg_fiducial_points.per_beat_merge verify --store DIR --run RUN_DIR
    python -m benchmarks.ecg_fiducial_points.per_beat_merge score --store DIR --run RUN_DIR
    python -m benchmarks.ecg_fiducial_points.per_beat_merge report

It is not a benchmark of a new method and not part of run_all: the archived run holds the merged points only, so the
per-beat points are computed once more (``delineate``; the fusion, wavedet and the external methods are not run) and
kept, one file per record, in the folder --store, outside the archive, which is only read.

Per record, ecg_delineate_12lead(fiducial_source='per_beat_median') runs once; the points of every dominant beat
(its info["per_beat_points"], every processed window) are stored. The chain is then repeated for each merge with the
stored points in place of the per-beat delineation (``merge``): the majority rule (a wave is merged when at least half
of the beats have all of its points, else the average beat's wave stands), the rounding to a sample, the order check
and every later step (the P-synchrony check, the paced-onset clamp, the matching of the beats to the merged points)
are the same for the three merges. ``verify`` compares the median merge recomputed this way with the run's archived
output of the per-beat median, field by field, on every record; ``score`` refuses to score without it.

The setting: beats cut by the start or the end of the record are included in the clustering
(cluster_exclude_incomplete=False, SETTINGS), as in the archived run whose outputs the pages score. ``report`` writes
report.md again from the stored scores.csv.

Merges of n values of a point (samples), each rounded half to even:
- median;
- mean;
- trimmed mean: the mean without the floor(TRIM n) lowest and the floor(TRIM n) highest values (TRIM = 0.2; with
  fewer than 5 beats nothing is trimmed).

The scores are those of protocol version 3 (framework.evaluate, stats.paired): the errors, their record-bootstrap
intervals (PTB-XL: the patients are resampled, archive_analyses.patient_clusters) and the paired differences.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import contextlib
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

from benchmarks.common import archive, config, report, runner, stats
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points import raw

APP, BENCH = "ecg-fiducial-points", "per_beat_merge"
METHOD = "per_beat_median"
FUSION = "bayes"                # the reference row of the pages on PTB-XL against 12SL (the archived outputs)
SCORE_ROUNDING = 6e-5           # ms: scores.csv keeps 4 decimals
TRIM = 0.2                      # fraction of the beats removed from each end by the trimmed mean
MERGES = ("median", "mean", "trimmed_mean")
MERGE_LABELS = {"median": "Median (the method)", "mean": "Mean", "trimmed_mean": "20 % trimmed mean"}
#: ecg_delineate_12lead's keyword arguments beside the method's own: the behavior of the archived run (see above)
SETTINGS = {"cluster_exclude_incomplete": False}
WAVES = (("p_onset", "p_peak", "p_offset"), ("qrs_onset", "qrs_offset"), ("t_onset", "t_peak", "t_offset"),
         ("u_onset", "u_peak", "u_offset"))
#: the points that must be in time order after a merge
ORDER = (("p_onset", "p_peak", "p_offset", "qrs_onset"), ("qrs_onset", "qrs_offset"),
         ("qrs_offset", "t_onset", "t_peak", "t_offset"), ("t_offset", "u_onset", "u_peak", "u_offset"))
#: the record function of raw.py per database (the windows of the archived run)
RECORD = {"qtdb": raw.qtdb_record, "ludb": raw.ludb_record, "ptbxl": raw.ptbxl_record}
#: the fields of a raw output that are not the delineation (the run time, the record context)
NOT_COMPARED = ("seconds",)
NOT_COMPARED_WINDOW = ("context", "fusion_trace")


def trimmed_mean(v, trim=TRIM):
    """The mean of `v` without its floor(trim n) lowest and floor(trim n) highest values."""
    v = np.sort(np.asarray(v, float))
    k = math.floor(trim * v.size)
    return float(v[k:v.size - k].mean())


STATISTICS = {"median": lambda v: float(np.median(v)), "mean": lambda v: float(np.mean(v)),
              "trimmed_mean": trimmed_mean}


def merge(average, points, names, n_failed, statistic):
    """The merged points of one lead (or of the global points): `average` the average beat's points ({name: sample,
    or None}; a name left out stays out), `points` the beats' points (beats x names, NaN: missing), `n_failed` the
    beats whose delineation raised, `statistic` the merge of the values of one point. The rules are those of the
    per-beat median (oset.ecg.delineation.ecg_delineate_per_beat_median)."""
    out = dict(average)
    if not len(points):
        return out
    col = {k: i for i, k in enumerate(names)}
    for wave in WAVES:
        wave = [k for k in wave if k in out]
        if not wave:
            continue
        v = points[:, [col[k] for k in wave]]
        have = v[np.isfinite(v).all(axis=1)]
        if 2 * len(have) < len(points) + n_failed:      # fewer than half of the beats have the whole wave
            continue
        new = {**out, **{k: round(statistic(have[:, i])) for i, k in enumerate(wave)}}
        seqs = ([new.get(k) for k in s] for s in ORDER)
        if all(None in s or all(a <= b for a, b in zip(s, s[1:])) for s in seqs):
            out = new
    return out


def merge_all(points, statistic):
    """(global points, [points per lead]) merged from the stored per-beat points of one window."""
    g, ld = (np.asarray(points[k], float) for k in ("global", "leads"))     # None (JSON) -> NaN
    avg, names, nf = points["average"], points["names"], points["n_failed"]
    n = len(points["beats"])
    g, ld = g.reshape(n, len(names)), ld.reshape(n, len(avg["leads"]), len(names))
    return (merge(avg["global"], g, names, nf, statistic),
            [merge(a, ld[:, i], names, nf, statistic) for i, a in enumerate(avg["leads"])])


@contextlib.contextmanager
def _patched(obj, **attrs):
    old = {k: getattr(obj, k) for k in attrs}
    for k, v in attrs.items():
        setattr(obj, k, v)
    try:
        yield
    finally:
        for k, v in old.items():
            setattr(obj, k, v)


@contextlib.contextmanager
def _run_settings():
    """The method's keyword arguments with SETTINGS, and no record context (it is not scored)."""
    label, kw, trained = M.METHODS[METHOD]
    M.METHODS[METHOD] = (label, {**kw, **SETTINGS}, trained)
    try:
        with _patched(raw, record_context=lambda *a: {}):
            yield
    finally:
        M.METHODS[METHOD] = (label, kw, trained)


def delineate_record(db, rec):
    """The stored content of one record: the per-beat points of every window and the raw output (raw.py's layout) of
    each merge of them, and whether the chain's own output equals that of the median merge ("chain_same")."""
    from oset.ecg.delineation import _delineate_12lead as core
    windows = []
    own = raw.delineate

    def keep(x, fs, names, method):
        out = own(x, fs, names, method)
        windows.append(raw._jsonable(out["info"]["per_beat_points"]))
        return out
    with _run_settings(), _patched(raw, delineate=keep):
        chain = RECORD[db](rec, METHOD)
    if "error" in chain:
        return {"db": db, "rec": str(rec), "error": chain["error"], "tb": chain.get("tb", "")}
    windows = json.loads(json.dumps(windows))           # the merges read the points as they are stored
    out = {"db": db, "rec": str(rec), "fs": chain["fs"], "names": chain["names"], "settings": SETTINGS,
           "windows": windows, "raw": {}}
    for name, statistic in STATISTICS.items():
        at = iter(windows)

        def stored(dl, outs, n_failed=0, at=at, statistic=statistic):
            # The extremes over the leads are not rebuilt: no scored point reads them (global_points='multilead').
            dl["global"], dl["leads"] = merge_all(next(at), statistic)
        with _run_settings(), _patched(core, per_beat_outs=lambda *a, **k: {}, merge_beat_points=stored):
            r = RECORD[db](rec, METHOD)
        if "error" in r:
            return {"db": db, "rec": str(rec), "error": f"{name}: {r['error']}", "tb": r.get("tb", "")}
        out["raw"][name] = r
    out["chain_same"] = same(chain, out["raw"]["median"])
    return out


def comparable(r):
    """The delineation of a raw output as plain JSON (without the run time and the record context)."""
    r = json.loads(archive.dumps(r))
    r = {k: v for k, v in r.items() if k not in NOT_COMPARED}
    r["windows"] = [{k: v for k, v in w.items() if k not in NOT_COMPARED_WINDOW} for w in r["windows"]]
    return r


def same(a, b):
    return comparable(a) == comparable(b)


def records(db):
    """{list: [record]} of database `db` in this analysis (config/splits): never the PTB-XL test list."""
    if db == "ptbxl":
        return {"validation": [str(r) for r in config.split(config.ptbxl_split_name())["lists"]["validation"]]}
    lists = config.split(db)["lists"]
    val = [str(r) for r in lists["validation"]]
    if db == "ludb":
        return {"validation": val, "all": sorted({str(r) for v in lists.values() for r in v}, key=int)}
    return {"validation": val}


def every_record(db):
    ls = records(db)
    return ls.get("all", ls["validation"])


def store_path(store, db, rec):
    return Path(store) / db / f"{rec}{archive.RAW_EXT}"


def _task(rec, db, store):
    p = store_path(store, db, rec)
    if p.is_file():
        return "kept"
    r = delineate_record(db, rec)
    archive.write_gz_json(p, r)                         # atomic: an interrupted run resumes at the next record
    return "failed" if "error" in r else "computed"


def delineate(args):
    for db in args.db.split(","):
        recs = every_record(db)[:args.limit or None]
        res = runner.pmap(_task, recs, (db, args.store), args.workers, f"per-beat points {db}")
        print(f"{db}: {len(recs)} records: " + ", ".join(f"{k} {res.count(k)}" for k in sorted(set(res))), flush=True)


def archived_raw(run, db, method, rec):
    return archive.read_gz_json(Path(run) / "raw" / "delin" / db / method / f"{rec}{archive.RAW_EXT}")


def _verify_task(rec, db, store, run):
    p = store_path(store, db, rec)
    if not p.is_file():
        return {"rec": rec, "status": "missing"}
    s = archive.read_gz_json(p)
    if "error" in s:
        return {"rec": rec, "status": "failed", "error": s["error"]}
    a, b = comparable(archived_raw(run, db, METHOD, rec)), comparable(s["raw"]["median"])
    what = sorted({k for k in set(a) | set(b) if k != "windows" and a.get(k) != b.get(k)}
                  | {k for u, v in zip(a["windows"], b["windows"]) for k in set(u) | set(v) if u.get(k) != v.get(k)})
    if len(a["windows"]) != len(b["windows"]):
        what.append("windows")
    return {"rec": rec, "status": "differs" if what else "same", "fields": what, "chain_same": s["chain_same"]}


def verify(args):
    """The comparison of every stored record with the archive; {db: [record result]}, written to verification.json."""
    out = {}
    for db in RECORD:
        if not (Path(args.store) / db).is_dir():
            continue
        res = runner.pmap(_verify_task, every_record(db), (db, args.store, args.run), args.workers, f"verify {db}")
        out[db] = res
        n = {k: sum(r["status"] == k for r in res) for k in ("same", "differs", "failed", "missing")}
        chain = sum(not r.get("chain_same", True) for r in res)
        print(f"{db}: {len(res)} records: {n}; chain output other than the median of the stored points: {chain}")
        for r in res:
            if r["status"] != "same":
                print(f"  {r}")
    archive.atomic_text(Path(args.store) / "verification.json", json.dumps(
        {"run": Path(args.run).name, "method": METHOD, "databases": out}, indent=1) + "\n")
    return out


def beats_per_merge(store):
    """The count of delineated beats per record (every window of the record) and per merge (one window), per
    database: [scores row]."""
    out = []
    for db in RECORD:
        n = [[len(w["beats"]) for w in archive.read_gz_json(store_path(store, db, r))["windows"]]
             for r in every_record(db)]
        for unit, v in (("record", [sum(w) for w in n]), ("merge", [k for w in n for k in w])):
            q = np.percentile(v, (25, 50, 75))
            out.append({"part": "beats", "database": db, "unit": unit, "n": len(v), "beats_median": float(q[1]),
                        "beats_q1": float(q[0]), "beats_q3": float(q[2]), "beats_min": min(v), "beats_max": max(v)})
    return out


def _rows_task(rec, db, store, run):
    """{(scope, method): scoring.Rows} of one record, every merge (and the fusion on PTB-XL against 12SL)."""
    from benchmarks.ecg_fiducial_points import scoring as S
    raws = dict(archive.read_gz_json(store_path(store, db, rec))["raw"])
    out = {}
    if db == "ptbxl":
        raws[FUSION] = archived_raw(run, db, FUSION, rec)
    for m, r in raws.items():
        if db == "ludb":
            out["ludb_across", m], out["ludb_lead", m] = S.ludb_rows(r, rec)
        elif db == "qtdb":
            out["qtdb", m] = S.qtdb_rows(r, rec)
        else:
            out["ptbxl_12sl", m] = S.ptbxl_rows(r, rec)
            if m != FUSION:
                out["ptbxl_unig", m] = S.ptbxl_rows(r, rec, ref_table=S.unig_table())
    return out


def score_rows(rows, scope, lst, recs, clusters):
    """The scores.csv rows of one scope (benchmark) and record list: per point and merge, the statistics of the
    errors with their intervals, the Se within the CSE tolerance, and the paired differences against the median."""
    from benchmarks.ecg_fiducial_points import archive_analyses as A
    from benchmarks.ecg_fiducial_points import framework, scoring
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    out = []
    for k in scoring.KEYS:
        err = {m: framework.keyed(a, k, recs) for m, a in rows.items()}
        if not err["median"]:
            continue
        for m in MERGES:
            ev = framework.point_eval(rows[m], k, p["point_tolerance_ms"][k], recs, boot=False)
            row = {"part": "scores", "scope": scope, "list": lst, "point": k, "merge": m,
                   "bootstrap_unit": "record" if clusters is None else A.PATIENT_UNIT,
                   "reference_points": ev["ref_n"], "se_cse": ev.get("se_cse"), **A.summary(err[m], nb, seed, clusters)}
            for ref, name in (("median", "vs_median_"), (FUSION, "vs_fusion_")):
                if ref in err and m != ref:
                    q = stats.paired(err[ref], err[m], nb, seed, clusters=clusters)
                    row.update(A.paired_row(q, name))
                    row.update({f"{name}only_ref": q["only_a"], f"{name}only_merge": q["only_b"]})
            out.append(row)
    return out


def check_median(rows, bench):
    """The median's estimates of `rows` equal those of the stored report of benchmark `bench` (its scores.csv, the
    validation list); raises otherwise. Returns the count of values compared."""
    f = report.results_dir(APP, bench) / report.LATEST / "scores.csv"
    with open(f, newline="", encoding="utf-8") as fh:
        want = {r["point"]: r for r in csv.DictReader(fh) if r["part"] == "validation" and r["method"] == METHOD}
    n = 0
    for r in (r for r in rows if r["merge"] == "median" and r["list"] == "validation"):
        for k in ("robust_bias", "robust_sd", "mean", "sd", "rms", "n", "records"):
            if abs(float(want[r["point"]][f"err_{k}"]) - r[k]) > SCORE_ROUNDING:
                raise SystemExit(f"{bench} {r['point']} {k}: {r[k]} here, {want[r['point']][f'err_{k}']} in {f}")
            n += 1
    return n


def score(args):
    """Score the merges and write results/LATEST (scores.csv, metadata.json, report.md)."""
    from benchmarks.ecg_fiducial_points import archive_analyses as A
    from benchmarks.ecg_fiducial_points.scoring import Rows
    ver = json.loads((Path(args.store) / "verification.json").read_text())
    bad = [(db, r["rec"]) for db, v in ver["databases"].items() for r in v if r["status"] != "same"]
    if set(ver["databases"]) != set(RECORD) or ver["run"] != Path(args.run).name or bad:
        raise SystemExit(f"score: the median merge is not verified against {args.run} on every record: {bad[:5]}")
    scores = beats_per_merge(args.store)
    checked = {}
    for db in RECORD:
        got = runner.pmap(_rows_task, every_record(db), (db, args.store, args.run), args.workers, f"rows {db}")
        rows = {}
        for one in got:
            for (scope, m), r in one.items():
                rows.setdefault(scope, {}).setdefault(m, Rows()).extend(r)
        clusters = None
        if db == "ptbxl":
            with open(Path(args.run) / "records.csv", newline="", encoding="utf-8") as fh:
                info = {r["record"]: r for r in csv.DictReader(ln for ln in fh if not ln.startswith("#"))
                        if r["database"] == db}
            clusters = A.patient_clusters(every_record(db), info)
        for scope, r in rows.items():
            arrays = {m: v.arrays() for m, v in r.items()}
            new = [x for lst, recs in records(db).items() for x in score_rows(arrays, scope, lst, recs, clusters)]
            checked[scope] = check_median(new, scope)
            scores += new
            print(f"{scope}: {len(new)} rows; {checked[scope]} estimates of the median equal the stored report's",
                  flush=True)
    write_results(args, scores, ver, checked)
    return scores


#: the lists of the summary: (scope, its reference, the points shown)
SUMMARY = (("ludb_across", "LUDB, across leads (cardiologists)", ("t_offset", "QT")),
           ("ludb_lead", "LUDB, per lead (cardiologists)", ("t_offset", "QT")),
           ("qtdb", "QTDB (cardiologist)", ("t_offset", "QT")),
           ("ptbxl_12sl", "PTB-XL (12SL)", ("QT",)),
           ("ptbxl_unig", "PTB-XL (Uni-G)", ("QT",)))
SETTING_TEXT = ("Beats cut by the start or the end of the record are included in the clustering "
                "(`cluster_exclude_incomplete=False`).")


def read_results():
    """(rows of scores.csv, metadata) of results/LATEST."""
    folder = report.results_dir(APP, BENCH) / report.LATEST
    with open(folder / "scores.csv", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f)), json.loads((folder / "metadata.json").read_text(encoding="utf-8"))


def _paired(r, ref="median"):
    return tuple(float(r[f"vs_{ref}_d_rms{e}"]) for e in ("", "_low", "_high"))


def _signed(d):
    return f"{d[0]:+.2f} [{d[1]:+.2f}, {d[2]:+.2f}]"


def _excludes_zero(d):
    return d[1] > 0 or d[2] < 0


def _words(d):
    """'lower by x ms (95 % CI a to b ms)' of a paired difference whose interval excludes 0."""
    a, b = sorted(map(abs, d[1:]))
    return f"{'lower' if d[0] < 0 else 'higher'} by {abs(d[0]):.2f} ms (95 % CI {a:.2f} to {b:.2f} ms)"


def summary_md(scores):
    """The claim, the table of T end and QT and the other points in short, from the rows of scores.csv (the
    validation lists). The leaderboard and the report print the same text."""
    from benchmarks.ecg_fiducial_points import scoring
    at = {(r["scope"], r["point"], r["merge"]): r for r in scores
          if r["part"] == "scores" and r["list"] == "validation"}
    others = MERGES[1:]
    name = {"mean": "the mean", "trimmed_mean": "the 20 % trimmed mean"}
    label = {s: t for s, t, _ in SUMMARY}
    shown = [(s, k) for s, _, ks in SUMMARY for k in ks]
    most = max(abs(_paired(at[s, k, m])[0]) for s, k in shown for m in others)
    marked = [f"{name[m]} has a {scoring.LABELS[k]} RMS {_words(_paired(at[s, k, m]))} on {label[s]}"
              for m in others for s, k in shown if _excludes_zero(_paired(at[s, k, m]))]
    text = [f"**Merging the same beats by the mean or the 20 % trimmed mean instead of the median changes the RMS error "
            f"of T end and QT by at most {most:.1f} ms on every validation list.** "
            + (f"Where the 95 % CI excludes 0: {'; '.join(marked)}." if marked else "No 95 % CI excludes 0."), "",
            "| List (reference) | Measure | Records | Median: RMS (ms) | Mean: ΔRMS (ms) [95 % CI] | "
            "20 % trimmed mean: ΔRMS (ms) [95 % CI] |", "|---|---|---|---|---|---|"]
    for s, k in shown:
        r = at[s, k, "median"]
        text.append(f"| {label[s]} | {scoring.LABELS[k]} | {int(float(r['records']))} | {float(r['rms']):.1f} | "
                    + " | ".join(_signed(_paired(at[s, k, m])) for m in others) + " |")
    text += ["", "ΔRMS: the merge minus the median, paired on the same beats; negative: the merge has the lower RMS. The "
             "intervals resample records (PTB-XL: patients) and are not adjusted for the number of comparisons.", ""]
    rest = []
    for m in others:
        d = {(s, k): _paired(r) for (s, k, mm), r in at.items() if mm == m}
        up, down = sum(v[1] > 0 for v in d.values()), sum(v[2] < 0 for v in d.values())
        s, k = max(d, key=lambda q: abs(d[q][0]))
        rest.append(f"for {name[m]} the interval lies above 0 in {up} and below 0 in {down} of {len(d)} comparisons, and "
                    f"the largest ΔRMS is {_signed(d[s, k])} ms ({scoring.LABELS[k]}, {label[s]})")
    text.append("Over every point and interval of the five lists, " + "; ".join(rest) + ".")
    return "\n".join(text)


def beats_md(scores):
    n = {(r["database"], r["unit"]): r for r in scores if r["part"] == "beats"}
    names = {"qtdb": "QTDB", "ludb": "LUDB", "ptbxl": "PTB-XL"}
    out = ["| Database | Records | Beats per record: median [IQR], range | Beats per merge: median [IQR], range |",
           "|---|---|---|---|"]
    for db in RECORD:
        cells = []
        for unit in ("record", "merge"):
            r = n[db, unit]
            v = [float(r[f"beats_{k}"]) for k in ("median", "q1", "q3", "min", "max")]
            cells.append("{:g} [{:g}, {:g}], {:g} to {:g}".format(*v))
        out.append(f"| {names[db]} | {int(float(n[db, 'record']['n']))} | {' | '.join(cells)} |")
    return "\n".join(out)


def report_md(scores, meta):
    """report.md from the rows of scores.csv and metadata.json."""
    from benchmarks.ecg_fiducial_points import scoring
    titles = {s: t for s, t, _ in SUMMARY}
    out = ["# Sensitivity analysis: the merge of the per-beat points", "",
           "The per-beat median delineates every beat of the dominant cluster and merges the beats' points by their "
           "median. This analysis merges the same points by the mean and by the 20 % trimmed mean (the mean without "
           "the floor(0.2 n) lowest and floor(0.2 n) highest of n values). It is not a comparison of new methods; "
           "the method and its default are the median.", "",
           "## Summary", "", summary_md(scores), "",
           "## Method", "",
           f"- Outputs: run {meta['run_id']}, `ecg_delineate_12lead(fiducial_source='per_beat_median')`. "
           + SETTING_TEXT,
           "- The archived run holds merged points only; the points of every beat were computed again. The median of "
           "these points equals the archived output of the run on "
           + ", ".join(f"{meta['verified_records'][db]} of {meta['records'][db]} {n} records"
                       for db, n in (("qtdb", "QTDB"), ("ludb", "LUDB"), ("ptbxl", "PTB-XL"))) + ".",
           "- The three merges share the majority rule (a wave is merged when at least half of the beats have all its "
           "points, else the average beat's wave stands), the rounding to a sample, the order check and every later "
           "step: the P-synchrony check, the paced-onset clamp and the matching of beats to the merged points.",
           f"- Scores: protocol version {meta['protocol_version']}, {meta['bootstrap']['resamples']} bootstrap resamples "
           "of the records (PTB-XL: of the patients). PTB-XL is the validation fold; its test fold is not used.",
           "- ΔRMS uses the beats that both merges score; the RMS of a row uses every beat its merge scores, so ΔRMS can "
           "differ from the difference of two rows.", "",
           "## Beats", "",
           "The delineated beats of the dominant cluster. A merge is one analyzed window; a QTDB record has several "
           "windows, a LUDB or PTB-XL record has one.", "", beats_md(scores), ""]
    rows = [r for r in scores if r["part"] == "scores"]
    for scope, lst in dict.fromkeys((r["scope"], r["list"]) for r in rows):
        rs = [r for r in rows if (r["scope"], r["list"]) == (scope, lst)]
        fusion = scope == "ptbxl_12sl"
        out += [f"## {titles[scope]}, {'validation list' if lst == 'validation' else 'every record (development included)'}",
                "", "| Measure | Merge | Records / n | Bias (ms) | SD (ms) | Robust bias (ms) | Robust SD (ms) | RMS (ms) | "
                "ΔRMS from the median (ms) [95 % CI] |" + (" ΔRMS from the fusion (ms) [95 % CI] |" if fusion else ""),
                "|" + "---|" * (10 if fusion else 9)]
        for r in rs:
            v = {k: float(r[k]) for k in ("mean", "sd", "robust_bias", "robust_sd", "rms")}
            cells = [scoring.LABELS[r["point"]], MERGE_LABELS[r["merge"]],
                     f"{int(float(r['records']))} / {int(float(r['n']))}", f"{v['mean']:+.1f}", f"{v['sd']:.1f}",
                     f"{v['robust_bias']:+.1f}", f"{v['robust_sd']:.1f}", f"{v['rms']:.1f}",
                     "reference" if r["merge"] == "median" else _signed(_paired(r))]
            out.append("| " + " | ".join(cells + ([_signed(_paired(r, "fusion"))] if fusion else [])) + " |")
        if fusion:
            out += ["", "The fusion is the Bayesian fusion fitted to 12SL, the reference row of this list, from its archived "
                    "outputs."]
        out.append("")
    out += ["## Reproduce", "", "```bash",
            *(f"python -m benchmarks.ecg_fiducial_points.per_beat_merge {s} --store STORE --run RUN_DIR"
              for s in ("delineate", "verify", "score")), "```", "",
            "`STORE` keeps the per-beat points, one file per record, outside the archived run `RUN_DIR`, which is only "
            "read."]
    return report.define_unig(stats.unsigned_zero("\n".join(out) + "\n"))


def write_report(args=None):
    """report.md from the stored scores.csv and metadata.json."""
    archive.atomic_text(report.results_dir(APP, BENCH) / report.LATEST / "report.md", report_md(*read_results()))
    return True


def write_results(args, scores, ver, checked):
    folder = report.results_dir(APP, BENCH) / report.LATEST
    folder.mkdir(parents=True, exist_ok=True)
    report.write_scores(folder / "scores.csv", scores)
    p = config.protocol()
    meta = {"run_id": ver["run"], "method": METHOD, "settings": SETTINGS, "merges": MERGE_LABELS, "trim": TRIM,
            "protocol_version": p["protocol_version"], "bootstrap": p["bootstrap"],
            "records": {db: len(every_record(db)) for db in RECORD},
            "verified_records": {db: sum(r["status"] == "same" for r in v) for db, v in ver["databases"].items()},
            "estimates_checked": checked, "sensitivity": True}
    archive.atomic_text(folder / "metadata.json", json.dumps(meta, indent=1) + "\n")
    write_report()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("step", choices=("delineate", "verify", "score", "report"))
    ap.add_argument("--store", help="the folder of the per-beat points (outside the archive)")
    ap.add_argument("--run", help="the archived run compared with (only read)")
    ap.add_argument("--db", default=",".join(RECORD), help="delineate: comma-separated databases")
    ap.add_argument("--workers", type=int, default=runner.DEFAULT_WORKERS)
    ap.add_argument("--limit", type=int, default=0, help="delineate: only the first N records of each database")
    args = ap.parse_args(argv)
    if args.step == "report":
        return write_report()
    if not (args.store and args.run):
        ap.error("--store and --run are required")
    if Path(args.run).resolve() in (Path(args.store).resolve(), *Path(args.store).resolve().parents):
        raise SystemExit("--store: a folder outside the archived run (it is only read)")
    return {"delineate": delineate, "verify": verify, "score": score}[args.step](args)


if __name__ == "__main__":
    sys.exit(0 if main() is not None else 0)
