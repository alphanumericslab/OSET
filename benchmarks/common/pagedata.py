"""Readers of one benchmark run for the benchmark pages (benchmarks.common.pages).

Every number of the pages comes from one run folder of the archive ($OSET_BENCH_ARCHIVE/<run_id>,
benchmarks/common/archive.py): the scores and metadata each benchmark wrote (results/<application>/<benchmark>/),
its per-record, per-beat and value tables, records.csv (the record context of the strata) and the post-hoc analyses
(analyses/, ecg-fiducial-points/archive_analyses.py, run from the archive alone when missing). The protocol, the
lists and the shipped calibrations come from the checkout (config/, python/src/oset/data); the pages state the
checkout's protocol. A run archived before the renaming of benchmarks.RENAMED is read under the new names.

Nothing is synthetic: an item the run does not hold raises ``NotAvailable``, and the page writes a one-line "not
available in this run" note in place of the figure, table or section that needs it.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import csv
import functools
import gzip
import json
import math
import re
from pathlib import Path

import numpy as np

from benchmarks import current_name, legacy_name
from benchmarks.common import archive

BENCH = Path(__file__).resolve().parents[1]        # benchmarks/
PUBLIC = BENCH.parent
#: the run being presented (bind)
RUN = {"dir": None}


#: the one-line note that replaces a figure, table or section the run cannot fill
NOT_IN_RUN = "*Not available in this run ({what}).*"


class NotAvailable(LookupError):
    """An item of the pages that the run does not hold (a benchmark not run, a method or point not scored)."""


class Rows(dict):
    """{key: row}; a missing key raises NotAvailable (the section that needs it writes its note)."""

    def __init__(self, *a, what="", **k):
        super().__init__(*a, **k)
        self.what = what

    def __missing__(self, key):
        raise NotAvailable(f"{self.what} {key}".strip())


def bind(rd):
    """Present the run folder `rd` (its manifest must exist); clears the readers' caches."""
    rd = Path(rd).expanduser().resolve()
    if not (rd / "manifest.json").is_file():
        raise SystemExit(f"{rd}: not a run folder (no manifest.json)")
    RUN["dir"] = rd
    for f in (_read_result, _table, records, manifest, analyses_table, _scored_records, scenario_params, bench_list):
        f.cache_clear()
    return rd


def run_dir():
    if RUN["dir"] is None:
        raise RuntimeError("pagedata.bind(run folder) first")
    return RUN["dir"]


def num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return math.nan
    return v


def share_pct(count, total):
    """100 * count / total (%), from the stored counts; NaN when total is 0 or not finite. A page prints a share
    from its counts, never from a stored ratio that was rounded when it was written (double rounding)."""
    count, total = num(count), num(total)
    return 100.0 * count / total if finite(total) and total > 0 and finite(count) else math.nan


def finite(*v):
    return all(isinstance(x, float) and math.isfinite(x) for x in v)


def paired_side(r, stem):
    """Where the 95 % interval of the paired difference `stem` of a scores row lies (its columns <stem>_low and
    <stem>_high, method − reference row): -1 wholly below 0, +1 wholly above 0, 0 when it includes 0, None when the
    row holds no interval (the reference row, or a method that was not compared). The one test behind every bold
    mark, faded marker and count of the pages; the intervals are not adjusted for the number of comparisons."""
    lo, hi = num((r or {}).get(f"{stem}_low")), num((r or {}).get(f"{stem}_high"))
    if not finite(lo, hi):
        return None
    return -1 if hi < 0 else 1 if lo > 0 else 0


def marked(r, stem, higher=False):
    """The bold rule of the pages (benchmarks.common.stats.highlight on a scores row): True when the paired 95 %
    interval of `stem` excludes 0 on the side of a lower error (above 0 when `higher`: Se, PPV)."""
    return paired_side(r, stem) == (1 if higher else -1)


@functools.cache
def manifest():
    return archive.manifest(run_dir())


def result_path(app, bench, name):
    """The file `name` of the results of <app>/<bench> in the run (under its old application name too)."""
    for a in (app, legacy_name(app)):
        p = run_dir() / "results" / a / bench / name
        if p.is_file():
            return p
    raise NotAvailable(f"{app}/{bench}: {name}")


def has(app, bench):
    """The run holds the results of <app>/<bench>."""
    try:
        result_path(app, bench, "scores.csv")
        return True
    except NotAvailable:
        return False


def _additions_of(app, bench):
    """The names of the additions of the run that hold <app>/<benchmark> (manifest ``additions``), in order."""
    out = []
    for name, add in (manifest().get("additions") or {}).items():
        secs = {b.get("section", "") for b in add.get("benchmarks", [])}
        if any(sec in (f"{a}/{bench}+{name}" for a in (app, legacy_name(app))) for sec in secs):
            out.append(name)
    return out


_PAIRED = re.compile(r"^(d_.*|p|common_pairs|reference_row)$")
_ROW_KEY = ("part", "point", "stratum", "lead", "scenario_id", "record", "fiducial", "ref_beat", "group", "list", "snr")


def _who(r):
    """The method of a row: its `method` column, or `detector` (the R-peak tables)."""
    return r.get("method", r.get("detector", ""))


def _merge_additions(rows, extra):
    """`rows` and the rows of the additions (`extra`: lists of rows) of methods the run's own rows do not hold (the
    `method` column, or `detector`). An addition may rerun a method of the run (e.g. its reference row): the run's
    own row is kept, and when it holds no paired comparison (the run's reference row) it takes the addition's paired
    columns against a method new in the addition (e.g. the per-beat median against the fusion calibrated to
    Uni-G)."""
    rows = [dict(r) for r in rows]
    have = {_who(r) for r in rows}
    for add in extra:
        new = {_who(r) for r in add} - have
        rerun = {(_who(r), *(r.get(k, "") for k in _ROW_KEY)): r for r in add
                 if _who(r) in have and r.get("reference_row", "") in new and r.get("d_rms_vs_default", "") != ""}
        for r in rows:
            a = rerun.get((_who(r), *(r.get(k, "") for k in _ROW_KEY)))
            if a is not None and r.get("d_rms_vs_default", "") == "":
                r.update({k: v for k, v in a.items() if _PAIRED.match(k)})
        rows += [r for r in add if _who(r) in new]
    return tuple(rows)


#: the re-scored tables of the run (``rescored``): a benchmarks folder whose <app>/<bench>/results/LATEST/ hold the
#: run scored again from its archive by the current protocol (run_all --from-archive), or None (the run's stored
#: tables); "rows": per (app, bench) [rows read, True when they are the re-scored table]; "analyses": the folder of
#: the run's post-hoc analyses computed again (archive_analyses --run RUN --out DIR), or None (the run's own)
RESCORED = {"dir": None, "rows": {}, "analyses": None}


def rescored(folder, analyses=None):
    """Read the scores of the run from the re-scored reports under `folder` (a benchmarks folder; None: the run's
    stored tables). For a run archived under an earlier protocol version: ``run_all --from-archive`` scores the
    same archive again by the current protocol (no method is run), and the pages then read those tables
    **entirely**: every estimate, interval, paired difference, reference row and stratum of a page is the one its
    report prints, so a page and its report cannot disagree. (Until OSET 5.1.0 the pages took only the intervals
    of the order statistics from the re-scored tables and kept the run's stored comparisons, which on the PTB-XL
    validation list were against another reference row than the reports'.) A benchmark of the run without a
    re-scored table is read from the run, and counted (RESCORED["rows"]). `analyses`: the folder of the run's
    post-hoc analyses computed again by the current protocol (None: the run's analyses/ folder)."""
    RESCORED["dir"] = Path(folder).expanduser().resolve() if folder else None
    RESCORED["analyses"] = Path(analyses).expanduser().resolve() if analyses else None
    RESCORED["rows"] = {}
    _read_result.cache_clear()
    analyses_table.cache_clear()


def rescored_path(app, bench, name):
    """The file `name` of the re-scored results of <app>/<bench> (``rescored``), or None when there is none."""
    if RESCORED["dir"] is None:
        return None
    p = RESCORED["dir"] / app / bench / "results" / "LATEST" / name
    return p if p.is_file() else None


@functools.cache
def _read_result(app, bench, name):
    new = rescored_path(app, bench, name) if name == "scores.csv" else None
    if new is not None:
        # the re-scored table holds every method of the run, those of its additions included (the replay reads
        # their taped outputs), so nothing is merged
        result_path(app, bench, name)               # NotAvailable when the run itself does not hold the benchmark
        with open(new, newline="", encoding="utf-8") as fh:
            rows = tuple(csv.DictReader(line for line in fh if not line.startswith("#")))
        RESCORED["rows"][(app, bench)] = [len(rows), True]
        return rows
    with open(result_path(app, bench, name), newline="", encoding="utf-8") as fh:
        rows = tuple(csv.DictReader(fh))
    if not name.endswith(".csv"):
        return rows
    extra = []
    for add in _additions_of(app, bench):
        try:
            with open(result_path(app, f"{bench}+{add}", name), newline="", encoding="utf-8") as fh:
                extra.append(tuple(csv.DictReader(fh)))
        except NotAvailable:
            pass
    rows = _merge_additions(rows, extra)
    if RESCORED["dir"] is not None and name == "scores.csv":
        RESCORED["rows"][(app, bench)] = [len(rows), False]
    return rows


def read(app, bench, name="scores.csv"):
    """[row] of the CSV `name` of the results of <app>/<bench>."""
    return [dict(r) for r in _read_result(app, bench, name)]


def metadata(app, bench):
    """The metadata.json of <app>/<bench>: that of its re-scored report (``rescored``) when there is one, else the
    run's."""
    result_path(app, bench, "metadata.json")        # NotAvailable when the run does not hold the benchmark
    new = rescored_path(app, bench, "metadata.json")
    return json.loads((new or result_path(app, bench, "metadata.json")).read_text())


def json_file(rel):
    """A configuration file of the checkout (benchmarks/<rel>)."""
    with open(BENCH / rel, encoding="utf-8") as fh:
        return json.load(fh)


# ---------------------------------------------------------------------------------------------------------------
# The fiducial-point benchmarks shown on the pages: key -> benchmark, scored part, scenario (database, condition),
# labels, data use
APP_FP, APP_RP, APP_MS, APP_ST = ("ecg-fiducial-points", "ecg-r-peak-detection", "ecg-12lead-measurements",
                                  "ecg-st-level")
FP_DB = {
    "ludb": {"bench": "ludb_across", "part": "validation", "db": "ludb", "cond": "across",
             "label": "LUDB, across leads", "ref": "LUDB human annotations",
             "use": "validation (records seen during development)"},
    "ludb_lead": {"bench": "ludb_lead", "part": "validation", "db": "ludb", "cond": "lead",
                  "label": "LUDB, lead by lead", "ref": "LUDB human annotations",
                  "use": "validation (records seen during development)"},
    "crossfit": {"bench": "ludb_crossfit", "part": "all folds", "db": "ludb", "cond": "across_crossfit",
                 "label": "LUDB, cross-fitted", "ref": "LUDB human annotations",
                 "use": "cross-fitted validation (records seen during development)"},
    "qtdb": {"bench": "qtdb", "part": "validation", "db": "qtdb", "cond": "q1c", "label": "QTDB",
             "ref": "human annotator q1c", "use": "validation (records seen during development)"},
    "ptbxl": {"bench": "ptbxl_12sl", "part": "validation", "db": "ptbxl", "cond": "12sl",
              "label": "PTB-XL validation", "ref": "GE 12SL", "use": "validation (records not used for calibration)"},
    "unig": {"bench": "ptbxl_unig", "part": "validation", "db": "ptbxl", "cond": "unig",
             "label": "PTB-XL validation", "ref": "Uni-G", "use": "validation (records not used for calibration)"},
}
for _v in FP_DB.values():
    _v["dir"] = f"{APP_FP}/{_v['bench']}"

# (key, display name, is an interval)
FP_MEASURES = [
    ("qrs_onset", "QRS onset", False), ("qrs_offset", "QRS end", False), ("t_offset", "T end", False),
    ("p_onset", "P onset", False), ("p_offset", "P end", False), ("QRSdur", "QRS duration", True),
    ("QT", "QT interval", True), ("PR", "PR interval", True), ("Pdur", "P duration", True),
    ("p_peak", "P peak", False), ("t_peak", "T peak", False),
]
FP_NAME = {k: n for k, n, _ in FP_MEASURES}
FP_INTERVAL = {k: i for k, _, i in FP_MEASURES}
TEXT_COLUMNS = ("part", "point", "method", "stratum", "method_b", "identical_to", "iec_check", "reference", "entry",
                "unit", "baseline", "reading", "family", "detector", "lead", "variant", "db", "database", "list",
                "snr", "noise", "benchmark", "label", "kind", "scenario_id", "fiducial", "fusion", "best", "second",
                "folds", "group", "set", "noise_type", "record_set", "statistic", "offsets_ms", "data_use", "class",
                "bold_se", "bold_ppv", "snr_db", "unit_definition", "reference_row")


def typed(r):
    return {k: (v if k in TEXT_COLUMNS else num(v)) for k, v in r.items()}


def fp_scores(db):
    """Rows {(method, point): row with floats} of the scored list of a fiducial-point benchmark (empty when the run
    does not hold it)."""
    spec = FP_DB[db]
    out = Rows(what=spec["label"])
    if not has(APP_FP, spec["bench"]):
        return out
    for r in read(APP_FP, spec["bench"]):
        if r["part"] != spec["part"] or r.get("stratum", "") not in ("", "all scored records"):
            continue
        out[(r["method"], r["point"])] = typed(r)
    return out


def strata_scores(db):
    """{(method, point, stratum): row} of the pre-registered strata of a fiducial-point benchmark."""
    spec = FP_DB[db]
    if not has(APP_FP, spec["bench"]):
        return {}
    return {(r["method"], r["point"], r["stratum"]): typed(r) for r in read(APP_FP, spec["bench"])
            if r["part"] == "strata"}


def timing():
    return {r["method"]: {k: num(v) for k, v in r.items() if k not in ("benchmark", "method")}
            for r in read(APP_FP, "timing")}


def nstdb_fp():
    return read(APP_FP, "nstdb")


def unig_vs_12sl():
    """Rows {interval or point: row} of Uni-G − 12SL on the scored PTB-XL records (ptbxl_unig, part unig_vs_12sl):
    n, mean, SD, robust bias, robust SD, RMS, median and their 95 % intervals."""
    out = Rows(what="Uni-G against 12SL")
    if not has(APP_FP, "ptbxl_unig"):
        return out
    for r in read(APP_FP, "ptbxl_unig"):
        if r["part"] == "unig_vs_12sl":
            t = typed(r)
            t["n"] = t.get("reference_points", math.nan)
            out[r["point"]] = t
    return out


def wavedet_martinez(lead="best"):
    """{(variant, point): row} of the literature check of wavedet on every QTDB record (not a split, not a ranking)."""
    return {(r["variant"], r["point"]): typed(r) for r in read(APP_FP, "wavedet_martinez") if r["lead"] == lead}


def qrs_scores(db):
    return read(APP_RP, db)


def meas_scores():
    return read(APP_MS, "ptbxl_12sl")


def st_scores():
    return read(APP_ST, "edb")


def qtdb_interobserver():
    """Rows {point: (SD, robust SD, pairs, records)} of q2c − q1c on the scored QTDB list."""
    if not has(APP_FP, "qtdb"):
        return Rows(what="QTDB q2c − q1c")
    return Rows({r["point"]: (num(r["interobserver_sd"]), num(r["interobserver_robust_sd"]), r["pairs"],
                              r["records"])
                 for r in read(APP_FP, "qtdb") if r["part"] == "interobserver_floor"}, what="QTDB q2c − q1c")


def calibration(reference):
    """The fusion calibration distributed with OSET (python/src/oset/data) for `reference`."""
    p = PUBLIC / "python" / "src" / "oset" / "data" / f"ecg_delineate_fusion_bayes_{reference}.json"
    if not p.is_file():
        raise NotAvailable(f"the shipped calibration {p.name}")
    return json.loads(p.read_text(encoding="utf-8"))


def shipped_hashes():
    """(Rows {reference: (sha256, last commit)} of the shipped fusion calibrations, the OSET commit) as the run
    records them (the metadata of its first fiducial-point benchmark that lists them)."""
    for bench in ("ludb_across", "ludb_lead", "qtdb", "ptbxl_12sl"):
        try:
            meta = metadata(APP_FP, bench)
        except NotAvailable:
            continue
        out = {}
        for path, v in (meta.get("shipped_calibrations") or {}).items():
            for ref in ("12sl", "cardiologists", "unig"):
                if path.endswith(f"ecg_delineate_fusion_bayes_{ref}.json"):
                    out[ref] = (v["sha256"], v.get("last_commit", ""))
        return Rows(out, what="shipped calibration"), meta["oset_commit"]
    return Rows(what="shipped calibration"), ""


def same_outputs(a, b):
    """Two score rows that are the same to the stored precision (identical method outputs)."""
    keys = ("err_mean", "err_sd", "err_rms", "err_mae", "se_cse", "tp")
    return all((not finite(a.get(k, math.nan)) and not finite(b.get(k, math.nan))) or a.get(k) == b.get(k)
               for k in keys)


def wavedet_fix_flags():
    """The correction switches of OSET's wavedet reimplementation (FIX_FLAGS), read from its source."""
    src = (PUBLIC / "third_party/wavedet/python/src/oset_wavedet/ecg_delineate_wavedet.py").read_text(
        encoding="utf-8")
    fixes = re.findall(r'^\s+"(fix_[a-z0-9_]+)":\s*True', src, flags=re.MULTILINE)
    extra = re.search(r'FIX_FLAGS = .*\+ \(([^)]*)\)', src)
    return fixes + ([x.strip().strip('"') for x in extra.group(1).split(",") if x.strip()] if extra else [])


# ---------------------------------------------------------------------------------------------------------------
# The run's tables
@functools.cache
def _table(kind, tag):
    p = archive.archived_file(run_dir() / kind / f"{tag}{archive.TABLE_EXT}")
    if not p.is_file():
        return ()
    with gzip.open(p, "rt", newline="") as f:
        rows = []
        for r in csv.DictReader(ln for ln in f if not ln.startswith("#")):
            r["scenario_id"] = current_name(r["scenario_id"])
            rows.append(r)
        return tuple(rows)


def table(kind, app, bench):
    """[row] of the run's table `kind` (per_beat, per_record, values, detections, ...) of <app>/<bench> (under its
    old application name too), with the rows of its additions' methods that the run's own table does not hold."""
    own = _table(kind, f"{app}.{bench}") or _table(kind, f"{legacy_name(app)}.{bench}")
    extra = []
    for add in _additions_of(app, bench):
        for a in (app, legacy_name(app)):
            # an addition's rows carry its scenario id (<app>.<bench>+<addition>/...): the run's own one here
            extra.append(tuple({**r, "scenario_id": r["scenario_id"].replace(f"+{add}/", "/", 1)}
                               for r in _table(kind, f"{a}.{bench}+{add}")))
    return _merge_additions(own, [t for t in extra if t])


@functools.cache
def records():
    """{(database, record): records.csv row} of the run."""
    p = run_dir() / "records.csv"
    if not p.is_file():
        return {}
    with open(p, newline="") as fh:
        return {(r["database"], r["record"]): r for r in csv.DictReader(fh)}


#: the list a fiducial-point benchmark scores (None: every record of its scenario)
SCORED_LIST = {"ludb": ("ludb", "validation"), "ludb_lead": ("ludb", "validation"),
               "qtdb": ("qtdb", "validation")}


@functools.cache
def _scored_records(db):
    sl = SCORED_LIST.get(db)
    if sl is None:
        return None
    tag = f"{sl[0]}/{sl[1]}"
    return frozenset(r for (d, r), row in records().items() if d == sl[0] and tag in row.get("lists", "").split(";"))


def scenario_id(db):
    spec = FP_DB[db]
    return f"{APP_FP}.{spec['bench']}/{spec['db']}/{spec['cond']}"


#: the PTB-XL v2 fold of each list (config/splits/ptbxl_patient_v2.json: strat_fold 9 validation, 10 test)
PTBXL_FOLD = {"validation": "fold 9", "test": "fold 10 (test)"}


@functools.cache
def scenario_params(sid):
    """The parameters of scenario `sid` in the run's scenarios.csv ({} when the run does not hold it)."""
    p = run_dir() / "scenarios.csv"
    if not p.is_file():
        return {}
    with open(p, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if current_name(r["scenario_id"]) == sid:
                return json.loads(r.get("params_json") or "{}")
    return {}


@functools.cache
def bench_list(app, bench):
    """'validation' or 'test': the PTB-XL list a benchmark of the run scored (the `list` parameter of its scenarios,
    else a condition named after the list, as the 12-lead measurements' 'validation'); 'validation' when the run
    does not say."""
    p = run_dir() / "scenarios.csv"
    if not p.is_file():
        return "validation"
    with open(p, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if current_name(r["benchmark"]) != f"{app}/{bench}":
                continue
            v = json.loads(r.get("params_json") or "{}").get("list")
            if v in PTBXL_FOLD:
                return v
            if r.get("condition") in PTBXL_FOLD:
                return r["condition"]
    return "validation"


def scored_list_of(db):
    """'validation' or 'test': the PTB-XL list the run scored for block `db` (its scenario's parameters), and
    'validation' when the run does not say (a run without the scenario)."""
    v = scenario_params(scenario_id(db)).get("list")
    return v if v in PTBXL_FOLD else "validation"


def record_values(db, method, point, lead="global"):
    """(reference, method) per record (arrays, ms) of `point` on the scored list of `db`: the record's median
    reference and method values (an interval: the record's interval), from the per-record table. Only the scored
    records enter: a record with no pair inside the matching tolerance (n_matched = 0: a miss for every score) is
    left out, so the bias and the limits of agreement of these values are those of the records the scores use (on
    PTB-XL, one value per record, they equal err_mean and err_sd of scores.csv)."""
    spec = FP_DB[db]
    sid, keep = scenario_id(db), _scored_records(db)
    ref, val = [], []
    for r in table("per_record", APP_FP, spec["bench"]):
        if (r["scenario_id"] != sid or r["method"] != method or r["fiducial"] != point or r["lead"] != lead
                or (keep is not None and r["record"] not in keep)):
            continue
        a, b = num(r["ref_median_ms"]), num(r["method_median_ms"])
        nm = num(r.get("n_matched", 1))
        if finite(a, b) and (not finite(nm) or nm > 0):
            ref.append(a)
            val.append(b)
    if not ref:
        raise NotAvailable(f"{spec['label']}: per-record values of {method} {point}")
    return np.asarray(ref), np.asarray(val)


def beat_errors(db, method, point, lead="global"):
    """(errors ms, records) of the matched pairs of `point` on the scored list of `db` (the per-beat table)."""
    spec = FP_DB[db]
    sid, keep = scenario_id(db), _scored_records(db)
    e, rec = [], []
    for r in table("per_beat", APP_FP, spec["bench"]):
        if (r["scenario_id"] != sid or r["method"] != method or r["fiducial"] != point or r["lead"] != lead
                or r["matched"] != "1" or (keep is not None and r["record"] not in keep)):
            continue
        v = num(r["error_ms"])
        if finite(v):
            e.append(v)
            rec.append(r["record"])
    if not e:
        raise NotAvailable(f"{spec['label']}: per-beat errors of {method} {point}")
    return np.asarray(e), rec


def value_pairs(app, bench, method, entry, cond=None, lead=None, prefix=False):
    """(reference, method) arrays of the values table of <app>/<bench> (measurements, ST levels): the rows of
    `method` and `entry` (prefix: every entry that starts with it), of the scenario condition `cond` and `lead`."""
    ref, val = [], []
    for r in table("values", app, bench):
        hit = r["entry"].startswith(entry) if prefix else r["entry"] == entry
        if r["method"] != method or not hit or (lead is not None and r["lead"] != lead):
            continue
        if cond is not None and not r["scenario_id"].endswith("/" + cond):
            continue
        a, b = num(r["ref_value"]), num(r["method_value"])
        if finite(a, b):
            ref.append(a)
            val.append(b)
    if not ref:
        raise NotAvailable(f"{app}/{bench}: values of {method} {entry}")
    return np.asarray(ref), np.asarray(val)


# ---------------------------------------------------------------------------------------------------------------
# The post-hoc analyses (analyses/ of the run)
ANALYSES = "analyses"
PATIENT_TABLE = "patient_bootstrap.csv"   # the patient-clustered bootstrap of archive_analyses


def analyses_dir():
    """The folder of the run's post-hoc analyses: the one computed again by the current protocol (``rescored``,
    `analyses`) when given, else the run's own analyses/ folder."""
    return RESCORED["analyses"] or run_dir() / ANALYSES


def ensure_analyses():
    """The run's analyses/ folder, written from the archive alone (archive_analyses) when the run lacks it; None
    when they cannot be written (e.g. a run without their scenarios). With the analyses computed again
    (``rescored``, `analyses`) that folder is used as it is."""
    if RESCORED["analyses"] is not None:
        return RESCORED["analyses"] if (RESCORED["analyses"] / "report.md").is_file() else None
    out = run_dir() / ANALYSES
    # (an analyses folder written before the patient-clustered bootstrap existed is written again)
    stale = not (out / "report.md").is_file() or not (out / PATIENT_TABLE).is_file()
    if stale and (run_dir() / "scenarios.csv").is_file():
        from benchmarks.ecg_fiducial_points import archive_analyses as A
        try:
            A.main(["--run", str(run_dir())])
        except SystemExit as e:
            if e.code not in (0, None):
                return None
        analyses_table.cache_clear()
    return out if (out / "report.md").is_file() else None


@functools.cache
def analyses_table(name):
    """[row] of an analyses table (calibrated, fusion_vs_methods, spread, best_vs_second; patient_bootstrap, a plain
    CSV), scenario ids under their current names; empty when absent."""
    p = analyses_dir() / f"{name}{archive.TABLE_EXT}"
    if not p.is_file():
        p = analyses_dir() / f"{name}.csv"
        if not p.is_file():
            return ()
        with open(p, newline="", encoding="utf-8") as fh:
            found = list(csv.DictReader(fh))
    else:
        found = archive.read_table(p)
    rows = []
    for r in found:
        r = dict(r)
        r["scenario_id"] = current_name(r["scenario_id"])
        rows.append(typed(r))
    return tuple(rows)


def condition_of(sid):
    return sid.rsplit("/", 1)[-1]
