"""The run archive of the OSET benchmarks: one folder per run that stores every measurement, so that any table,
figure or manuscript is produced from the stored data without repeating an experiment.

Where (never in a checkout, never in git):

* the archive root ``$OSET_BENCH_ARCHIVE`` (default ``~/oset-bench-archive``), one folder per run,
  ``<archive>/<run_id>/`` with run_id ``<UTC timestamp>_<short commit>``; a run that scores a locked test list
  (``test_set`` = "locked") is written under ``<archive>/sealed/<run_id>/`` (``sealed``);
* the working cache of the raw outputs ``$OSET_BENCH_CACHE`` (default ``~/oset-bench-cache``;
  ``common/runner.py``), keyed as before.

A run folder holds (benchmarks/PROTOCOL.md, "Stored results"; the columns of every table, their dtypes and units are
``SCHEMAS`` and are copied into manifest.json):

    manifest.json          run record (commit, dirty flag, sha256 of the configuration, software, machine, seeds,
                           times, command lines), the method-id table, the scenario table, the bootstrap record,
                           the column table and the file inventory (sha256, rows); one section per benchmark
    records.csv            one row per (database, record): lists, fs, leads, duration, reference beats, strata
    scenarios.csv          one row per scenario (benchmark, database, condition, its parameters as JSON)
    raw/<stage>/<db>/<method>/<record>[~<extra>].json.gz
                           every raw output a benchmark scored (the experiment), with a .meta.json beside it (wall
                           and CPU time, worker, failure): what ``--from-archive`` replays
    tape/<function>/<key>.json.gz
                           the result of every data read the scoring and the reports make (annotations, headers,
                           record lists, PTB-XL+ tables restricted to the records read, run record): ``taped``
    annotations/<db>/<scenario>/<record>.oset
                           one WFDB annotation file per record and scenario holding every method (``write_wfdb``)
    per_beat/, per_record/, method_points/, ref_beats/, fusion/, detections/, values/  (<benchmark>.csv.gz)
    rep_beats/<db>/<record>.npz  the representative (average) beat of the default method, uV, native fs
    results/<application>/<benchmark>/  the run's report.md, scores.csv and metadata.json
    timing.csv, failures.csv

Modes (``$OSET_BENCH_ARCHIVE_MODE``): "record" (default: a run writes its archive), "replay" (``--from-archive``:
the raw outputs and the data reads come from the archive only, the data root points at nothing, and nothing is
computed), "off" (no archive; the tests that do not test it). Every file is written to a temporary name and renamed
(``atomic``), so an interrupted run resumes (``--archive-run <run_dir>``) without duplicating a row.

Additions (``$OSET_BENCH_ADDITION``, set by ``run_all --add <name>``): new methods or benchmarks written into an
existing run without touching what it holds. The addition's manifest sections, tables and results carry
'+<name>' (``section_key``, ``bench_tag``), its reports go to additions/<name>/ of the run (``report.run_dir``), a
raw output the run already holds is kept (an identical one is not rewritten, a different one goes to
raw+<name>/), the run's tapes and records.csv values are never rewritten, new method keys get the next free ids
(``method_ids``), and manifest.json records the addition (``additions``: commit, start and end times, command line
and the sections and tables of each benchmark). A replay plays the additions after the run's own benchmarks.

Renamed applications (benchmarks.RENAMED: ecg-delineation, ecg-measurements and ecg-qrs-detection are now
ecg-fiducial-points, ecg-12lead-measurements and ecg-r-peak-detection): a run archived under the old names is read
under the new ones, never rewritten. ``replay_plan`` gives the new modules, ``archived_section`` finds a section
under its old key, ``archived_file`` a table or tape under its old name, and the compact table and the post-hoc
analyses write the scenario ids under the new names (benchmarks.current_name). An addition to such a run is written
under the new names beside the run's old ones.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import contextlib
import csv
import datetime
import functools
import gzip
import hashlib
import io
import json
import math
import os
import platform
import re
import shutil
import sys
import time
from pathlib import Path

import numpy as np

from benchmarks import current_name, legacy_name

ARCHIVE_ENV = "OSET_BENCH_ARCHIVE"
CACHE_ENV = "OSET_BENCH_CACHE"
RUN_ENV = "OSET_BENCH_RUN"              # the run folder shared by run_all, its benchmarks and their workers
MODE_ENV = "OSET_BENCH_ARCHIVE_MODE"
#: the name of an addition to an existing run (run_all --add NAME): new methods or benchmarks written beside the run's
#: own tables, never over them
ADD_ENV = "OSET_BENCH_ADDITION"
ADDITIONS = "additions"                 # the run folder's subfolder of the additions' report folders
DEFAULT_ARCHIVE = "~/oset-bench-archive"
DEFAULT_CACHE = "~/oset-bench-cache"
RECORD, REPLAY, OFF = "record", "replay", "off"
SEALED = "sealed"                       # the folder of the runs that score a locked test list
SEALED_FILE = "sealed_run.json"         # results/LATEST/ of a sealed run: its run_id and manifest checksum
NO_DATA = ".no-data"                    # the data root of a replay (a folder that does not exist)
SHORT_HASH = 7                          # characters of the commit in a run_id
KEY_CHARS = 16                          # characters of a tape key
HASH_BLOCK = 1 << 20                    # bytes read at a time when hashing a file
TABLE_EXT = ".csv.gz"                   # pyarrow is not a dependency of the suite: the tables are gzipped CSV
RAW_EXT = ".json.gz"
META_EXT = ".meta.json"
WFDB_EXT = "oset"                       # the annotator name of the archive's annotation files
WFDB_AFREQ_HZ = 10000.0                 # Hz: the time resolution of the annotation files (0.1 ms)
#: WFDB annotation fields: subtyp and num are signed chars, chan an unsigned char, aux at most 255 bytes
WFDB_SCHAR = (-128, 127)
WFDB_CHAN = (0, 255)
WFDB_AUX_BYTES = 255
GLOBAL_CHAN = 127                       # chan of the global (multilead) points; leads are 0 ... 126
METHOD_ID_REFERENCE = 0                 # subtyp of the reference points actually scored
METHOD_ID_RPEAKS = 1                    # subtyp of the input R peaks (the pipeline's, of the default method)
#: rows that are not a method's but are scored like one: (key, description)
RATERS = (("q2c", "QTDB second cardiologist (q2c), scored against the first (the inter-observer floor)"),
          ("ludb_spread", "LUDB across-lead spread of the cardiologists' marks (the across-lead floor)"))
WAVE_NUM = {"p": 0, "qrs": 1, "t": 2}   # num of the wave of a point
TIMEOUT_WORDS = ("timeout", "timed out", "TimeoutExpired")


# ---------------------------------------------------------------------------------------------------------------
# Locations and modes


def archive_root():
    """The archive root: $OSET_BENCH_ARCHIVE, or ~/oset-bench-archive."""
    return Path(os.environ.get(ARCHIVE_ENV, DEFAULT_ARCHIVE)).expanduser()


def cache_root():
    """The raw-output cache: $OSET_BENCH_CACHE, or ~/oset-bench-cache (outside every checkout)."""
    return Path(os.environ.get(CACHE_ENV, DEFAULT_CACHE)).expanduser()


def mode():
    m = os.environ.get(MODE_ENV, RECORD)
    if m not in (RECORD, REPLAY, OFF):
        raise SystemExit(f"${MODE_ENV}: {m!r} is not one of {RECORD}, {REPLAY}, {OFF}")
    return m


def replaying():
    return mode() == REPLAY


def recording():
    return mode() == RECORD and run_dir() is not None


def addition():
    """The name of the addition being written ($OSET_BENCH_ADDITION), or None: an addition's benchmark tag, manifest
    section, tables and results carry '+<name>', so the run's own tables and results are never overwritten."""
    a = os.environ.get(ADD_ENV) or None
    if a is not None and not re.fullmatch(r"[A-Za-z0-9_-]+", a):
        raise SystemExit(f"${ADD_ENV}: {a!r}: letters, digits, '_' and '-' only")
    return a


def section_key(application, benchmark):
    """The manifest section of a benchmark: '<application>/<benchmark>', '+<addition>' in an addition."""
    a = addition()
    return f"{application}/{benchmark}" + (f"+{a}" if a else "")


def archived_section(man, key):
    """The manifest section `key` ('<application>/<benchmark>') of manifest `man`, or of its old name (a run
    archived before the renaming of benchmarks.RENAMED); {} when absent."""
    secs = man.get("benchmarks", {})
    return secs.get(key) or secs.get(legacy_name(key)) or {}


def archived_file(path):
    """`path` (a table or tape of a run), or the same file under the old application name (a run archived before
    the renaming of benchmarks.RENAMED) when only that one exists."""
    path = Path(path)
    if path.exists():
        return path
    old = path.with_name(legacy_name(path.name))
    return old if old.exists() else path


def run_dir():
    """The folder of the current run ($OSET_BENCH_RUN), or None before a run starts."""
    r = os.environ.get(RUN_ENV)
    return Path(r) if r else None


class ArchiveMissing(LookupError):
    """A replay needs an item the archive does not hold (the run did not compute or read it)."""


# ---------------------------------------------------------------------------------------------------------------
# Atomic files


def atomic_bytes(path, data):
    """Write `data` (bytes) to `path` through a temporary file in the same folder, renamed when complete."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_bytes(data)
    tmp.replace(path)


def atomic_text(path, text):
    atomic_bytes(path, text.encode())


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(HASH_BLOCK), b""):
            h.update(b)
    return h.hexdigest()


def sha256_json(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()


# ---------------------------------------------------------------------------------------------------------------
# Typed JSON: numpy arrays, tuples, sets and non-finite floats survive the round trip exactly


def _enc(o):
    if isinstance(o, np.ndarray):
        return {"__nd__": o.dtype.str, "shape": list(o.shape), "v": [_enc(v) for v in o.ravel().tolist()]}
    if isinstance(o, (np.integer, np.bool_)):
        return o.item()
    if isinstance(o, np.floating):
        return _enc(float(o))
    if isinstance(o, float) and not math.isfinite(o):
        return {"__f__": repr(o)}
    if isinstance(o, tuple):
        return {"__tuple__": [_enc(v) for v in o]}
    if isinstance(o, (set, frozenset)):
        return {"__set__": sorted((_enc(v) for v in o), key=repr)}
    if isinstance(o, Path):
        return {"__path__": canonical(o)}
    if isinstance(o, dict):
        if all(isinstance(k, str) for k in o):
            return {"__dict__": [[k, _enc(v)] for k, v in o.items()]} if any(k.startswith("__") for k in o) \
                else {k: _enc(v) for k, v in o.items()}
        return {"__dict__": [[_enc(k), _enc(v)] for k, v in o.items()]}
    if isinstance(o, list):
        return [_enc(v) for v in o]
    return o


def _dec(o):
    if isinstance(o, list):
        return [_dec(v) for v in o]
    if not isinstance(o, dict):
        return o
    if "__nd__" in o:
        return np.asarray([_dec(v) for v in o["v"]], dtype=np.dtype(o["__nd__"])).reshape(o["shape"])
    if "__f__" in o:
        return float(o["__f__"])
    if "__tuple__" in o:
        return tuple(_dec(v) for v in o["__tuple__"])
    if "__set__" in o:
        return {_dec(v) for v in o["__set__"]}
    if "__path__" in o:
        return uncanonical(o["__path__"])
    if "__dict__" in o:
        return {_hashable(_dec(k)): _dec(v) for k, v in o["__dict__"]}
    return {k: _dec(v) for k, v in o.items()}


def _hashable(k):
    return tuple(_hashable(v) for v in k) if isinstance(k, list) else k


def dumps(obj):
    return json.dumps(_enc(obj), separators=(",", ":"))


def loads(text):
    return _dec(json.loads(text))


def write_gz_json(path, obj):
    atomic_bytes(path, gzip.compress(dumps(obj).encode(), mtime=0))


def read_gz_json(path):
    return loads(gzip.decompress(Path(path).read_bytes()).decode())


def canonical(p):
    """A path as stored: '$DATA/<relative>' under the data root, '$NEW/<relative>' under the repository, else as
    given; the archive never stores the absolute path of the data or of a checkout."""
    from benchmarks.common.data import NEW, data_root
    p = Path(p)
    for tag, root in (("$DATA", data_root()), ("$NEW", NEW)):
        try:
            return f"{tag}/{p.resolve().relative_to(Path(root).resolve()).as_posix()}"
        except ValueError:
            continue
    return p.as_posix()


def uncanonical(s):
    from benchmarks.common.data import NEW, data_root
    for tag, root in (("$DATA", data_root()), ("$NEW", NEW)):
        if s.startswith(tag + "/"):
            return Path(root) / s[len(tag) + 1:]
    return Path(s)


# ---------------------------------------------------------------------------------------------------------------
# The tape: the data reads of the scoring and the reports


def _tape_key(args, kwargs):
    s = dumps([list(args), kwargs])
    return hashlib.sha256(s.encode()).hexdigest()[:KEY_CHARS], s


_TAPED = set()                          # tape files written by this process
_REPLAY_TEXT = {}                       # tape files read by this process (their JSON text)


def scrub(text):
    """`text` (an error message) with the data root, the repository and the home folder written as $DATA, $NEW
    and ~ (the archive stores no absolute path of this machine)."""
    from benchmarks.common.data import NEW, data_root
    for tag, root in (("$DATA", data_root()), ("$NEW", NEW), ("~", Path.home())):
        for r in {str(root), str(Path(root).resolve())}:
            text = text.replace(r, tag)
    return text


def taped(name, per_benchmark=False):
    """Decorator: in a recording run, the result of every call is stored as tape/<name>/<key>.json.gz (key: the
    hash of the arguments, paths stored relative to the data root); in a replay the result comes from the tape
    only (ArchiveMissing when absent). Apply it to the pure data reads of the scoring and the reports.
    `per_benchmark`: one tape per benchmark of the run (the run record: commit, diff, date, environment, which may
    change between the benchmarks of one run, e.g. a resumed run)."""
    def deco(fn):
        @functools.wraps(fn)
        def wrapper(*args, **kwargs):
            m = mode()
            rd = run_dir()
            if m == OFF or rd is None:
                return fn(*args, **kwargs)
            key, text = _tape_key(args, kwargs)
            if per_benchmark:
                key = f"{_safe(bench_tag())}~{key}"
            path = rd / "tape" / name / f"{key}{RAW_EXT}"
            if m == REPLAY:
                path = archived_file(path)
                if path not in _REPLAY_TEXT:
                    if not path.exists():
                        raise ArchiveMissing(f"the archive {rd} has no tape of {name}{text[:200]}")
                    _REPLAY_TEXT[path] = gzip.decompress(path.read_bytes()).decode()
                return loads(json.loads(_REPLAY_TEXT[path])["result"])
            out = fn(*args, **kwargs)
            if path not in _TAPED and not (addition() and path.exists()):
                atomic_bytes(path, gzip.compress(json.dumps({"call": text, "result": dumps(out)}).encode(), mtime=0))
                _TAPED.add(path)
            return out
        wrapper.__wrapped_untaped__ = fn
        return wrapper
    return deco


# ---------------------------------------------------------------------------------------------------------------
# The raw outputs


def _safe(s):
    return "".join(c if c.isalnum() or c in "-_.+" else "_" for c in str(s))


def raw_path(stage, db, method, rec, extra=None, own=False):
    """The archived raw output of (stage, db, method, rec, extra): raw/ of the run; with `own`, raw+<addition>/ (an
    addition's output that differs from the run's own, so the run's file is never overwritten)."""
    rd = run_dir()
    tag = "" if extra is None else "~" + sha256_json(extra)[:8]
    a = addition() if own else None
    top = "raw" + (f"+{a}" if a else "")
    return rd / top / _safe(stage) / _safe(db) / _safe(method) / f"{_safe(rec)}{tag}{RAW_EXT}"


#: a keyed method folder: <name>_<hex key> (the key hashes the code or calibration that made the outputs)
_KEYED = re.compile(r"^(?P<name>.+)_(?P<key>[0-9a-f]{12,16})$")
#: the file (set by enter_replay, inherited by the workers) where a replay notes the keyed folders it read under the
#: run's own key
REPLAY_NOTES_ENV = "OSET_BENCH_REPLAY_NOTES"


def _run_keyed(stage, db, method):
    """In a replay, the run's own folder of a keyed method whose key (`method`, from this checkout's code) is not in
    the archive: the one folder <name>_<key> of (stage, db) with the same name, or None (none, or several: the key
    then tells outputs apart, e.g. the cross-fitting folds, and the run's cannot be chosen)."""
    m = _KEYED.match(_safe(method))
    if not (replaying() and m):
        return None
    base = run_dir() / "raw" / _safe(stage) / _safe(db)
    if not base.is_dir():
        return None
    same = [d.name for d in base.iterdir() if d.is_dir() and (k := _KEYED.match(d.name)) and k["name"] == m["name"]]
    if len(same) != 1 or same[0] == _safe(method):
        return None
    notes = os.environ.get(REPLAY_NOTES_ENV)
    if notes:
        with open(notes, "a", encoding="utf-8") as f:
            f.write(f"{stage}/{db}/{m['name']}\t{same[0].rsplit('_', 1)[1]}\t{m['key']}\n")
    return same[0]


def _raw_read_path(stage, db, method, rec, extra=None):
    """The raw output a benchmark reads: in an addition its own (raw+<addition>/) when it has one, else the run's.
    A replay reads the outputs the run stored: when the key of a keyed method (made from this checkout's code) is
    not in the archive, the run's own single folder of that method is read, and noted (replay_differences)."""
    if addition():
        p = raw_path(stage, db, method, rec, extra, own=True)
        if p.exists():
            return p
    p = raw_path(stage, db, method, rec, extra)
    if not p.exists() and (own := _run_keyed(stage, db, method)):
        return raw_path(stage, db, own, rec, extra)
    return p


def failure_kind(out):
    """'crashed', 'timed_out', 'empty_output' or None of a raw output."""
    if isinstance(out, dict) and "error" in out:
        txt = f"{out.get('error', '')} {out.get('tb', '')}"
        return "timed_out" if any(w.lower() in txt.lower() for w in TIMEOUT_WORDS) else "crashed"
    if isinstance(out, dict):
        w = out.get("windows")
        if isinstance(w, list) and not any(isinstance(x, dict) and x.get("r") for x in w):
            return "empty_output"
        if isinstance(out.get("peaks"), list) and not out["peaks"]:
            return "empty_output"
    return None


def raw_put(stage, db, method, rec, extra, out, timing):
    """Store a raw output in the run (atomic), with its .meta.json (timing, source, failure)."""
    if not recording():
        return
    p = raw_path(stage, db, method, rec, extra)
    if addition() and p.exists():
        # An addition never rewrites the run's raw output: an identical one is kept as it is (its timing too), a
        # different one is stored beside it, in raw+<addition>/.
        if dumps(read_gz_json(p)) == dumps(loads(dumps(out))):
            return
        p = raw_path(stage, db, method, rec, extra, own=True)
    write_gz_json(p, out)
    kind = failure_kind(out)
    meta = {"stage": stage, "database": db, "method": method, "record": str(rec), "extra": extra, **timing,
            "failure": kind, "message": (scrub(str(out.get("error", "")))[:500] if kind in ("crashed", "timed_out")
                                         else "")}
    atomic_text(p.with_name(p.name[:-len(RAW_EXT)] + META_EXT), json.dumps(meta, default=str))


def raw_get(stage, db, method, rec, extra=None):
    p = _raw_read_path(stage, db, method, rec, extra)
    if not p.exists():
        raise ArchiveMissing(f"the archive {run_dir()} has no raw output {stage}/{db}/{method}/{rec}")
    return read_gz_json(p)


def raw_exists(stage, db, method, rec, extra=None):
    return _raw_read_path(stage, db, method, rec, extra).exists()


def timing_context():
    """Wall and CPU clocks, the worker's process id and its thread settings (timing.csv)."""
    return {"pid": os.getpid(), "threads": threads_env()}


def threads_env():
    return ";".join(f"{k}={os.environ[k]}" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                                                      "VECLIB_MAXIMUM_THREADS") if k in os.environ) or "default"


# ---------------------------------------------------------------------------------------------------------------
# Tables


#: table -> [(column, dtype, unit, description)]; units are also in the column names (_ms, _uV, _Hz, _deg, _bpm, _s)
SCHEMAS = {
    "records": [
        ("database", "str", "", "database key (config/databases.json)"),
        ("record", "str", "", "record name (PTB-XL: ecg_id)"),
        ("lists", "str", "", "split/list memberships, ';'-separated (e.g. 'ludb/validation;ludb_crossfit/fold_2')"),
        ("fs_Hz", "float", "Hz", "sampling rate"),
        ("n_leads", "int", "", "signals in the record"),
        ("leads", "str", "", "signal names, ';'-separated"),
        ("duration_s", "float", "s", "record length"),
        ("ref_beats_n", "int", "", "reference beats of the record (the benchmark's reference beat set)"),
        ("hr_bpm", "float", "bpm", "heart rate from the reference (12SL mean RR on PTB-XL; reference beats else)"),
        ("hr_band", "str", "", "'<60', '60-100' or '>100' (config/protocol.json, strata.heart_rate_bpm)"),
        ("ref_qrs_ms", "float", "ms", "12SL global QRS duration (PTB-XL)"),
        ("wide_qrs", "bool", "", "reference QRS >= strata.wide_qrs_ms (120 ms)"),
        ("paced", "bool", "", "paced record (SCP PACE; LUDB diagnosis; MIT-BIH paced records)"),
        ("af_flutter", "bool", "", ("atrial fibrillation or flutter (SCP AFIB/AFLT; LUDB rhythm; MIT-BIH rhythm "
                                    "annotations)")),
        ("lvh", "bool", "", "left ventricular hypertrophy (SCP LVH; LUDB diagnosis)"),
        ("mitdb_group", "str", "", "MIT-BIH DS1 / DS2 (de Chazal et al. 2004)"),
        ("patient_id", "str", "", "PTB-XL de-identified patient id (patient-level bootstrap)"),
        ("scp_codes", "str", "", "PTB-XL SCP statement codes, ';'-separated (codes only)"),
        ("sl12_statements", "str", "", "PTB-XL+ 12SL statement codes, ';'-separated (codes only)"),
        ("ludb_diagnoses", "str", "", ("LUDB header diagnosis statements, ';'-separated (the database's fixed "
                                       "statement vocabulary; no age, sex or free text)")),
        ("ludb_rhythm", "str", "", "LUDB rhythm statement"),
        ("noise_wander_uV_per_s", "float", "uV/s", ("median over windows and leads of OSET sqi_ecg_12lead "
                                                    "max_baseline_slope_uv_s (baseline wander)")),
        ("noise_artifact_frac", "float", "", "median of sqi_ecg_12lead artifact_frac (high-frequency strokes)"),
        ("noise_sqi_dB", "float", "dB", "median of sqi_ecg_12lead signal_quality_index (ensemble SNR)"),
        ("noise_powerline_uV", "float", "uV", "RMS of the 50/60 Hz component (OSET mains notch residual)"),
        ("sl12_align_ms", "float", "ms", ("PTB-XL: OSET's average-beat R on the 12SL median beat's axis (from its "
                                          "first sample) at the best cross-correlation")),
        ("sl12_align_corr", "float", "", "PTB-XL: that correlation"),
        ("unig_align_ms", "float", "ms", ("PTB-XL: OSET's average-beat R on the Uni-G median beat's axis (from its "
                                          "first sample; the lag of the largest correlation)")),
        ("unig_align_corr", "float", "", "PTB-XL: that correlation"),
    ],
    "scenarios": [
        ("scenario_id", "str", "", "<application>.<benchmark>/<database>/<condition>"),
        ("benchmark", "str", "", "<application>/<benchmark>"),
        ("database", "str", "", "database key"),
        ("condition", "str", "", "e.g. lead, across, q1c, q2c, snr_6, fold_2, refit"),
        ("reference", "str", "", "the reference of the scenario (e.g. q1c, cardiologists, 12SL)"),
        ("params_json", "json", "", ("the scenario's parameters (noise type, SNR, variant, faithful, fold, "
                                     "calibration and its sha256, tolerances)")),
    ],
    "per_beat": [
        ("scenario_id", "str", "", ""), ("record", "str", "", ""),
        ("lead", "str", "", "lead name or 'global'"),
        ("ref_beat", "int", "samples", "reference beat id (its R sample; PTB-XL 0; P-wave benchmarks: the mark)"),
        ("method", "str", "", "method key (manifest methods table)"), ("method_id", "int", "", "subtyp"),
        ("fiducial", "str", "", "point or interval key"), ("stratum", "str", "", "reference beat class"),
        ("ref_ms", "float", "ms", "reference value (a point from the reference R peak; an interval)"),
        ("method_ms", "float", "ms", "method value on the same axis (NaN: none)"),
        ("error_ms", "float", "ms", "method - reference"),
        ("ref_time_ms", "float", "ms", "reference point from the record start (points only)"),
        ("method_time_ms", "float", "ms", "method point from the record start (points only)"),
        ("r_time_ms", "float", "ms", "the reference beat's R peak from the record start"),
        ("detected", "bool", "", "the method has a beat matched to the reference beat"),
        ("matched", "bool", "", "a pair within the pairing tolerance (TP)"),
        ("within_cse", "bool", "", "a pair within the CSE tolerance"),
        ("on_bound", "int", "", "1 on a search bound of the delineator, 0 not, -1 not applicable"),
        ("bound_lo_ms", "float", "ms", "start of the search window of the point (from the reference R; NaN: none)"),
        ("bound_hi_ms", "float", "ms", "end of the search window of the point"),
        ("method_beat", "int", "", "the method's beat index (record order; -1: no matched beat)"),
        ("missing_reason", "str", "", ("why a method value is missing: beat_missed, not_searched, gated, "
                                       "not_delineated, absent, not_found, crashed, timed_out, empty_output, "
                                       "beyond_tolerance "
                                       "(a pair beyond the pairing tolerance), no_reference")),
    ],
    "per_record": [
        ("scenario_id", "str", "", ""), ("record", "str", "", ""), ("lead", "str", "", ""),
        ("method", "str", "", ""), ("fiducial", "str", "", ""),
        ("n_ref", "int", "", "reference points"), ("n_found", "int", "", "method points on matched beats"),
        ("n_matched", "int", "", "pairs within the pairing tolerance"),
        ("n_within_cse", "int", "", "pairs within the CSE tolerance"),
        ("mean_err_ms", "float", "ms", "mean error of the pairs"), ("sd_err_ms", "float", "ms", "SD (ddof 1)"),
        ("median_err_ms", "float", "ms", "median error (the robust statistics' per-record input)"),
        ("mae_ms", "float", "ms", "mean absolute error"), ("sum_err_ms", "float", "ms", "sum of the errors"),
        ("sum_sq_err_ms2", "float", "ms^2", "sum of the squared errors"),
        ("ref_median_ms", "float", "ms", "median reference value (an interval: the record's reference interval)"),
        ("method_median_ms", "float", "ms", "median method value (an interval: the record's method interval)"),
    ],
    "method_points": [
        ("scenario_id", "str", "", ""), ("record", "str", "", ""), ("method", "str", "", ""),
        ("method_id", "int", "", ""), ("method_beat", "int", "", "beat index in record order"),
        ("window", "int", "", "processing window of the beat"), ("r_sample", "float", "samples", "method R peak"),
        ("dominant", "bool", "", "beat of the dominant cluster"),
        ("cluster_corr", "float", "", "correlation with its cluster template (OSET's per-beat quality)"),
        ("ref_beat", "int", "samples", ("matched reference beat (-1: unmatched, a false detection when the "
                                        "reference marks every beat)")),
        ("lead", "str", "", "lead name or 'global'"), ("fiducial", "str", "", ""),
        ("time_samples", "float", "samples", "point from the record start"),
        ("time_ms", "float", "ms", "point from the record start"),
        ("missing_reason", "str", "", ("absent, not_delineated, gated, not_searched (no lead points on a "
                                       "non-dominant beat)")),
    ],
    "ref_beats": [
        ("scenario_id", "str", "", ""), ("record", "str", "", ""), ("ref_beat", "int", "samples", ""),
        ("r_time_ms", "float", "ms", ""), ("rr_prev_ms", "float", "ms", "from the record's beat annotations"),
        ("rr_next_ms", "float", "ms", ""), ("aami_class", "str", "", "N, S, V, F, Q or other"),
        ("label", "str", "", "the reference annotator's own label (QTDB: q1c's)"),
        ("type_source", "str", "", "the source of the beat type (QTDB: atr or the annotator)"),
        ("annotator", "str", "", "q1c, q2c, ludb, atr, ..."), ("n_leads_marked", "int", "", "LUDB")],
    "fusion": [
        ("scenario_id", "str", "", ""), ("record", "str", "", ""), ("method", "str", "", ""),
        ("window", "int", "", "processing window (the fusion runs on the window's average beat)"),
        ("fiducial", "str", "", ""), ("components_json", "json", "", ("component -> raw value (ms from the aligned "
                                                                       "R of its own average beat; null: absent)")),
        ("corrected_json", "json", "ms", "component -> bias-corrected value"),
        ("present_json", "json", "", "component -> present"), ("gated_json", "json", "", "component -> gated"),
        ("weights_json", "json", "", "component -> weight used"),
        ("fused_ms", "float", "ms", "fused value (ms from the aligned R)"),
        ("predicted_sd_ms", "float", "ms", "sqrt of the fused (posterior) variance"),
        ("all_gated", "bool", "", "the outlier gate left out every component"),
        ("applied", "bool", "", "the fused point replaced ours"),
        ("order_rule", "bool", "", "fused but not applied: the order rule (or the window) kept ours"),
        ("fallback", "str", "", "the reason the record kept our points (degenerate fallback)"),
        ("failed_json", "json", "", "component -> error"), ("excluded", "str", "", "components left out")],
    "detections": [
        ("scenario_id", "str", "", ""), ("record", "str", "", ""), ("method", "str", "", "detector key"),
        ("kind", "str", "", "'reference' (one row per reference beat) or 'detection' (an unmatched detection)"),
        ("ref_sample", "float", "samples", ""), ("det_sample", "float", "samples", ""),
        ("ref_time_ms", "float", "ms", ""), ("det_time_ms", "float", "ms", ""),
        ("error_ms", "float", "ms", "detection - reference"), ("matched", "bool", "", ""),
        ("beat_class", "str", "", "AAMI class of the reference beat"),
        ("in_scored_span", "bool", "", "inside the EC57 scored span"), ("snr_dB", "float", "dB", "NSTDB"),
        ("noise", "str", "", "NSTDB noise type")],
    "values": [
        ("scenario_id", "str", "", ""), ("record", "str", "", ""), ("lead", "str", "", "lead or 'global'"),
        ("method", "str", "", ""), ("entry", "str", "", "measurement entry, ST episode, ..."),
        ("unit", "str", "", "uV, ms, deg, bpm"), ("ref_value", "float", "unit", "reference value"),
        ("method_value", "float", "unit", "method value"), ("error", "float", "unit", "method - reference"),
        ("extra_json", "json", "", "per-entry context")],
    "timing": [
        ("stage", "str", "", ""), ("database", "str", "", ""), ("record", "str", "", ""), ("method", "str", "", ""),
        ("wall_s", "float", "s", "wall time of the raw output"), ("cpu_s", "float", "s", "CPU time of its process"),
        ("source", "str", "", "computed or cache (the time of the computation that filled the cache)"),
        ("pid", "int", "", ""), ("threads", "str", "", "thread settings of the worker")],
    "failures": [
        ("stage", "str", "", ""), ("database", "str", "", ""), ("record", "str", "", ""), ("method", "str", "", ""),
        ("kind", "str", "", "crashed, timed_out or empty_output (a miss, never dropped)"),
        ("message", "str", "", "the error (truncated)")],
}


def _cell(v):
    if v is None:
        return ""
    if isinstance(v, (bool, np.bool_)):
        return "1" if v else "0"
    if isinstance(v, (float, np.floating)):
        v = float(v)
        return "" if math.isnan(v) else repr(v)
    if isinstance(v, (np.integer,)):
        return str(int(v))
    if isinstance(v, (dict, list, tuple)):
        return json.dumps(_enc(v), separators=(",", ":"), sort_keys=True)
    return str(v)


class Table:
    """A gzipped CSV of schema `name`, streamed to a temporary file and renamed on close (atomic)."""

    def __init__(self, path, name, header_lines=()):
        self.path, self.name = Path(path), name
        self.cols = [c[0] for c in SCHEMAS[name]]
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.tmp = self.path.with_name(f".{self.path.name}.{os.getpid()}.tmp")
        self._gz = gzip.open(self.tmp, "wt", newline="", compresslevel=6)  # noqa: SIM115 - closed by close()
        for ln in header_lines:
            self._gz.write(f"# {ln}\n")
        self._w = csv.writer(self._gz, lineterminator="\n")
        self._w.writerow(self.cols)
        self.rows = 0

    def add(self, **row):
        bad = set(row) - set(self.cols)
        if bad:
            raise KeyError(f"{self.name}: unknown columns {sorted(bad)}")
        self._w.writerow([_cell(row.get(c)) for c in self.cols])
        self.rows += 1

    def close(self):
        self._gz.close()
        self.tmp.replace(self.path)
        return self.rows


def read_table(path):
    """[{column: text}] of a table (comment lines skipped)."""
    with gzip.open(path, "rt", newline="") as f:
        return list(csv.DictReader(ln for ln in f if not ln.startswith("#")))


# ---------------------------------------------------------------------------------------------------------------
# The run


_STATE = {"benchmark": None, "tables": {}, "records": {}, "scenarios": {}, "boot_units": set(), "t0": None}


def new_run_id(commit):
    ts = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    return f"{ts}_{commit[:SHORT_HASH]}"


def sealed_requested():
    """True when the protocol scores a locked test list (test_set 'locked'): the run is written under sealed/."""
    from benchmarks.common import config
    return config.protocol()["test_set"] == "locked"


def reset():
    """Forget the current benchmark and its open tables (tests; a new process starts clean)."""
    _STATE.clear()
    _STATE.update(benchmark=None, tables={}, records={}, scenarios={}, boot_units=set(), t0=None)
    _TAPED.clear()
    _REPLAY_TEXT.clear()


def start_run(commit=None):
    """The run folder: $OSET_BENCH_RUN when set (run_all, a resumed run, a worker), else a new one under the archive
    root (under sealed/ when the locked test list is scored); sets $OSET_BENCH_RUN so the worker processes share it."""
    if mode() == OFF:
        return None
    rd = run_dir()
    if rd is not None:
        if replaying() and not rd.is_dir():
            raise SystemExit(f"--from-archive: {rd} is not a run folder")
        rd.mkdir(parents=True, exist_ok=True)
        return rd
    if replaying():
        raise SystemExit(f"replay without a run folder (${RUN_ENV})")
    if commit is None:
        from benchmarks.common import metadata
        commit = metadata.oset_commit()[0]
    root = archive_root() / SEALED if sealed_requested() else archive_root()
    rd = root / new_run_id(commit)
    rd.mkdir(parents=True, exist_ok=False)
    os.environ[RUN_ENV] = str(rd)
    return rd


def _caller_benchmark(depth=3):
    """(application, benchmark) of the benchmark module calling (benchmarks.ecg_<app>.<bench>.benchmark): the
    outermost one on the stack (ptbxl_unig runs ptbxl_12sl's code as its own benchmark)."""
    f = sys._getframe(depth)
    found = (None, None)
    while f is not None:
        name = f.f_globals.get("__name__", "")
        spec = f.f_globals.get("__spec__")
        if name == "__main__" and spec is not None:
            name = spec.name            # python -m benchmarks.ecg_<app>.<bench>.benchmark
        parts = name.split(".")
        if len(parts) >= 4 and parts[0] == "benchmarks" and parts[1].startswith("ecg_") and parts[3] == "benchmark":
            found = (parts[1].replace("_", "-"), parts[2])
        f = f.f_back
    return found


def begin(application=None, benchmark=None):
    """Start (or join) the run for one benchmark: its section of manifest.json (command line, times). Called by
    metadata.require_clean, which every benchmark calls first."""
    if mode() == OFF:
        return None
    if application is None:
        application, benchmark = _caller_benchmark()
    if application is None:
        return None
    if _STATE["benchmark"] == (application, benchmark):
        return run_dir()            # already begun (data.require, then metadata.require_clean)
    rd = start_run()
    key = section_key(application, benchmark)
    if replaying():
        _STATE.update(benchmark=(application, benchmark), tables={}, t0=time.time(), boot_units=set())
        sec = archived_section(manifest(rd), key)
        if sec.get("argv") is not None:
            sys.argv = list(sec["argv"])
        return rd
    add = addition()
    from benchmarks.common import metadata
    commit = metadata.oset_commit.__wrapped_untaped__()[0]
    man0 = manifest(rd) if (rd / "manifest.json").exists() else {}
    done = archived_section(man0, key).get("status") == "done"
    if not add and done and man0.get("commit") and commit and man0["commit"] != commit:
        # Another commit would overwrite a completed benchmark of the run: an addition instead (run_all --add).
        raise SystemExit(f"{key} is complete in {rd.name} (commit {man0['commit'][:SHORT_HASH]}); this checkout is "
                         f"{commit[:SHORT_HASH]}: write new methods as an addition (run_all --archive-run RUN_DIR "
                         "--add NAME --only ...), which never overwrites the run's results")
    _STATE.update(benchmark=(application, benchmark), tables={}, t0=time.time(), boot_units=set())
    sub = _STATE.pop("argv", None)
    sub = list(sys.argv[1:]) if sub is None else list(sub)
    module = f"benchmarks.{application.replace('-', '_')}.{benchmark}"
    sec = {"module": module, "benchmark_argv": sub,
           "argv": [canonical(sys.argv[0]) if sys.argv else ""] + list(sys.argv[1:]),
           "command": " ".join(["python -m", module, *sub]), "start_utc": _utc(), "status": "running"}
    if add:
        sec.update(addition=add, commit=commit)

    def upd(man):
        man.setdefault("benchmarks", {})[key] = sec
        if add:
            # The addition's record: its commit, times and commands, one entry per benchmark it wrote.
            a = man.setdefault(ADDITIONS, {}).setdefault(add, {"name": add, "benchmarks": []})
            a.update(commit=commit, last_start_utc=_utc())
            a.setdefault("first_start_utc", a["last_start_utc"])
            a["benchmarks"] = [b for b in a["benchmarks"] if b["section"] != key] + [
                {"section": key, "command": sec["command"], "start_utc": sec["start_utc"]}]
    _update_manifest(rd, upd)
    return rd


def run_seconds(seconds):
    """`seconds` (the benchmark's run time so far), or, in a replay, the archived benchmark's run time (its manifest
    section's start and end), so a regenerated report states the time of the run that made its numbers."""
    if not current()[0]:
        return seconds
    if not replaying():
        _STATE["report_seconds"] = seconds
        return seconds
    sec = archived_section(manifest(), section_key(*current()))
    return sec.get("report_seconds", seconds)


def set_argv(argv):
    """The command line of the next benchmark (run_all calls main(argv), so sys.argv is run_all's)."""
    _STATE["argv"] = list(argv)


def replay_plan(rd):
    """[(module below benchmarks, benchmark argv, addition name or None)] of the benchmarks a run completed, in
    their order (the additions after the run's own benchmarks, in the order written); the modules under their
    current names (benchmarks.current_name: a run archived before a renaming replays into the renamed code)."""
    out = []
    for sec in manifest(rd).get("benchmarks", {}).values():
        if sec.get("status") == "done" and sec.get("module"):
            out.append((current_name(sec["module"].split(".", 1)[1]), list(sec.get("benchmark_argv", [])),
                        sec.get("addition")))
    return sorted(out, key=lambda x: x[2] is not None)


def enter_replay(rd):
    """Switch this process (and the workers it starts) to a replay of run folder `rd`: raw outputs and data reads
    from the archive only, the data root pointing at nothing."""
    rd = Path(rd).expanduser().resolve()
    if not (rd / "manifest.json").exists():
        raise SystemExit(f"--from-archive: {rd} has no manifest.json")
    os.environ[MODE_ENV] = REPLAY
    os.environ[RUN_ENV] = str(rd)
    if not os.environ.get(REPLAY_NOTES_ENV):
        import tempfile
        fd, notes = tempfile.mkstemp(prefix="oset-replay-", suffix=".tsv")
        os.close(fd)
        os.environ[REPLAY_NOTES_ENV] = notes
    os.environ["OSET_DATA_ROOT"] = str(rd / NO_DATA)
    _REPLAY_TEXT.clear()
    return rd


@contextlib.contextmanager
def outside_replay():
    """Within the block the archive is neither replayed nor written (mode "off"); the mode is restored after it.
    For the benchmarks that are computed from the tables of a run folder (report.FROM_RUN) at the end of a replay:
    they are run now, by this checkout, so their run record (commit, date, environment) is this checkout's and
    has no tape in the run."""
    old = os.environ.get(MODE_ENV)
    os.environ[MODE_ENV] = OFF
    try:
        yield
    finally:
        if old is None:
            os.environ.pop(MODE_ENV, None)
        else:
            os.environ[MODE_ENV] = old


def replay_differences(rd):
    """[message] of what differs between the archived run `rd` and this checkout: the commit and the config files
    (protocol, methods, splits). A replay recomputes the scores with this checkout's scoring code on the archived
    outputs: a difference is reported, never refused."""
    from benchmarks.common import config, metadata
    man = manifest(rd)
    out = []
    h, dirty = metadata.oset_commit.__wrapped_untaped__()
    if man.get("commit") and h and man["commit"] != h:
        out.append(f"commit: archived {man['commit']}, this checkout {h}")
    if dirty:
        out.append("this checkout has uncommitted changes")
    cfg = config.CONFIG
    for name, sha in (man.get("config_sha256") or {}).items():
        f = cfg / name
        now = sha256_file(f) if f.exists() else None
        if now != sha:
            out.append(f"config/{name}: {'changed' if now else 'missing'} since the archived run")
    notes = os.environ.get(REPLAY_NOTES_ENV)
    if notes and os.path.exists(notes):
        lines = Path(notes).read_text(encoding="utf-8").splitlines()
        seen = sorted({tuple(line.split("\t")) for line in lines if line.strip()})
        for where, run_key, now_key in seen:
            out.append(f"raw/{where}: the run's outputs (key {run_key}) read; this checkout's code gives the key "
                       f"{now_key} (the code they are keyed by changed since the run)")
    return out


def current():
    """(application, benchmark) of the benchmark being run, or (None, None)."""
    return _STATE["benchmark"] or (None, None)


def bench_tag():
    """'<application>.<benchmark>' ('+<addition>' in an addition): the name of the benchmark's tables, scenarios and
    taped items."""
    app, b = current()
    a = addition()
    return (f"{app}.{b}" + (f"+{a}" if a else "")) if app else "unknown"


def _utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def table(kind, header_lines=()):
    """The open table `kind` (per_beat, per_record, method_points, ref_beats, fusion, detections, values) of the
    current benchmark, or None when not recording."""
    if not recording():
        return None
    t = _STATE["tables"].get(kind)
    if t is None:
        t = Table(run_dir() / kind / f"{bench_tag()}{TABLE_EXT}", kind, header_lines)
        _STATE["tables"][kind] = t
    return t


def scenario(benchmark_tag, db, cond, reference="", **params):
    """Register a scenario (condition `cond`) of the current benchmark; returns its id."""
    sid = f"{benchmark_tag}/{db}/{cond}"
    if recording():
        app, b = current()
        _STATE["scenarios"][sid] = {"scenario_id": sid, "benchmark": section_key(app, b), "database": db,
                                    "condition": cond, "reference": reference, "params_json": params}
    return sid


def record_info(db, rec, **fields):
    """Add fields to the records.csv row of (db, rec) (non-empty values win; lists are merged)."""
    if not recording():
        return
    r = _STATE["records"].setdefault((db, str(rec)), {"database": db, "record": str(rec)})
    for k, v in fields.items():
        if k == "lists":
            have = set(filter(None, str(r.get("lists", "")).split(";")))
            r["lists"] = ";".join(sorted(have | set(v)))
        elif v is not None and v != "" and not (isinstance(v, float) and math.isnan(v)):
            r[k] = v


def note_bootstrap(n_units):
    """Record a resampling (n_units resampled records) of the current benchmark (bootstrap record)."""
    _STATE["boot_units"].add(int(n_units))


def manifest(rd=None):
    rd = Path(rd or run_dir())
    p = rd / "manifest.json"
    return json.loads(p.read_text()) if p.exists() else {}


def _update_manifest(rd, fn):
    man = manifest(rd)
    if not man:
        man = base_manifest()
    fn(man)
    atomic_text(Path(rd) / "manifest.json", json.dumps(man, indent=1, sort_keys=False, default=str) + "\n")
    return man


def base_manifest():
    """The run-level part of manifest.json."""
    from benchmarks.common import config, metadata
    h, dirty = metadata.oset_commit()
    cfg = config.CONFIG
    files = [cfg / "protocol.json", cfg / "methods.json", *sorted((cfg / "splits").glob("*.json"))]
    p = config.protocol()
    rd = run_dir()
    return {
        "run_id": rd.name if rd else None, "sealed": bool(rd and rd.parent.name == SEALED),
        "commit": h, "dirty": bool(dirty), "diff_sha256": metadata.diff_hash() if dirty else None,
        "start_utc": _utc(), "config_sha256": {f.relative_to(cfg).as_posix(): sha256_file(f) for f in files},
        "shipped_calibrations": metadata.shipped_calibrations(),
        "software": software(), "machine": machine(),
        "test_set": p["test_set"], "ptbxl_split": p["ptbxl_split"],
        "seeds": {"bootstrap": p["bootstrap"]["seed"], "crossfit": p.get("crossfit", {}).get("seed"),
                  "lsim": 0},
        "bootstrap": bootstrap_record(),
        "data_root": "$OSET_DATA_ROOT" if "OSET_DATA_ROOT" in os.environ else "datasets/test-data",
        "databases": database_record(),
        "methods": method_table(), "columns": {k: [dict(zip(("column", "dtype", "unit", "description"), c))
                                                   for c in v] for k, v in SCHEMAS.items()},
        "wfdb": {"annotator": WFDB_EXT, "afreq_Hz": WFDB_AFREQ_HZ, "subtyp": "method id (manifest methods)",
                 "chan": f"lead index (0-based, the record's lead order); {GLOBAL_CHAN}: global points",
                 "num": WAVE_NUM, "aux": "beat index (text)", "type": "'(' onset, peak code (p, N, t), ')' end; "
                                                                   "R peaks 'N'"},
        "benchmarks": {}, "scenarios": {}, "inventory": {}}


def database_record():
    """Which copy of each database the run read: its folder under the data root and the sha256 of the database's own
    checksum list (SHA256SUMS.txt, as PhysioNet distributes it) when the folder has one, so a later analysis can tell
    whether it reads the same release. Folders that are absent are listed with None."""
    from benchmarks.common import data
    out = {}
    for db in sorted(data.DATABASES):
        d = data.db_dir(db)
        sums = d / "SHA256SUMS.txt"
        out[db] = {"folder": data.DATABASES[db][0], "present": d.is_dir(),
                   "sha256sums_sha256": sha256_file(sums) if sums.is_file() else None}
    return out


def bootstrap_record():
    from benchmarks.common import config
    b = config.protocol()["bootstrap"]
    return {"seed": b["seed"], "resamples": b["resamples"], "bit_generator": "PCG64 (numpy.random.default_rng)",
            "numpy": np.__version__, "unit": b.get("unit", "record"), "interval": b.get("interval"),
            "draw": "default_rng(seed).integers(0, n_units, (resamples, n_units)) (common/stats._weights)"}


def software():
    from importlib import metadata as im
    out = {"python": sys.version.split()[0], "numpy": np.__version__}
    for pkg in ("scipy", "matplotlib", "oset", "wfdb-x", "neurokit2"):
        try:
            out[pkg] = im.version(pkg)
        except im.PackageNotFoundError:
            out[pkg] = None
    try:
        import wfdbx
        out["wfdbx"] = getattr(wfdbx, "__version__", None) or out.get("wfdb-x")
    except ImportError:
        out["wfdbx"] = None
    if out["oset"] is None:
        out["oset"] = "source tree (python/src)"
    try:
        from benchmarks.common.external import ecgkit
        out["ecg_kit"] = getattr(ecgkit, "LABEL", None)
    except Exception:           # noqa: BLE001 - the external module is optional
        out["ecg_kit"] = None
    # MATLAB runs the ecg-kit rows only: the executable the ecg-kit wrapper launches ($MATLAB, else the one on the
    # path), by name, and ecg-kit's version when its tree is found
    try:
        from benchmarks.common.external import ecgkit
        exe = os.environ.get(ecgkit.MATLAB_ENV, "").strip() or shutil.which("matlab")
        out["matlab"] = (f"{Path(exe).name} (${ecgkit.MATLAB_ENV})" if os.environ.get(ecgkit.MATLAB_ENV, "").strip()
                         else f"{Path(exe).name} (on the path)") if exe else None
        out["ecg_kit_version"] = getattr(ecgkit, "VERSION", None)
    except Exception:           # noqa: BLE001 - the external module is optional
        out["matlab"] = None
    return out


def machine():
    from benchmarks.common import metadata
    blas = None
    try:
        cfg = np.show_config(mode="dicts")
        bl = cfg.get("Build Dependencies", {}).get("blas", {})
        blas = f"{bl.get('name')} {bl.get('version', '')}".strip()
    except Exception:           # noqa: BLE001 - older numpy: no dict mode
        blas = None
    return {"platform": platform.platform(), "machine": platform.machine(), "cpu": metadata.cpu_model(),
            "cpu_count": os.cpu_count(), "threads": threads_env(), "blas": blas}


def method_table():
    """{id: {short, full, function, parameters, trained_on}}: 0 the reference, 1 the input R peaks, then every
    delineator, external delineator, option variant and wavedet variant, the QRS detectors, the ST-level and the
    measurement methods of config/methods.json, in config order. Ids are at most 127 (a WFDB subtyp)."""
    from benchmarks.common import config
    out = {METHOD_ID_REFERENCE: {"short": "reference", "full": "the reference points actually scored",
                                 "function": None, "parameters": None, "trained_on": None},
           METHOD_ID_RPEAKS: {"short": "r_peaks", "full": "the input R peaks (the pipeline's, of the default "
                                                          "method)", "function": None, "parameters": None,
                              "trained_on": None}}
    groups = [g for g, v in config.methods().items() if isinstance(v, list)]
    nid = METHOD_ID_RPEAKS + 1
    seen = set()
    for g in groups:
        for m in config.methods()[g]:
            k = m.get("key")
            if not k or k in seen:
                continue
            seen.add(k)
            out[nid] = {"short": k, "full": m.get("label"), "group": g, "function": m.get("function"),
                        "parameters": {kk: m[kk] for kk in ("kwargs", "params", "preprocess", "external")
                                       if kk in m}, "trained_on": m.get("training") or m.get("training_split")}
            nid += 1
    # The human raters and floors scored like a method (the inter-observer and across-lead floors).
    for k, full in RATERS:
        if k not in seen:
            out[nid] = {"short": k, "full": full, "group": "raters", "function": None, "parameters": None,
                        "trained_on": None}
            nid += 1
    if max(out) > WFDB_SCHAR[1]:
        raise OverflowError(f"{max(out)} method ids: a WFDB subtyp holds at most {WFDB_SCHAR[1]}")
    return out


@functools.lru_cache(maxsize=1)
def _config_method_ids():
    return {v["short"]: k for k, v in method_table().items()}


def method_ids():
    """{method key: id}: the ids of the run's manifest when the run has one (an addition keeps the ids the run
    used, its new methods taking the next free ids, written to the manifest's method table), else those of
    config/methods.json in order."""
    cfg = _config_method_ids()
    rd = run_dir()
    if rd is None or not (rd / "manifest.json").exists() or mode() == OFF:
        return cfg
    tab = manifest(rd).get("methods") or {}
    ids = {v["short"]: int(k) for k, v in tab.items()}
    new = [m for m in cfg if m not in ids]
    if new and recording():
        full = method_table()
        nxt = max(ids.values(), default=METHOD_ID_RPEAKS) + 1
        add = {}
        for m in new:
            add[str(nxt)] = dict(full[cfg[m]], added_by=addition())
            ids[m] = nxt
            nxt += 1
        if nxt - 1 > WFDB_SCHAR[1]:
            raise OverflowError(f"{nxt - 1} method ids: a WFDB subtyp holds at most {WFDB_SCHAR[1]}")
        _update_manifest(rd, lambda man: man.setdefault("methods", {}).update(add))
    return {**cfg, **ids} if not recording() else ids


def method_id(m):
    """The id of method key `m` in the manifest's method table; a key registered at run time with a suffix (e.g. a
    crossfit or refit row, "<key>_<calibration sha>") takes the id of its longest known prefix. KeyError for a key
    without an id (register it in config/methods.json, or through ``method_ids``, before it is written)."""
    ids = method_ids()
    if m in ids:
        return ids[m]
    # a key registered with a suffix (e.g. "<crossfit key>_<calibration sha>"): the longest known prefix
    pre = sorted((k for k in ids if str(m).startswith(k + "_")), key=len)
    if pre:
        return ids[pre[-1]]
    raise KeyError(f"method {m!r} has no id in the manifest's method table")


# ---------------------------------------------------------------------------------------------------------------
# The end of a benchmark


def finish(folder, scores_rows):
    """Close the benchmark's tables, write records.csv, scenarios.csv, timing.csv, failures.csv, copy the run's
    results into the archive, write the compact per-record table into `folder` (results/LATEST) and freeze the
    benchmark's section of manifest.json. Returns {run_id, section_sha256} (None when not recording)."""
    if replaying() and current()[0]:
        # A replay rewrites results/LATEST from the archive: the compact table of the archived run.
        man, app_b = manifest(), section_key(*current())
        sec = archived_section(man, app_b)
        if not man.get("sealed") and sec.get("section_sha256"):
            compact(run_dir(), Path(folder), man["run_id"], sec["section_sha256"])
        _STATE["benchmark"] = None
        return None
    if not recording():
        return None
    rd = run_dir()
    app, b = current()
    counts = {k: t.close() for k, t in _STATE["tables"].items()}
    _merge_csv(rd / "records.csv", "records", _STATE["records"], ("database", "record"))
    _merge_csv(rd / "scenarios.csv", "scenarios", _STATE["scenarios"], ("scenario_id",))
    scan_raw(rd)
    key = section_key(app, b)
    dst = rd / "results" / app / key.split("/", 1)[1]
    dst.mkdir(parents=True, exist_ok=True)
    for f in ("report.md", "scores.csv", "metadata.json"):
        if (Path(folder) / f).exists():
            atomic_bytes(dst / f, (Path(folder) / f).read_bytes())
    files = {k: f"{k}/{bench_tag()}{TABLE_EXT}" for k in counts}
    section = {"status": "done", "end_utc": _utc(), "report_seconds": _STATE.pop("report_seconds", None),
               "tables": files, "rows": counts,
               "scenarios": sorted(s for s in _STATE["scenarios"] if s.startswith(bench_tag() + "/")),
               "bootstrap_units": sorted(_STATE["boot_units"]),
               "results": {f: sha256_file(dst / f) for f in ("scores.csv", "metadata.json") if (dst / f).exists()}}
    if run_dir().parent.name == SEALED:
        section["bootstrap_indices"] = write_bootstrap_indices(rd, sorted(_STATE["boot_units"]))

    def upd(man):
        sec = man.setdefault("benchmarks", {}).setdefault(key, {})
        sec.update(section)
        sec["section_sha256"] = sha256_json({k: v for k, v in sec.items() if k != "section_sha256"})
        if sec.get("addition"):
            a = man.setdefault(ADDITIONS, {}).setdefault(sec["addition"], {"name": sec["addition"], "benchmarks": []})
            a["end_utc"] = section["end_utc"]
            for e in a["benchmarks"]:
                if e["section"] == key:
                    e.update(end_utc=section["end_utc"], tables=files, section_sha256=sec["section_sha256"])
        man["scenarios"].update({k: v for k, v in _STATE["scenarios"].items()})
        if not sec.get("addition"):
            man["end_utc"] = _utc()
        man["inventory"] = inventory(rd)
    man = _update_manifest(rd, upd)
    sec = man["benchmarks"][key]
    if man.get("sealed"):
        # A sealed run (a locked test list): the whole results folder goes to the archive, and the repository gets
        # only the checksum of its manifest (no score of the locked list is left in the checkout).
        folder = Path(folder)
        for f in sorted(folder.rglob("*")):
            if f.is_file():
                atomic_bytes(dst / f.relative_to(folder), f.read_bytes())
        for f in list(folder.iterdir()):
            if f.is_dir():
                shutil.rmtree(f)
            else:
                f.unlink()
        atomic_text(Path(folder) / SEALED_FILE, json.dumps({
            "run_id": man["run_id"], "archive": f"$OSET_BENCH_ARCHIVE/{SEALED}/{man['run_id']}",
            "manifest_section_sha256": sec["section_sha256"],
            "manifest_sha256": sha256_file(rd / "manifest.json")}, indent=1) + "\n")
    else:
        compact(rd, Path(folder), man["run_id"], sec["section_sha256"])
    _STATE["benchmark"] = None
    return {"run_id": man["run_id"], "section_sha256": sec["section_sha256"]}


def write_bootstrap_indices(rd, units, name="bootstrap_indices.npz"):
    """Sealed run: the resample index arrays of every resampled-unit count n (B x n, int16 or int32; array
    ``n<count>``) as `name` in folder `rd` (bootstrap_indices.npz, the records of the suite's bootstrap; the
    patients of the clustered one in analyses/); returns its file name and sha256."""
    from benchmarks.common import config, stats
    b = config.protocol()["bootstrap"]
    arr = {}
    for n in units:
        idx = stats.resample_indices(n, b["resamples"], b["seed"])
        arr[f"n{n}"] = idx.astype(np.int16 if n <= np.iinfo(np.int16).max else np.int32)
    p = Path(rd) / name
    buf = io.BytesIO()
    np.savez_compressed(buf, **arr)
    atomic_bytes(p, buf.getvalue())
    return {"file": p.name, "sha256": sha256_file(p), "units": units}


def _merge_csv(path, name, rows, key):
    old = {}
    if path.exists():
        with open(path, newline="") as f:
            for r in csv.DictReader(f):
                old[tuple(r[k] for k in key)] = r
    for r in rows.values():
        k = tuple(str(r[c]) for c in key)
        cur = old.get(k, {})
        merged = dict(cur)
        for c, v in r.items():
            cv = _cell(v)
            if c == "lists" and cur.get("lists"):
                cv = ";".join(sorted(set(cur["lists"].split(";")) | set(cv.split(";")) - {""}))
            # An addition fills only the cells the run left empty (the run's own values are never changed).
            if cv != "" and not (addition() and cur.get(c) not in (None, "") and c != "lists"):
                merged[c] = cv
        old[k] = merged
    cols = [c[0] for c in SCHEMAS[name]]
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=cols, lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    for k in sorted(old):
        w.writerow({c: old[k].get(c, "") for c in cols})
    atomic_text(path, buf.getvalue())


def scan_raw(rd):
    """timing.csv and failures.csv from the .meta.json files of raw/ (every raw output of the run)."""
    rows = []
    # raw/ and the raw+<addition>/ folders of the additions' outputs that differ from the run's
    for p in sorted(p for d in sorted(rd.glob("raw*")) if d.is_dir() for p in d.rglob(f"*{META_EXT}")):
        try:
            rows.append(json.loads(p.read_text()))
        except (OSError, json.JSONDecodeError):
            continue
    for name, keep in (("timing", lambda r: True), ("failures", lambda r: r.get("failure"))):
        cols = [c[0] for c in SCHEMAS[name]]
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            if keep(r):
                r = dict(r, kind=r.get("failure"))
                w.writerow([_cell(r.get(c)) for c in cols])
        atomic_text(rd / f"{name}.csv", buf.getvalue())


def inventory(rd):
    """{relative path: {sha256, bytes, rows}} of the run's files (raw/ and tape/ as counts and bytes)."""
    out = {}
    rd = Path(rd)
    for p in sorted(rd.rglob("*")):
        if not p.is_file() or p.name.startswith(".") or p.name == "manifest.json":
            continue
        rel = p.relative_to(rd).as_posix()
        top = rel.split("/")[0]
        if top in ("raw", "tape", "annotations", "rep_beats") or top.startswith("raw+"):
            d = out.setdefault(f"{top}/", {"files": 0, "bytes": 0})
            d["files"] += 1
            d["bytes"] += p.stat().st_size
            continue
        e = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
        if rel.endswith(TABLE_EXT):
            with gzip.open(p, "rt") as f:
                e["rows"] = max(0, sum(1 for ln in f if not ln.startswith("#")) - 1)
        elif rel.endswith(".csv"):
            with open(p) as f:
                e["rows"] = max(0, sum(1 for _ in f) - 1)
        out[rel] = e
    return out


#: the columns of the compact per-record table kept in the repository (results/LATEST/per_record.csv.gz)
COMPACT_COLUMNS = ("scenario_id", "record", "lead", "method", "fiducial", "n_ref", "n_found", "n_matched",
                   "n_within_cse", "median_err_ms", "mae_ms", "ref_median_ms", "method_median_ms")
COMPACT_DECIMALS = 2                    # ms: the compact table's rounding (0.01 ms; the archive keeps every digit)
#: scenario conditions left out of a benchmark's compact table (kept in the archive): the options benchmark's
#: lead-by-lead table (25 variants x 12 leads), which would make its compact table some 15 MB
COMPACT_SKIP = {"ecg-fiducial-points.options": ("lead",)}


def compact(rd, folder, run_id, section_sha):
    """results/LATEST/per_record.csv.gz: the per-record table of the benchmark (less COMPACT_SKIP), its main
    columns rounded to 0.01 ms, with a header naming the run and the sha256 of the benchmark's manifest section."""
    src = archived_file(rd / "per_record" / f"{bench_tag()}{TABLE_EXT}")
    if not src.exists():
        return None
    out = folder / "per_record.csv.gz"
    buf = io.StringIO()
    buf.write(f"# run_id={run_id}\n# manifest_section_sha256={section_sha}\n"
              f"# archive=$OSET_BENCH_ARCHIVE/{run_id} (per-beat data, annotations and raw outputs)\n")
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(COMPACT_COLUMNS)
    skip = {f"{bench_tag()}/{c}" for c in COMPACT_SKIP.get(bench_tag().split("+")[0], ())}
    for r in read_table(src):
        r["scenario_id"] = current_name(r["scenario_id"])
        if skip and r["scenario_id"].split("/", 1)[0] + "/" + r["scenario_id"].rsplit("/", 1)[-1] in skip:
            continue
        cells = []
        for c in COMPACT_COLUMNS:
            v = r.get(c, "")
            if c.endswith("_ms") and v not in ("", None):
                v = f"{float(v):.{COMPACT_DECIMALS}f}"
            cells.append(v)
        w.writerow(cells)
    atomic_bytes(out, gzip.compress(buf.getvalue().encode(), mtime=0))
    return out


# ---------------------------------------------------------------------------------------------------------------
# WFDB annotation files


def check_wfdb_fields(subtyp, chan, num, aux):
    """Raise OverflowError when a field does not fit its WFDB byte (subtyp, num: -128..127; chan: 0..255; aux: at
    most 255 bytes); the writer would wrap it silently."""
    for name, v, (lo, hi) in (("subtyp", subtyp, WFDB_SCHAR), ("num", num, WFDB_SCHAR), ("chan", chan, WFDB_CHAN)):
        a = np.asarray(v)
        if a.size and (a.min() < lo or a.max() > hi):
            raise OverflowError(f"WFDB {name}: values outside {lo}..{hi}")
    for t in aux:
        if t is not None and len(str(t).encode()) > WFDB_AUX_BYTES:
            raise OverflowError(f"WFDB aux: {t[:20]!r}... is longer than {WFDB_AUX_BYTES} bytes")


def write_wfdb(path, events, fs):
    """Write the WFDB annotation file `path`.oset (wfdbx.write_annotations) of `events` [(time in samples (float),
    symbol, subtyp, chan, num, aux)] of a record sampled at `fs` Hz, the times in ticks of WFDB_AFREQ_HZ (setafreq;
    0.1 ms). Returns the number of annotations."""
    import wfdbx
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    ev = sorted(events, key=lambda e: (e[0], e[2], e[3], e[4]))
    ticks = [round(e[0] * WFDB_AFREQ_HZ / fs) for e in ev]
    sub, chan, num, aux = ([e[i] for e in ev] for i in (2, 3, 4, 5))
    check_wfdb_fields(sub, chan, num, aux)
    tmp_name = f".{path.name}.{os.getpid()}"
    wfdbx.wfdbquiet()           # (no header beside the file: the library's notice is not an error)
    try:
        wfdbx.write_annotations(tmp_name, WFDB_EXT, ticks, symbols=[e[1] for e in ev], subtypes=sub, chans=chan,
                                nums=num, aux=aux, fs=WFDB_AFREQ_HZ, sort=False, dir=str(path.parent))
    finally:
        wfdbx.wfdbverbose()
    (path.parent / f"{tmp_name}.{WFDB_EXT}").replace(path.with_name(f"{path.name}.{WFDB_EXT}"))
    return len(ev)


def read_wfdb(path, fs):
    """[(time in samples of the record at fs, symbol, subtyp, chan, num, aux)] of an archive annotation file."""
    import wfdbx
    wfdbx.wfdbquiet()
    try:
        a = wfdbx.read_annotations(str(path), WFDB_EXT, fs=WFDB_AFREQ_HZ)
    finally:
        wfdbx.wfdbverbose()
    return [(float(t) * fs / WFDB_AFREQ_HZ, s, int(st), int(c), int(n), x)
            for t, s, st, c, n, x in zip(a.samples, a.symbols, a.subtypes, a.chans, a.nums, a.aux)]
