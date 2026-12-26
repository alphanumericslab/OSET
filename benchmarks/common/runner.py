"""Parallel execution and the delineation cache of the OSET benchmarks.

Records are processed in worker processes (``multiprocessing``, spawn); each task is (function, item, args).

The expensive step, a method's raw output on one record (its delineations or detections, in record samples), is
cached per (stage, database, method, record) in $OSET_BENCH_CACHE (default ~/oset-bench-cache,
outside every checkout; ``archive.cache_root``), keyed by the content of the code
that computes it (the files of the imported oset package and ``RAW_CODE``; of config/methods.json only the fields
that define a call, ``CALL_FIELDS``, so a new label keeps the cache), the protocol parameters it depends on
(``RAW_PROTOCOL_KEYS``) and the record's data files (``data.fingerprint``: headers and annotations by content,
signals by size and time) and, for an external method, the version of the tool that computes it
(``external_salt``: the installed neurokit2 version, the content hash of the ecg-kit tree, the PTB-XL+ files of
ECGDeli), so the outputs of another version of a tool are never reused under the new version's name. The scoring (references, matching, statistics), the reports and the figures are
recomputed from the cache on every run, so a change of the protocol re-scores without delineating
again, and a killed run resumes where it stopped.

Every raw output a run uses is also stored in the run's archive (``archive.raw_put``: raw/ of the run folder, with
its wall and CPU time), and a replay (``--from-archive``) reads it from there and computes nothing
(``archive.raw_get``); the cache is only a working store. An addition (``run_all --add``) reads every raw output the
run already holds from the run's archive (computed by the run's commit) and computes only the others.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import hashlib
import json
import multiprocessing as mp
import os
import sys
import time
from functools import cache, lru_cache
from pathlib import Path

from benchmarks import legacy_name
from benchmarks.common import archive, config, data

BENCH = Path(__file__).resolve().parents[1]
#: the cache root (archive.cache_root(), read at import: $OSET_BENCH_CACHE)
CACHE = archive.cache_root()
#: the modules whose code computes the cached raw outputs (relative to benchmarks/), besides the OSET sources
RAW_CODE = ("common/data.py", "common/windows.py", "ecg-fiducial-points/methods.py", "ecg-fiducial-points/raw.py",
            "ecg-r-peak-detection/detectors.py", "common/external/records.py", "common/external/marks.py",
            "common/external/ecgkit.py", "common/external/neurokit.py", "common/external/neurokit_peaks.py",
            "common/external/ecgkit_wavedet_batch.m")
#: the fields of a config/methods.json entry that define the call (its label and notes do not change the output)
CALL_FIELDS = ("key", "function", "points_by", "kwargs", "params", "preprocess", "lead", "databases",
               "requires_param", "baseline_removal", "random_state", "calibration", "external", "r_source")
#: the protocol parameters the raw outputs depend on (the scoring parameters are applied after the cache)
RAW_PROTOCOL_KEYS = ("window_s", "window_overlap_s")
#: the groups of config/methods.json whose stages key their own caches (``cached(..., code=...)`` with the section's
#: code and call fields): they are left out of code_digest, so a change to them does not invalidate the delineation
#: caches of the other benchmarks (the ST-level and measurement sections)
OWN_KEY_GROUPS = ("st_level_methods", "measurement_methods")
KEY_CHARS = 16                  # characters of the cache key's hash
DEFAULT_WORKERS = max(1, (os.cpu_count() or 2) - 1)


def _call(task):
    fn, item, args = task
    return fn(item, *args)


def pmap(fn, items, args=(), workers=DEFAULT_WORKERS, label=""):
    """[fn(item, *args) for item in items], in `workers` processes (1: in this process); order kept."""
    items = list(items)
    t0 = time.perf_counter()
    tasks = [(fn, it, tuple(args)) for it in items]
    if workers <= 1 or len(items) <= 1:
        out = [_call(t) for t in tasks]
    else:
        with mp.get_context("spawn").Pool(min(workers, len(items))) as pool:
            out = pool.map(_call, tasks, chunksize=1)
    if label:
        print(f"  {label}: {len(items)} items in {time.perf_counter() - t0:.1f} s", file=sys.stderr, flush=True)
    return out


@lru_cache(maxsize=1)
def _legacy_bytes(b):
    """The bytes of a text file with the renamed applications under their old names (benchmarks.legacy_name);
    a file that is not UTF-8 text unchanged."""
    try:
        return legacy_name(b.decode("utf-8")).encode("utf-8")
    except UnicodeDecodeError:
        return b


def code_digest():
    """sha256 of the imported oset package's files and of the RAW_CODE files, file by file in sorted order. The
    package is the one Python imports (not the tree's python/src), so a cache entry names the code that made it
    even when another oset is on the path. Paths and texts are hashed with the renamed application folders under
    their old names (benchmarks.legacy_name), so the renaming alone keeps the cache."""
    import oset
    h = hashlib.sha256()
    pkg = Path(oset.__file__).resolve().parent
    files = [(p, p.relative_to(pkg.parent)) for p in sorted(pkg.rglob("*"))
             if p.is_file() and "__pycache__" not in p.parts]
    files += [(BENCH / f, Path("benchmarks") / f) for f in RAW_CODE]
    for p, rel in files:
        h.update(legacy_name(rel.as_posix()).encode())
        h.update(_legacy_bytes(p.read_bytes()))
    calls = {g: [{k: m[k] for k in CALL_FIELDS if k in m} for m in v]
             for g, v in config.methods().items() if isinstance(v, list) and g not in OWN_KEY_GROUPS}
    h.update(legacy_name(json.dumps(calls, sort_keys=True)).encode())
    prot = config.protocol()
    h.update(json.dumps({k: prot[k] for k in RAW_PROTOCOL_KEYS}, sort_keys=True).encode())
    return h.hexdigest()


def cache_key(*parts):
    """A short hash of the code that computes the raw outputs (code_digest) and `parts` (JSON-serializable)."""
    s = json.dumps([code_digest(), *parts], sort_keys=True, default=str)
    return hashlib.sha256(s.encode()).hexdigest()[:KEY_CHARS]


@cache
def own_digest(code):
    """sha256 of the files `code` (paths relative to benchmarks/, sorted as given) and of the call fields of the
    OWN_KEY_GROUPS of config/methods.json: the part of a section-owned stage's key that its own code makes."""
    h = hashlib.sha256()
    for f in code:
        h.update(legacy_name(f).encode())
        h.update(_legacy_bytes((BENCH / f).read_bytes()))
    calls = {g: [{k: m[k] for k in CALL_FIELDS + ("delineator", "reading") if k in m} for m in config.methods()[g]]
             for g in OWN_KEY_GROUPS if g in config.methods()}
    h.update(legacy_name(json.dumps(calls, sort_keys=True)).encode())
    return h.hexdigest()


@cache
def calibration_salt(method):
    """sha256 of the benchmark-only calibration file a method reads (a config/methods.json entry whose
    "calibration" lies under benchmarks/, e.g. bayes_unig; "missing" before it is written), else None: such a
    method's raw outputs are keyed by its calibration's content, which code_digest does not cover."""
    for v in config.methods().values():
        for m in v if isinstance(v, list) else ():
            if m.get("key") == method and str(m.get("calibration", "")).startswith("benchmarks/"):
                p = data.NEW / m["calibration"]
                return hashlib.sha256(_legacy_bytes(p.read_bytes())).hexdigest() if p.is_file() else "missing"
    return None


@cache
def external_tool(method):
    """The external tool behind method key `method` ("neurokit2", "ecgkit" or "ecgdeli"), else None: a method with
    "external": true in config/methods.json, named by its key."""
    ext = any(m.get("key") == method and m.get("external")
              for v in config.methods().values() if isinstance(v, list) for m in v)
    if not ext:
        return None
    return next((t for pre, t in (("neurokit", "neurokit2"), ("ecgkit", "ecgkit"), ("ecgdeli", "ecgdeli"))
                 if str(method).startswith(pre)), "external")


def external_version(tool):
    """The version of an external tool as a string: the installed neurokit2 version, the sha256 of the ecg-kit tree
    under $ECGKIT_ROOT, the version and checksum of the PTB-XL+ ECGDeli files. Raises when the tool cannot be found."""
    if tool == "neurokit2":
        from benchmarks.common.external import neurokit
        return f"neurokit2=={neurokit.version()}"
    if tool == "ecgkit":
        from benchmarks.common.external import ecgkit
        return f"ecgkit:{ecgkit.tree_hash()}"
    if tool == "ecgdeli":
        from benchmarks.common.external import ecgdeli
        return "ecgdeli:" + json.dumps(ecgdeli.provenance(), sort_keys=True)
    return str(tool)


@cache
def external_salt(method):
    """The part of an external method's cache key that names the tool version (``external_version`` of its tool;
    "unavailable" when the tool is not found, e.g. in a replay, which computes nothing), else None for an OSET
    method, whose key is unchanged. Without it the outputs of an older neurokit2 or of another ecg-kit tree would
    be reused, and reported under the version now installed."""
    tool = external_tool(method)
    if tool is None:
        return None
    try:
        return external_version(tool)
    except Exception:           # noqa: BLE001 - a missing tool has no version; nothing is computed with it
        return "unavailable"


def cache_path(stage, db, method, rec, code=(), extra=None):
    """The cache file of (stage, database, method, record): <cache>/<stage>/<db>/<method>/<rec>_<key>.json
    (<cache>: $OSET_BENCH_CACHE, outside every checkout). `code` (files relative to benchmarks/) and `extra`
    (JSON-serializable parameters) join the key of a section-owned stage (own_digest), the calibration file of a
    method that reads one (calibration_salt) and the tool version of an external method (external_salt) join it
    too; the keys of the other stages and methods are unchanged."""
    # The key covers the code, the raw protocol parameters and the record's data files (item 134 of review 8538c64).
    parts = [stage, db, method, rec, data.fingerprint(db, rec)]
    if code or extra is not None:
        parts += [own_digest(tuple(code)), extra]
    salt = calibration_salt(method)
    if salt is not None:
        parts.append(salt)
    ext = external_salt(method)
    if ext is not None:
        parts.append({"external": ext})
    return CACHE / stage / db / method / f"{rec}_{cache_key(*parts)}.json"


def is_cached(stage, db, method, rec, code=(), extra=None):
    """True when the raw output of (stage, database, method, record) is in the cache (in a replay: in the
    archive)."""
    if archive.replaying() or (archive.addition() and archive.raw_exists(stage, db, method, rec, extra)):
        return archive.raw_exists(stage, db, method, rec, extra)
    return cache_path(stage, db, method, rec, code, extra).exists()


TIMING_SUFFIX = ".timing.json"   # the wall and CPU time of a cached output, beside it


def cached(stage, db, method, rec, compute, use_cache=True, code=(), extra=None):
    """compute() (a JSON-serializable raw output) cached as <cache>/<stage>/<db>/<method>/<rec>_<key>.json; a
    failed computation (a dict with 'error') is not cached. `code` and `extra`: see cache_path. The output is stored
    in the run's archive with its wall and CPU time (archive.raw_put); in a replay it is read from the archive and
    nothing is computed."""
    if archive.replaying():
        return archive.raw_get(stage, db, method, rec, extra)
    if archive.addition() and archive.recording() and archive.raw_exists(stage, db, method, rec, extra):
        # An addition scores the run's own raw outputs (those of the run's commit), never recomputed: only the new
        # methods and records are computed.
        return archive.raw_get(stage, db, method, rec, extra)
    path = cache_path(stage, db, method, rec, code, extra)
    tpath = path.with_name(path.name[:-len(".json")] + TIMING_SUFFIX)
    if use_cache and path.exists():
        out = json.loads(path.read_text())
        t = json.loads(tpath.read_text()) if tpath.exists() else {"wall_s": None, "cpu_s": None}
        archive.raw_put(stage, db, method, rec, extra, out, dict(t, source="cache", **archive.timing_context()))
        return out
    w0, c0 = time.perf_counter(), time.process_time()
    out = compute()
    t = {"wall_s": time.perf_counter() - w0, "cpu_s": time.process_time() - c0}
    if not (isinstance(out, dict) and "error" in out):
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(out))
        tmp.replace(path)
        archive.atomic_text(tpath, json.dumps(t))
    archive.raw_put(stage, db, method, rec, extra, out, dict(t, source="computed", **archive.timing_context()))
    return out
