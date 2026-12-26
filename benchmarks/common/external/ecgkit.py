"""The original ecg-kit 1.0 wavedet, run in MATLAB from the user's own copy of ecg-kit: an external comparison method.

Label: "wavedet, ecg-kit 1.0 (original MATLAB code)". It is a compared method, never a reference. OSET's own
wavedet (``oset.ecg.delineation.ecg_delineate_wavedet``, the package ``oset_wavedet`` in third_party/wavedet) is a
reimplementation for OSET inspired by the ecg-kit code and the authors' published papers; this module runs the
authors' code itself, so the two can be compared.

Where ecg-kit is
    ``$ECGKIT_ROOT``: the root of an ecg-kit 1.0 release (the folder that holds ``common/wavedet/wavedet_interface.m``),
    for example the PhysioNet release ``.../physionet.org/files/ecgkit/1.0`` (an example only: there is no default,
    and without the variable, or with a folder that does not hold wavedet, every call raises ``Unavailable`` with a
    message). ecg-kit is read from the user's copy, never shipped nor committed (terms: README.md).
    MATLAB: ``$MATLAB`` (the matlab executable), else ``matlab`` on the PATH, else the newest
    /Applications/MATLAB_*.app/bin/matlab. Toolboxes named by requiredFilesAndProducts for wavedet_interface:
    Signal Processing, Statistics and Machine Learning, Optimization.

The folders on the MATLAB path
    ecg-kit's wavedet writes its wavelet filter cache (``wt_filters_5 scales_<fs> Hz.mat``) into its own folder for a
    rate without a stored bank, and ecg-kit's folders hold files that shadow MATLAB's (prtools' ``kmeans.m``). So
    the files wavedet needs are copied once into ``<stage>/ecgkit-<tree hash>/`` and only that copy is put on the
    path, after ``restoredefaultpath`` (no OSET code is on the path). ``<stage>`` is ``$OSET_BENCH_EXTERNAL_CACHE``,
    else ``~/.cache/oset-benchmarks``: outside the repository, because the copy holds ecg-kit's own files (their
    headers, authors' e-mail addresses and .mat filter banks), which the repository's audit (run on the whole
    working tree, git-ignored folders included) does not allow under public/. The minimal set, found with
    ``matlab.codetools.requiredFilesAndProducts('wavedet_interface.m')`` on ecg-kit 1.0: the folder
    ``common/wavedet`` (``WAVEDET``, copied whole: its .m files and the stored filter banks) and nine files of
    ``common`` (``HELPERS``). prtools is not needed and is not copied.

The call (``ecgkit_wavedet_batch.m``)
    ``[multi, single] = wavedet_interface(sig, header, qrs, 1:nsig, cfg, [1 n], 1, [])``: every lead by the
    single-lead ``wavedet_3D`` with the given R peaks as external QRS marks (``qrs_flag`` 1), then ecg-kit's multilead
    rules ``SLR`` when at least 3 leads were delineated (otherwise ecg-kit returns the first delineated lead as
    "multilead"); ``cfg`` is ecg-kit's own default, that of ``ECGtask_ECG_delineation``
    (``setup.wavedet.QRS_detection_only = false``); every other setting is wavedet's default. This is the path OSET's
    reimplementation follows (its help: "the single-lead path of wavedet_3D.m with external QRS marks, as called by
    wavedet_interface.m"). The signal is passed in uV, as OSET's reimplementation takes it (ecg-kit's delineation task
    passes ADC units; wavedet's thresholds are relative to its wavelet transform, so the unit does not change the
    marks).

Batches
    MATLAB starts slowly (about 10 s), so ``run`` delineates many records per MATLAB start: the inputs are written as
    .mat files into a temporary folder, the driver runs on all of them, and the outputs are read back.

Cache
    The marks of each input are cached in ``$OSET_BENCH_CACHE/ecgkit-marks/`` (outside every checkout) keyed by the ecg-kit tree hash
    (``tree_hash``: the copied files, by content), the driver hash (``driver_hash``: ecgkit_wavedet_batch.m and this
    module) and the input digest (the caller's record digest, e.g. ``common.data.fingerprint``, with the R peaks and
    the preprocessing).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import glob
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
import time
from functools import lru_cache
from pathlib import Path

import numpy as np

from benchmarks.common import archive
from benchmarks.common.external.marks import POINT_OF, Unavailable

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
#: the cache root of the marks: that of the raw outputs ($OSET_BENCH_CACHE, default ~/oset-bench-cache; never in a
#: checkout), read at import as runner.CACHE is
CACHE = archive.cache_root()
#: where the copy of ecg-kit's files is made (outside the repository; module text)
STAGE_ENV = "OSET_BENCH_EXTERNAL_CACHE"
STAGE_DEFAULT = Path.home() / ".cache" / "oset-benchmarks"
DRIVER = HERE / "ecgkit_wavedet_batch.m"
ROOT_ENV = "ECGKIT_ROOT"
MATLAB_ENV = "MATLAB"
LABEL = "wavedet, ecg-kit 1.0 (original MATLAB code)"
VERSION = "1.0"
#: the ecg-kit folder copied whole (relative to the root)
WAVEDET = "common/wavedet"
#: the files of ecg-kit's common folder that wavedet_interface needs (requiredFilesAndProducts, ecg-kit 1.0)
HELPERS = ("Seconds2HMS.m", "adjust_string.m", "colvec.m", "modmax.m", "positions2matrix.m", "progress_bar.m",
           "qs_filter_design.m", "qs_wt.m", "rowvec.m")
#: ecg-kit's single-lead output fields (wavedet_interface.m, cAnnotationOutputFields) that are points
SINGLE_FIELDS = ("Pon", "P", "Poff", "QRSon", "qrs", "Q", "R", "S", "QRSoff", "Ton", "T", "Tprima", "Toff")
#: and its multilead fields (cAnnotationSLRfields)
MULTI_FIELDS = ("Pon", "P", "Poff", "QRSon", "qrs", "QRSoff", "Ton", "T", "Tprima", "Toff")
HASH_CHARS = 16                 # characters of the hashes in folder and file names
MATLAB_TIMEOUT_S = 6 * 3600     # s: the longest MATLAB batch


def root():
    """The ecg-kit root of $ECGKIT_ROOT (a Path); raises Unavailable when unset or not an ecg-kit release."""
    r = os.environ.get(ROOT_ENV, "").strip()
    if not r:
        raise Unavailable(f"ecg-kit wavedet: set {ROOT_ENV} to the root of an ecg-kit 1.0 release (the folder with "
                          f"{WAVEDET}/wavedet_interface.m), e.g. .../physionet.org/files/ecgkit/1.0")
    p = Path(r).expanduser()
    if not (p / WAVEDET / "wavedet_interface.m").is_file():
        raise Unavailable(f"ecg-kit wavedet: {ROOT_ENV}={r} does not hold {WAVEDET}/wavedet_interface.m")
    return p


def matlab():
    """The matlab executable ($MATLAB, the PATH, or the newest /Applications/MATLAB_*.app); raises Unavailable."""
    m = os.environ.get(MATLAB_ENV, "").strip() or shutil.which("matlab")
    if not m:
        apps = sorted(glob.glob("/Applications/MATLAB_R*.app/bin/matlab"))
        m = apps[-1] if apps else None
    if not m or not Path(m).exists():
        raise Unavailable(f"ecg-kit wavedet: MATLAB not found (set {MATLAB_ENV} to the matlab executable)")
    return m


def available():
    """(True, '') when ecg-kit and MATLAB are found, else (False, the reason)."""
    try:
        root()
        matlab()
        return True, ""
    except Unavailable as e:
        return False, str(e)


def source_files(r=None):
    """[(path relative to the root, absolute path)] of the ecg-kit files wavedet needs, sorted."""
    r = root() if r is None else r
    files = [(p.relative_to(r).as_posix(), p) for p in sorted((r / WAVEDET).rglob("*")) if p.is_file()]
    files += [(f"common/{h}", r / "common" / h) for h in HELPERS]
    return sorted(files)


@lru_cache(maxsize=4)
def _tree_hash(r):
    h = hashlib.sha256()
    for rel, p in source_files(Path(r)):
        h.update(rel.encode())
        h.update(p.read_bytes())
    return h.hexdigest()


def tree_hash():
    """sha256 of the ecg-kit files wavedet needs (relative path and content, file by file)."""
    return _tree_hash(str(root()))


def driver_hash():
    """sha256 of the MATLAB driver and of this module (the code that turns ecg-kit's output into marks)."""
    h = hashlib.sha256()
    for p in (DRIVER, Path(__file__).resolve(), HERE / "marks.py"):
        h.update(p.name.encode())
        h.update(p.read_bytes())
    return h.hexdigest()


def stage_dir():
    """The folder of the copies of ecg-kit ($OSET_BENCH_EXTERNAL_CACHE, else ~/.cache/oset-benchmarks)."""
    s = os.environ.get(STAGE_ENV, "").strip()
    return Path(s).expanduser() if s else STAGE_DEFAULT


def stage():
    """The folders to put on the MATLAB path: the copy of the needed ecg-kit files in
    <stage_dir>/ecgkit-<tree hash>/ (made once; wavedet may write its filter cache there)."""
    r = root()
    base = stage_dir()
    dst = base / f"ecgkit-{tree_hash()[:HASH_CHARS]}"
    done = dst / ".complete"
    if not done.exists():
        base.mkdir(parents=True, exist_ok=True)
        tmp = Path(tempfile.mkdtemp(prefix=".ecgkit-", dir=base))
        for rel, p in source_files(r):
            q = tmp / ("wavedet" if rel.startswith(WAVEDET + "/") else "helpers") / (
                rel[len(WAVEDET) + 1:] if rel.startswith(WAVEDET + "/") else Path(rel).name)
            q.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(p, q)
        (tmp / ".complete").write_text(json.dumps({"source": str(r), "tree_sha256": tree_hash()}))
        if dst.exists():
            shutil.rmtree(dst)
        tmp.replace(dst)
    return [dst / "wavedet", dst / "helpers"]


def _mstr(p):
    return "'" + str(p).replace("'", "''") + "'"


def _run_matlab(in_dir, out_dir):
    paths = stage()
    cmd = ("restoredefaultpath; " + "".join(f"addpath({_mstr(p)}); " for p in paths) +
           f"addpath({_mstr(HERE)}); ecgkit_wavedet_batch({_mstr(in_dir)}, {_mstr(out_dir)});")
    env = dict(os.environ)
    env["PATH"] = str(Path(matlab()).parent) + os.pathsep + env.get("PATH", "")
    p = subprocess.run([matlab(), "-batch", cmd], capture_output=True, text=True, env=env,
                       timeout=MATLAB_TIMEOUT_S, check=False)
    if p.returncode != 0:
        raise RuntimeError(f"MATLAB failed ({p.returncode}): {(p.stderr or p.stdout)[-2000:]}")
    return p.stdout


def _by_r(qrs, vals, r):
    """Values `vals` of ecg-kit's beats (fiducial marks `qrs`, 1-based) per given R peak `r` (0-based), None where
    ecg-kit gives no beat; a value is converted to 0-based samples."""
    pos = {int(q): i for i, q in enumerate(qrs) if np.isfinite(q)}
    out = []
    for rr in r:
        i = pos.get(int(rr) + 1)
        v = vals[i] if i is not None and i < vals.size else np.nan
        out.append(None if not np.isfinite(v) else round(v) - 1)
    return out


def _str(v):
    """A MATLAB char read by loadmat ('' arrives as an empty array)."""
    if v is None or (isinstance(v, np.ndarray) and v.size == 0):
        return ""
    return str(v)


def _parse(path, r, n_leads):
    from scipy.io import loadmat
    m = loadmat(path, squeeze_me=True, struct_as_record=False, mat_dtype=True)
    err = _str(m.get("err"))
    single = np.atleast_1d(m.get("single"))
    leads = []
    for i in range(n_leads):
        s = single[i] if i < single.size else None
        qrs = np.asarray(getattr(s, "qrs", []), float).ravel() if s is not None else np.zeros(0)
        if s is None or qrs.size == 0:
            leads.append(None)
            continue
        d = {}
        for f in SINGLE_FIELDS:
            v = np.asarray(getattr(s, f, []), float).ravel()
            d[POINT_OF.get(f, f)] = _by_r(qrs, v, r)
        leads.append(d)
    multi = m.get("multi")
    ml = None
    if multi is not None and hasattr(multi, "_fieldnames") and "qrs" in multi._fieldnames:
        qrs = np.asarray(multi.qrs, float).ravel()
        ml = {POINT_OF.get(f, f): _by_r(qrs, np.asarray(getattr(multi, f, []), float).ravel(), r)
              for f in MULTI_FIELDS if f in multi._fieldnames}
    return {"leads": leads, "multilead": ml, "multilead_mode": _str(m.get("mode")),
            "ok": [bool(v) for v in np.atleast_1d(m.get("ok", []))], "seconds": float(m.get("seconds", np.nan)),
            "error": err or None}


def input_key(digest, r, prep):
    """The cache key of one input: ecg-kit tree, driver, the caller's record digest, the R peaks, the preprocessing."""
    s = json.dumps([tree_hash(), driver_hash(), digest, hashlib.sha256(np.asarray(r, np.int64).tobytes()).hexdigest(),
                    prep], sort_keys=True, default=str)
    return hashlib.sha256(s.encode()).hexdigest()[:HASH_CHARS]


def run(jobs, use_cache=True, cache_dir=None, log=None):
    """ecg-kit wavedet on every job, one MATLAB start for all the jobs that are not cached.

    Parameters
    ----------
    jobs : list of dict
        Each with 'id' (str, unique in the call), 'x' (leads x samples, uV), 'fs' (Hz), 'r' (0-based R-peak samples,
        increasing), 'names' (lead names), 'digest' (str: the record's data digest, e.g. common.data.fingerprint,
        plus the span) and 'prep' (JSON-able: the preprocessing applied to x). 'digest' None: not cached.
    use_cache : bool
        Read and write the marks cache ($OSET_BENCH_CACHE/ecgkit-marks/).

    Returns
    -------
    dict
        {id: marks}: marks = {'r': R peaks, 'leads': [ {point: [0-based sample or None per R]} or None (a lead
        ecg-kit skipped) ], 'multilead': {point: [...]} or None, 'multilead_mode': 'SLR' or 'lead', 'ok', 'seconds',
        'error'}. The points: p_onset, p_peak, p_offset, qrs_onset, qrs_fiducial (ecg-kit's qrs), q_peak, r_peak,
        s_peak, qrs_offset, t_onset, t_peak, t_prime, t_offset.
    """
    from scipy.io import savemat
    cdir = Path(cache_dir) if cache_dir else CACHE / "ecgkit-marks"
    out, todo = {}, []
    for j in jobs:
        key = input_key(j["digest"], j["r"], j.get("prep")) if j.get("digest") else None
        path = cdir / f"{j['id']}_{key}.json" if key else None
        if use_cache and path is not None and path.exists():
            out[j["id"]] = json.loads(path.read_text())
        else:
            todo.append((j, path))
    if not todo:
        return out
    with tempfile.TemporaryDirectory(prefix="ecgkit-") as tmp:
        ind, outd = Path(tmp) / "in", Path(tmp) / "out"
        ind.mkdir()
        outd.mkdir()
        names = {}
        for k, (j, _) in enumerate(todo):
            fn = f"job{k:06d}.mat"
            names[fn] = (j, _)
            x = np.asarray(j["x"], float)
            savemat(ind / fn, {"sig": x.T, "fs": float(j["fs"]), "qrs": np.asarray(j["r"], float) + 1,
                               "names": np.array([str(s) for s in j["names"]], dtype=object)})
        t0 = time.perf_counter()
        _run_matlab(ind, outd)
        if log:
            log(f"  ecg-kit wavedet: {len(todo)} input(s), one MATLAB run in {time.perf_counter() - t0:.1f} s")
        for fn, (j, path) in names.items():
            res = _parse(outd / fn, [int(v) for v in j["r"]], np.asarray(j["x"]).shape[0])
            res["r"] = [int(v) for v in j["r"]]
            out[j["id"]] = res
            if path is not None and not res["error"]:
                path.parent.mkdir(parents=True, exist_ok=True)
                tmpf = path.with_suffix(".tmp")
                tmpf.write_text(json.dumps(res))
                tmpf.replace(path)
    return out
