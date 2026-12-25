"""The external delineators on the records of the delineation benchmarks: their raw outputs, in the layout the
benchmarks score (``marks.raw_output`` and ``marks.wavedet_martinez_output``).

Methods (``METHODS``; compared methods, never references):

    key                      label
    ecgkit_wavedet           wavedet, ecg-kit 1.0 (original MATLAB code)                   (ecgkit.py)
    ecgkit_wavedet_baseline  wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed
    neurokit_dwt             NeuroKit2 0.3.0 ecg_delineate, dwt                            (neurokit.py)
    neurokit_cwt             NeuroKit2 0.3.0 ecg_delineate, cwt
    neurokit_peak            NeuroKit2 0.3.0 ecg_delineate, peak

The R peaks are given to every method, so QRS detection is not part of the comparison. ``r_source``:

* "pipeline" (default of the 12-lead benchmarks): the R peaks and dominant flags of ecg_delineate_12lead (the
  model "ecg_delineate_12lead R peaks (OSET)" of config/methods.json, fiducial_source "average"; its R peaks do not
  depend on fiducial_source), window by window as ``delineation/raw.record`` runs it, each window's beats in its
  core: the R peaks OSET's own wavedet and LSIM are given in those benchmarks;
* "reference": the database's annotated beats (QTDB: the atr beat labels, else man, as ``raw.qtdb_wavedet``; LUDB:
  the QRS marks of the 12 leads grouped by overlap, each group's median QRS peak, as ``scoring.ludb_reference``
  names its beats; other databases: atr).

Preprocessing: ecg-kit's wavedet reads the signal as recorded (ecg-kit's own delineation task applies no filter;
``ecgkit_wavedet_baseline`` removes the median baseline first, two median filters of 200 then 600 ms, as the
"faithful" variant of the wavedet_martinez benchmark); NeuroKit2 cleans each lead with ``nk.ecg_clean`` (its
documented usage, neurokit.py).

Entry points with the signature the benchmarks use for ``framework.raw_outputs`` (``fn(item, method, *extra)``):
``ludb_record``, ``qtdb_record``, ``whole_record``, ``ptbxl_record``, ``nstdb_record`` (the 10 s windows of the
noise stress test, each delineated alone as raw.nstdb_record does, with the pipeline's R peaks of that window) and
``qtdb_wavedet``. ecg-kit runs in MATLAB, so call ``prefetch`` (``prefetch_nstdb``, ``prefetch_qtdb_wavedet``: one
MATLAB start per batch of records, the pipeline's R peaks computed first in parallel) before them; a record that is
not prefetched starts MATLAB for itself.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import time
import traceback

import numpy as np

from benchmarks.common.external import ecgkit, neurokit
from benchmarks.common.external.marks import Unavailable, raw_output, wavedet_martinez_output

#: key -> (label, kind, option): kind "ecgkit" (option: the preprocessing) or "neurokit" (option: its method)
METHODS = {
    "ecgkit_wavedet": (ecgkit.LABEL, "ecgkit", None),
    "ecgkit_wavedet_baseline": (ecgkit.LABEL + ", median baseline removed", "ecgkit", "median_200_600"),
    "neurokit_dwt": (neurokit.label("dwt"), "neurokit", "dwt"),
    "neurokit_cwt": (neurokit.label("cwt"), "neurokit", "cwt"),
    "neurokit_peak": (neurokit.label("peak"), "neurokit", "peak"),
}
R_SOURCES = ("pipeline", "reference")
BASELINE_MS = (200, 600)        # ms: the two median stages of "median_200_600" (raw.BASELINE_MS)
SPAN_MARGIN_S = 2.0             # s: QTDB: the span reaches this far beyond the first and last annotated beat
TB_CHARS = 800                  # characters of a traceback kept per failed record
LUDB_LEADS = ("i", "ii", "iii", "avr", "avl", "avf", "v1", "v2", "v3", "v4", "v5", "v6")


def available(method):
    """(True, '') when `method` can run here, else (False, the reason)."""
    kind = METHODS[method][1]
    if kind == "ecgkit":
        return ecgkit.available()
    try:
        neurokit.nk()
        return True, ""
    except Unavailable as e:
        return False, str(e)


def _failed(e):
    return {"error": repr(e), "tb": traceback.format_exc()[-TB_CHARS:]}


def qtdb_span(rec, fs, n):
    """The processed span of QTDB record `rec` (raw.qtdb_span): the annotated q1c and q2c beats, with a margin."""
    from benchmarks.common import data
    s = []
    for a in ("q1c", "q2c"):
        if data.has_ann("qtdb", rec, a):
            s += list(data.ann("qtdb", rec, a)[0])
    m = int(SPAN_MARGIN_S * fs)
    return max(0, int(min(s)) - m), min(n, int(max(s)) + m)


def reference_r(db, rec, n):
    """(R peaks, source) of the database's annotated beats (module text)."""
    from benchmarks.common import data
    if db == "ludb":
        marks = []
        for ld in LUDB_LEADS:
            s, y = data.ann("ludb", rec, ld)
            marks += [(int(s[i - 1]), int(s[i]), int(s[i + 1])) for i in range(1, len(y) - 1)
                      if y[i] == "N" and y[i - 1] == "(" and y[i + 1] == ")"]
        groups, end = [], -1
        for on, pk, off in sorted(marks):
            if groups and on <= end:
                groups[-1].append(pk)
                end = max(end, off)
            else:
                groups.append([pk])
                end = off
        r = sorted({int(np.median(g)) for g in groups})
        return np.asarray(r, int), "ludb_qrs_marks"
    src = "atr" if data.has_ann(db, rec, "atr") or db != "qtdb" else "man"
    s, y = data.ann(db, rec, src)
    r = np.unique([int(v) for v, c in zip(s, y) if c in data.BEAT_CODES and 0 <= v < n])
    return r, src


def pipeline_beats(db, rec, x, fs, names, span):
    """(R peaks, dominant flags) of ecg_delineate_12lead (fiducial_source "average") over the windows of
    raw.record, each window's beats in its core (record samples)."""
    from benchmarks.common import config
    from benchmarks.common.external.marks import _windows
    from oset.ecg.delineation import ecg_delineate_12lead
    r, dom = [], []
    for s, e, c0, c1 in _windows(x.shape[1], fs, span, config.protocol()):
        out = ecg_delineate_12lead(x[:, s:e], fs, names, fiducial_source="average")
        for v, d in zip(np.asarray(out["r_peaks"], int), np.asarray(out["dominant"], bool)):
            if c0 <= v + s < c1:
                r.append(int(v + s))
                dom.append(bool(d))
    o = np.argsort(r, kind="stable")
    r = [r[i] for i in o]
    dom = [dom[i] for i in o]
    keep = [i for i in range(len(r)) if i == 0 or r[i] > r[i - 1]]
    return np.asarray([r[i] for i in keep], int), [dom[i] for i in keep]


def beats(db, rec, x, fs, names, span, r_source, use_cache=True):
    """(R peaks, dominant flags or None, source) given to the external methods (module text)."""
    if r_source == "reference":
        r, src = reference_r(db, rec, x.shape[1])
        r = r[(r >= span[0]) & (r < span[1])]
        return r, None, src
    if r_source != "pipeline":
        raise ValueError(f"r_source {r_source!r}: not one of {R_SOURCES}")
    from benchmarks.common import runner

    def compute():
        r, dom = pipeline_beats(db, rec, x, fs, names, span)
        return {"r": [int(v) for v in r], "dominant": dom}

    got = runner.cached("external_beats", db, f"pipeline_{span[0]}_{span[1]}", rec, compute, use_cache)
    return np.asarray(got["r"], int), got["dominant"], "pipeline"


def preprocess(x, fs, option):
    """The ecg-kit input: the signal as recorded (None) or with the median baseline removed ("median_200_600")."""
    if option is None:
        return x
    if option != "median_200_600":
        raise ValueError(f"preprocessing {option!r}")
    from oset.generic.filters.baseline_sliding_window import baseline_sliding_window
    y = np.array(x, float)
    for i in range(y.shape[0]):
        b = y[i]
        for ms in BASELINE_MS:
            b = baseline_sliding_window(b, int(ms * fs / 1000) // 2 * 2 + 1, "md")
        y[i] = x[i] - b
    return y


def _job(db, rec, method, span_fn, r_source, use_cache):
    from benchmarks.common import data
    x, fs, names = data.read_record(db, rec)
    lo, hi = span_fn(rec, fs, x.shape[1]) if span_fn else (0, x.shape[1])
    r, dom, src = beats(db, rec, x, fs, names, (lo, hi), r_source, use_cache)
    opt = METHODS[method][2]
    seg = preprocess(x[:, lo:hi], fs, opt) if METHODS[method][1] == "ecgkit" else x[:, lo:hi]
    return {"id": f"{db}_{rec}_{method}_{r_source}", "x": seg, "fs": fs, "r": [int(v) - lo for v in r],
            "names": names, "digest": f"{data.fingerprint(db, rec)}:{lo}:{hi}:{src}", "prep": opt,
            "meta": {"db": db, "rec": rec, "n": int(x.shape[1]), "span": [int(lo), int(hi)], "dominant": dom,
                     "r_source": src}}


PREFETCH_CHUNK = 200            # records per MATLAB start in prefetch (bounds the memory of the written inputs)


def warm_beats(rec, db, span_fn=None, r_source="pipeline", use_cache=True):
    """Compute (and cache) the R peaks given to the methods on record `rec` of `db` (the pipeline's, as ``beats``);
    a module-level function, so that ``prefetch`` can run it in worker processes. Returns None (a failure is left to
    ``record``; its repr is returned)."""
    from benchmarks.common import data
    try:
        x, fs, names = data.read_record(db, str(rec))
        lo, hi = span_fn(str(rec), fs, x.shape[1]) if span_fn else (0, x.shape[1])
        beats(db, str(rec), x, fs, names, (lo, hi), r_source, use_cache)
        return None
    except Exception as e:      # noqa: BLE001 - reported by record()
        return repr(e)


def prefetch(db, recs, method, span_fn=None, r_source="pipeline", use_cache=True, log=print, workers=1,
             chunk=PREFETCH_CHUNK):
    """Run ecg-kit on every record of `recs` not yet cached, one MATLAB start per `chunk` records (no-op for
    NeuroKit2); with r_source "pipeline", the pipeline's R peaks are computed first in `workers` processes."""
    if METHODS[method][1] != "ecgkit":
        return
    ecgkit.root()
    recs = [str(r) for r in recs]
    if r_source == "pipeline" and workers > 1:
        from benchmarks.common import runner
        runner.pmap(warm_beats, recs, (db, span_fn, r_source, use_cache), workers, f"{method} {db}: R peaks")
    for i in range(0, len(recs), chunk):
        jobs = []
        for rec in recs[i:i + chunk]:
            try:
                jobs.append(_job(db, rec, method, span_fn, r_source, use_cache))
            except Exception as e:  # noqa: BLE001 - the record is reported as failed by record()
                if log:
                    log(f"  {method} {db} {rec}: input failed: {e!r}")
        ecgkit.run(jobs, use_cache=use_cache, log=log)


def _marks(job, method, use_cache=True):
    _, kind, opt = METHODS[method]
    if kind == "ecgkit":
        m = ecgkit.run([job], use_cache=use_cache)[job["id"]]
        if m.get("error"):
            raise RuntimeError(f"ecg-kit: {m['error']}")
        m["multilead_rule"] = "SLR (ecg-kit)" if m.get("multilead_mode") == "SLR" else "first delineated lead (ecg-kit)"
        return m
    m = neurokit.run(job["x"], job["fs"], job["r"], opt)
    m["multilead_rule"] = "median_over_leads"
    return m


def record(db, rec, method, span_fn=None, r_source="pipeline", use_cache=True):
    """The raw output of external `method` on record `rec` of `db` (the layout of raw.record), or {'error', 'tb'}."""
    try:
        job = _job(db, str(rec), method, span_fn, r_source, use_cache)
        t0 = time.perf_counter()
        m = _marks(job, method, use_cache)
        sec = m.get("seconds") if np.isfinite(m.get("seconds") or np.nan) else time.perf_counter() - t0
        meta = job["meta"]
        out = raw_output(m, db, str(rec), method, job["fs"], job["names"], meta["n"], meta["span"],
                         meta["dominant"], [sec], offset=meta["span"][0])
        out.update({"label": METHODS[method][0], "r_source": meta["r_source"], "multilead_rule": m["multilead_rule"]})
        if METHODS[method][1] == "neurokit":
            out.update({"version": m["version"], "conflicts": m["conflicts"], "lead_errors": m["errors"]})
        else:
            out.update({"ecgkit_tree_sha256": ecgkit.tree_hash(), "leads_ok": m.get("ok")})
        return out
    except Unavailable:
        raise
    except Exception as e:      # noqa: BLE001 - a failed record is reported, not fatal
        return _failed(e)


def ludb_record(rec, method, r_source="pipeline"):
    """The raw output of `method` on LUDB record `rec` (one 10 s window; raw.ludb_record)."""
    return record("ludb", rec, method, None, r_source)


def qtdb_record(rec, method, r_source="pipeline"):
    """The raw output of `method` on the annotated span of QTDB record `rec` (raw.qtdb_record)."""
    return record("qtdb", rec, method, qtdb_span, r_source)


def whole_record(rec, method, db, r_source="pipeline"):
    """The raw output of `method` on the whole record `rec` of `db` (raw.whole_record)."""
    return record(db, rec, method, None, r_source)


def ptbxl_record(eid, method, r_source="pipeline"):
    """The raw output of `method` on PTB-XL record `eid` (500 Hz, one 10 s window; raw.ptbxl_record)."""
    return record("ptbxl", str(int(eid)), method, None, r_source)


def nstdb_db(rec):
    """The database of an item of the noise stress test: 'nstdb' for a noisy record (118e06), 'mitdb' for its clean
    record (118), as raw.nstdb_record."""
    from benchmarks.common import data
    return "nstdb" if len(str(rec)) > data.NST_CLEAN_CHARS else "mitdb"


def _nstdb_jobs(rec, method, starts, use_cache=True):
    """(jobs, meta) of the 10 s windows at `starts` of noise-stress-test item `rec`: one job per window, the window
    alone (as raw.nstdb_record delineates it) with the pipeline's R peaks of that window."""
    from benchmarks.common import config, data
    db = nstdb_db(rec)
    x, fs, names = data.read_record(db, str(rec))
    w = int(config.protocol()["window_s"] * fs)
    opt = METHODS[method][2]
    jobs = []
    for s in starts:
        r, dom, src = beats(db, str(rec), x, fs, names, (int(s), int(s) + w), "pipeline", use_cache)
        seg = x[:, s:s + w]
        seg = preprocess(seg, fs, opt) if METHODS[method][1] == "ecgkit" else seg
        jobs.append({"id": f"{db}_{rec}_{method}_w{int(s)}", "x": seg, "fs": fs, "r": [int(v) - s for v in r],
                     "names": names, "digest": f"{data.fingerprint(db, str(rec))}:{int(s)}:{int(s) + w}:{src}",
                     "prep": opt, "meta": {"start": int(s), "dominant": dom}})
    return jobs, {"db": db, "fs": fs, "names": names, "n": int(x.shape[1]), "w": w}


def nstdb_record(rec, method, starts):
    """The raw output of `method` on the 10 s windows at `starts` of noise-stress-test item `rec` (raw.nstdb_record's
    layout: one window per start, the whole window its core)."""
    try:
        jobs, meta = _nstdb_jobs(rec, method, starts)
        if METHODS[method][1] == "ecgkit":
            got = ecgkit.run(jobs)
        wins, sec = [], []
        for j in jobs:
            t0 = time.perf_counter()
            if METHODS[method][1] == "ecgkit":
                m = got[j["id"]]
                if m.get("error"):
                    raise RuntimeError(f"ecg-kit: {m['error']}")
            else:
                m = neurokit.run(j["x"], j["fs"], j["r"], METHODS[method][2])
            s0 = j["meta"]["start"]
            o = raw_output(m, meta["db"], str(rec), method, meta["fs"], meta["names"], meta["n"],
                           [s0, s0 + meta["w"]], j["meta"]["dominant"], None, offset=s0)
            wins += o["windows"]
            sec.append(m.get("seconds") if np.isfinite(m.get("seconds") or np.nan) else time.perf_counter() - t0)
        return {"db": meta["db"], "rec": str(rec), "method": method, "fs": meta["fs"], "names": meta["names"],
                "n": meta["n"], "windows": wins, "seconds": sec, "label": METHODS[method][0], "r_source": "pipeline",
                "multilead_rule": "SLR (ecg-kit)" if METHODS[method][1] == "ecgkit" else "median_over_leads"}
    except Unavailable:
        raise
    except Exception as e:      # noqa: BLE001 - a failed record is reported, not fatal
        return _failed(e)


def _warm_nstdb(rec, starts):
    try:
        _nstdb_jobs(rec, "neurokit_dwt", starts)      # computes and caches the pipeline's R peaks of every window
        return None
    except Exception as e:      # noqa: BLE001 - reported by nstdb_record()
        return repr(e)


def prefetch_nstdb(recs, method, starts, use_cache=True, log=print, workers=1):
    """prefetch for ``nstdb_record``: every window of every item in one MATLAB start (no-op for NeuroKit2)."""
    if METHODS[method][1] != "ecgkit":
        return
    ecgkit.root()
    if workers > 1:
        from benchmarks.common import runner
        runner.pmap(_warm_nstdb, [str(r) for r in recs], (list(starts),), workers, f"{method} nstdb: R peaks")
    jobs = []
    for rec in recs:
        try:
            jobs += _nstdb_jobs(str(rec), method, starts, use_cache)[0]
        except Exception as e:  # noqa: BLE001 - reported by nstdb_record()
            if log:
                log(f"  {method} nstdb {rec}: input failed: {e!r}")
    ecgkit.run(jobs, use_cache=use_cache, log=log)


def qtdb_wavedet(rec, method, use_cache=True):
    """`method` on every lead of QTDB record `rec` over the whole record, R peaks the reference beats (atr, else man),
    in the layout of raw.qtdb_wavedet (the wavedet_martinez literature check)."""
    try:
        job = _job("qtdb", str(rec), method, None, "reference", use_cache)
        m = _marks(job, method, use_cache)
        return wavedet_martinez_output(m, str(rec), job["fs"], job["names"], job["meta"]["r_source"],
                                       [m.get("seconds")])
    except Unavailable:
        raise
    except Exception as e:      # noqa: BLE001
        return _failed(e)


def prefetch_qtdb_wavedet(recs, method, use_cache=True, log=print):
    """prefetch for ``qtdb_wavedet``: the whole QTDB records, the reference R peaks."""
    prefetch("qtdb", recs, method, None, "reference", use_cache, log)
