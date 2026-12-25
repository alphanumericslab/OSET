"""Raw outputs of the delineators on one record: what every delineation benchmark scores (cached per record).

A raw output holds, in record samples (0-based), for each processed window: the window, its core (only beats whose
R peak lies in the core are kept, and the cores tile the processed span: overlap-and-discard), every kept beat's R
peak, points and dominant flag, and the window's template points (global and per lead) with the beat-to-template
shift. Scoring (references, matching, statistics) is done from these outputs by ``scoring``, never inside the
delineation call, so the protocol can change without delineating again.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import contextlib
import time
import traceback

import numpy as np

from benchmarks.common import config, data, windows
from benchmarks.ecg_fiducial_points.methods import DEFAULT, delineate

FIDS = ("p_onset", "p_peak", "p_offset", "qrs_onset", "qrs_offset", "t_peak", "t_offset")
#: the code of a point in a raw output's "codes" (the archive's missing reasons): a value, absent (the delineator
#: gives None: no such wave found), or not delineated (the key is left out: the template match rejected the wave,
#: or the fusion's outlier gate left it out)
CODE_VALUE, CODE_ABSENT, CODE_NOT_DELINEATED = "v", "a", "x"
REP_BEAT_DECIMALS = 1           # uV: the rounding of the stored representative beat
TB_CHARS = 800                  # characters: the end of a traceback kept per failed record
SPAN_MARGIN_S = 2.0             # s: QTDB: the processed span reaches this far beyond the first and last annotated beat


def _v(x, off):
    return None if x is None or not np.isfinite(x) else round(float(x)) + off


def codes(pts):
    """The point codes of a points dict, one character per FIDS point: CODE_VALUE, CODE_ABSENT (None or NaN) or
    CODE_NOT_DELINEATED (key left out)."""
    return "".join(CODE_NOT_DELINEATED if k not in pts else CODE_VALUE if _v(pts[k], 0) is not None else CODE_ABSENT
                   for k in FIDS)


def _jsonable(o):
    """A JSON-able copy of a small info structure (numpy scalars and arrays as Python values)."""
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return [_jsonable(v) for v in o.tolist()]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer, np.bool_)):
        return o.item()
    return o


def window_output(out, start, core, trace=None):
    """The JSON-able record of one delineation `out` of the window starting at `start`, its beats restricted to
    `core` (record samples). Besides the points scored: the point codes (``codes``) of every kept beat, of the
    global and of the lead points, every kept beat's template correlation (``cluster_corr``), the fusion's info and,
    with `trace` (``fusion_trace``), its point-by-point internals. None of them is scored; the archive keeps them."""
    r = [int(v) + start for v in np.asarray(out["r_peaks"], int)]
    beats = out["named_points"].get("beats", [])
    dom = [bool(v) for v in np.asarray(out["dominant"], bool)]
    keep = [i for i, v in enumerate(r) if core[0] <= v < core[1]]
    g = out["named_points"].get("global", {})
    leads = [str(n) for n in out["leads"]]
    lp = out["named_points"].get("leads", [])
    cc = np.asarray(out.get("cluster_corr", []), float)
    info = out.get("info") or {}
    return {"start": start, "core": list(core), "r": [r[i] for i in keep],
            "beats": [{k: _v(beats[i].get(k), start) for k in FIDS} for i in keep],
            "dominant": [dom[i] for i in keep],
            "global": {k: _v(g.get(k), start) for k in FIDS},
            "lead_points": {nm: {k: _v(p.get(k), start) for k in FIDS} for nm, p in zip(leads, lp)},
            "avg_center": _v(out.get("avg_center"), start),
            "codes": {"beats": [codes(beats[i]) if i < len(beats) else CODE_NOT_DELINEATED * len(FIDS)
                                for i in keep], "global": codes(g),
                      "leads": {nm: codes(p) for nm, p in zip(leads, lp)}},
            "cluster_corr": [None if i >= cc.size or not np.isfinite(cc[i]) else float(cc[i]) for i in keep],
            "fusion": _jsonable(info.get("fusion")), "fallback": _jsonable(info.get("fallback")),
            "fusion_trace": _jsonable(trace) if trace else None}


@contextlib.contextmanager
def fusion_trace():
    """Record the internals of the Bayesian fusion while ecg_delineate_12lead runs (the archive's fusion table),
    without changing a number: ecg_delineate_fusion_bayes._fuse_point is wrapped (bayes_points imports it at call
    time), the wrapped function's result is returned unchanged, and fusion_blue is evaluated once more on the same
    inputs to read its "present", "gated", "used", "variance" and the bias-corrected values; the point is named from
    the calibration loaded by the same call (_load_calibration, wrapped the same way). Yields the list of
    {point, components (ms), corrected (ms), present, gated, used, weights, fused_ms, variance_ms2, events}."""
    import importlib
    # the module (the package exports the function of the same name)
    FB = importlib.import_module("oset.ecg.delineation.ecg_delineate_fusion_bayes")
    trace, names = [], {}
    load0, fuse0 = FB._load_calibration, FB._fuse_point

    def load(*a, **kw):
        cal_all = load0(*a, **kw)
        for ref in cal_all.get("references", {}).values():
            for k, c in ref.get("points", {}).items():
                names[id(c)] = k
        return cal_all

    def fuse(values, cal, gate_ms=40.0, gate_min_methods=3, events=None):
        res = fuse0(values, cal, gate_ms, gate_min_methods, events)
        try:
            pc = FB._point_calibration(cal)
            mn = pc["method_names"]
            x = np.array([FB._number(values.get(m)) for m in mn])
            est, w, inf = FB.fusion_blue(x, pc, gate=gate_ms, gate_min_methods=gate_min_methods)
            bias = np.asarray(pc["bias"], float)
            trace.append({"point": names.get(id(cal)), "components": {m: _jsonable(x[j]) for j, m in enumerate(mn)},
                          "corrected": {m: _jsonable(x[j] - bias[j]) for j, m in enumerate(mn) if inf["present"][j]},
                          "present": {m: bool(inf["present"][j]) for j, m in enumerate(mn)},
                          "gated": {m: bool(inf["gated"][j]) for j, m in enumerate(mn)},
                          "used": {m: bool(inf["used"][j]) for j, m in enumerate(mn)},
                          "weights": {m: float(w[j]) for j, m in enumerate(mn)}, "fused_ms": _jsonable(est),
                          "variance_ms2": _jsonable(inf["variance"]), "events": list(inf["events"]),
                          "same_as_fusion": bool((res[0] is None and not inf["used"].any())
                                                 or (res[0] is not None and res[0] == est))})
        except Exception as e:  # noqa: BLE001 - the trace is a record, never a failure of the method
            trace.append({"point": names.get(id(cal)), "trace_error": repr(e)})
        return res

    FB._load_calibration, FB._fuse_point = load, fuse
    try:
        yield trace
    finally:
        FB._load_calibration, FB._fuse_point = load0, fuse0


def record_context(x, fs, names, out):
    """The record context of one window from the default method's delineation `out` (the archive's records.csv and
    representative beats): OSET's sqi_ecg_12lead on the window (per lead: the baseline slope, the artifact share,
    the ensemble SNR; with its documented defaults), the RMS of the mains component (the window minus its mains-
    notched copy, oset.sqi's own notch at sqi_ecg_12lead's default mains frequencies), and the average beat (uV,
    leads x samples, its R at avg_center). Never scored."""
    # mains_notched: the notch sqi_ecg_12lead itself applies (its module is not public API; the one private import
    # of the suite, for a context value that is never scored)
    from oset.ecg._detections_12lead import mains_notched
    from oset.sqi import sqi_ecg_12lead
    ctx = {}
    try:
        q = sqi_ecg_12lead(x, fs, out, names)
        ctx["sqi"] = {k: _jsonable(q.get(k)) for k in ("leads", "max_baseline_slope_uv_s", "artifact_frac",
                                                       "signal_quality_index", "wander_grade", "artifact_grade",
                                                       "technical_problem")}
    except Exception as e:      # noqa: BLE001 - a context that cannot be computed is left out, recorded
        ctx["sqi_error"] = repr(e)
    try:
        xr = np.nan_to_num(np.asarray(x, float))
        ctx["powerline_uv"] = [float(v) for v in np.sqrt(np.mean((xr - mains_notched(xr, fs)) ** 2, axis=1))]
    except Exception as e:      # noqa: BLE001
        ctx["powerline_error"] = repr(e)
    avg = np.asarray(out.get("avg_beat", np.zeros((0, 0))), float)
    if avg.size:
        ctx["avg_beat_uv"] = np.round(avg, REP_BEAT_DECIMALS).tolist()
        ctx["avg_center"] = _jsonable(out.get("avg_center"))
        ctx["avg_beats_used"] = len(np.asarray(out.get("avg_beats_used", [])))
    return ctx


def _failed(e):
    return {"error": repr(e), "tb": traceback.format_exc()[-TB_CHARS:]}


def run_windows(x, fs, names, method, wins):
    """Delineate every window (start, end, core_lo, core_hi) of x; (window outputs, seconds per window). The default
    method's windows also keep their record context (``record_context``; computed after the timed call)."""
    outs, sec = [], []
    for s, e, c0, c1 in wins:
        with fusion_trace() as tr:
            t0 = time.perf_counter()
            out = delineate(x[:, s:e], fs, names, method)
            sec.append(time.perf_counter() - t0)
        outs.append(window_output(out, s, (c0, c1), tr))
        if method == DEFAULT:
            outs[-1]["context"] = record_context(x[:, s:e], fs, names, out)
    keep_one_rep_beat(outs)
    return outs, sec


def keep_one_rep_beat(outs):
    """Keep the average beat of one window only (the one with the most dominant beats in its core, the first on a
    tie): the representative beat of the record, about 1 s per lead."""
    have = [i for i, w in enumerate(outs) if (w.get("context") or {}).get("avg_beat_uv")]
    if not have:
        return
    best = max(have, key=lambda i: (sum(outs[i]["dominant"]), -i))
    for i in have:
        if i != best:
            for k in ("avg_beat_uv", "avg_center", "avg_beats_used"):
                outs[i]["context"].pop(k, None)


def record(db, rec, method, span_fn=None):
    """The raw output of `method` on record `rec` of `db`: overlap-and-discard windows over the span
    span_fn(rec, fs, n) (samples; the whole record when None), or one window when the span is short."""
    try:
        x, fs, names = data.read_record(db, rec)
        p = config.protocol()
        lo, hi = span_fn(rec, fs, x.shape[1]) if span_fn else (0, x.shape[1])
        if hi - lo <= p["window_s"] * fs * (1 + windows.TAIL_FRACTION):
            wins = [(lo, hi, lo, hi)]
        else:
            wins = windows.windows(x.shape[1], fs, p["window_s"], p["window_overlap_s"], lo, hi)
        outs, sec = run_windows(x, fs, names, method, wins)
        return {"db": db, "rec": rec, "method": method, "fs": fs, "names": names, "n": int(x.shape[1]),
                "span": [int(lo), int(hi)], "windows": outs, "seconds": sec}
    except Exception as e:      # noqa: BLE001 - a failed record is reported, not fatal
        return _failed(e)


def qtdb_span(rec, fs, n):
    """The processed span of QTDB record `rec`: the annotated beats of q1c and q2c, with a margin."""
    s = []
    for a in ("q1c", "q2c"):
        if data.has_ann("qtdb", rec, a):
            s += list(data.ann("qtdb", rec, a)[0])
    m = int(SPAN_MARGIN_S * fs)
    return max(0, int(min(s)) - m), min(n, int(max(s)) + m)


def qtdb_record(rec, method):
    return record("qtdb", rec, method, qtdb_span)


def ptbxl_record(eid, method):
    """The raw output of `method` on PTB-XL record `eid` (500 Hz, one 10 s window)."""
    try:
        path = data.db_dir("ptbxl") / "records500" / f"{int(eid) // 1000 * 1000:05d}" / f"{int(eid):05d}_hr"
        x, fs, names = data.read_signals(path)
        x = np.asarray(x, float) * data.UV_PER_MV
        outs, sec = run_windows(x, float(fs), names, method, [(0, x.shape[1], 0, x.shape[1])])
        return {"db": "ptbxl", "rec": str(eid), "method": method, "fs": float(fs), "names": names,
                "n": int(x.shape[1]), "span": [0, int(x.shape[1])], "windows": outs, "seconds": sec}
    except Exception as e:      # noqa: BLE001
        return _failed(e)


def nstdb_record(rec, method, starts):
    """The raw output of `method` on the 10 s windows at `starts` of record `rec` (an NSTDB record, or its clean
    MIT-BIH record): one window per start, the whole window as its core (the windows are scored as windows)."""
    try:
        db = "nstdb" if len(rec) > data.NST_CLEAN_CHARS else "mitdb"
        x, fs, names = data.read_record(db, rec)
        w = int(config.protocol()["window_s"] * fs)
        outs, sec = run_windows(x, fs, names, method, [(s, s + w, s, s + w) for s in starts])
        return {"db": db, "rec": rec, "method": method, "fs": fs, "names": names, "n": int(x.shape[1]),
                "windows": outs, "seconds": sec}
    except Exception as e:      # noqa: BLE001
        return _failed(e)


def nstdb_starts(fs, n):
    """Start samples of the 10 s windows lying wholly inside a noisy NSTDB segment."""
    w = int(config.protocol()["window_s"] * fs)
    return [s for a, b in data.nstdb_noisy_spans(fs, n) for s in range(a, b - w + 1, w)]


def ludb_record(rec, method):
    """The raw output of `method` on LUDB record `rec` (one 10 s window)."""
    return record("ludb", rec, method)


def whole_record(rec, method, db):
    """The raw output of `method` on the whole record `rec` of `db` (overlap-and-discard windows)."""
    return record(db, rec, method)


#: wavedet fields per lead -> our point names
WAVEDET_FIELDS = {"Pon": "p_onset", "P": "p_peak", "Poff": "p_offset", "QRSon": "qrs_onset", "QRSoff": "qrs_offset",
                  "T": "t_peak", "Toff": "t_offset"}
BASELINE_MS = (200, 600)        # ms: the two median stages of the baseline removed before wavedet


#: wavedet variants of the literature check (config/methods.json, wavedet_variants): key -> (params of
#: ecg_delineate_wavedet, remove the baseline first). "faithful_raw": params {'faithful': True} on the signal as
#: recorded; "faithful": the same after the median baseline removal; "port": params None (the reimplementation's
#: defaults, with OSET's corrections).
WAVEDET_VARIANTS = {v["key"]: (v["kwargs"]["params"], v["baseline_removal"])
                    for v in config.methods()["wavedet_variants"]}


def qtdb_wavedet(rec, variant):
    """The single-lead wavedet of every lead of QTDB record `rec`, beat by beat over the whole record (variant
    'faithful': ecg-kit's behaviour, params {'faithful': True}; 'port': the reimplementation's defaults with OSET's
    corrections; 'faithful_raw': the faithful variant on the signal as recorded, without the median baseline
    removal, as Martinez et al. 2004 ran wavedet). R peaks are given: the record's reference beat annotations (atr,
    else man), since wavedet's own QRS detector is not reimplemented. Returns the R peaks and, per lead, every point per R peak (None if absent)."""
    try:
        from oset.ecg.delineation.ecg_delineate_wavedet import ecg_delineate_wavedet
        from oset.generic.filters.baseline_sliding_window import baseline_sliding_window
        x, fs, names = data.read_record("qtdb", rec)
        src = "atr" if data.has_ann("qtdb", rec, "atr") else "man"
        s, y = data.ann("qtdb", rec, src)
        r = np.unique([int(v) for v, c in zip(s, y) if c in data.BEAT_CODES and 0 <= v < x.shape[1]])
        params, remove_baseline = WAVEDET_VARIANTS[variant]
        # Baseline: two median filters (200 ms, then 600 ms), odd lengths, unless the variant reads the raw signal:
        # oset.generic.filters.baseline_sliding_window(b, width, "md").
        y_bl = x.copy()
        for i in range(x.shape[0] if remove_baseline else 0):
            b = x[i]
            for ms in BASELINE_MS:
                b = baseline_sliding_window(b, int(ms * fs / 1000) // 2 * 2 + 1, "md")
            y_bl[i] = x[i] - b
        t0 = time.perf_counter()
        # The model: oset.ecg.delineation.ecg_delineate_wavedet(signal, fs, R peaks, params=<the variant's params>).
        out = ecg_delineate_wavedet(y_bl, fs, r, params=params)
        sec = time.perf_counter() - t0
        leads = []
        for pl in out["per_lead"]:
            leads.append({k: [None if not np.isfinite(v) else int(v) for v in np.asarray(pl[f], float)]
                          for f, k in WAVEDET_FIELDS.items()} if pl else None)
        return {"rec": rec, "fs": fs, "names": names, "r_source": src, "r": [int(v) for v in r], "leads": leads,
                "seconds": [sec]}
    except Exception as e:      # noqa: BLE001
        return _failed(e)
