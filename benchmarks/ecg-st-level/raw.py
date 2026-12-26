"""Raw outputs of the ST-level benchmark: the delineation of the windows of one EDB record by one OSET delineator,
and every ST reading of each lead of their average beats (cached per record and delineator).

Windows (config/protocol.json, st_level; samples of the record, 0-based):

* "base": the first baseline_window_s (30 s) of the record, the reference waveform's interval of the database;
* "base_alt": its first baseline_window_alt_s (10 s), the baseline of the ecg-diagnosis test (an appendix);
* "peak_<k>": peak_window_s (10 s) centered on the annotation of ST peak k (reference.st_peaks; axis shifts left out),
  moved inside the record when it would cross an end.

Each window is delineated by oset.ecg.delineation.ecg_delineate_12lead with the delineator's keyword arguments
(benchmarks.ecg_fiducial_points.methods.delineate: config/methods.json, delineators, numpy's global random state reset
first), on both leads, in µV, with the lead names of the header (MLIII, D3 -> III; MLI -> I, as ecg_delineate_12lead
spells it); its features by oset.ecg.features.ecg_features_12lead(x, fs, leads, delineation=out) (every default:
the detectors run). Per lead of the average beat (both signals of the record):

* the lead's points (avg-beat samples): QRS onset, J point (the lead's QRS end), T onset, P end;
* st_level_model(avg_beat, fs, QRS onset, J, T onset, P end, at_ms, model, reference, ref_ms=10) for at_ms 80 and
  60 ms (the EDB rule picks one by the rate of the peak window) and every model ("sample", "line", "quad") and
  reference ("mean", "pr_line") (µV);
* ecg_features_12lead's STJ_uV, ST_J40_uV, ST80_uV and STJ_iso_uV of the lead (µV);

and the window's ventricular_rate_bpm (bpm). A window whose delineation fails holds its error; a reading that
cannot be made is None (a miss of the rows that use it).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import time
import traceback
import warnings

import numpy as np

from benchmarks.common import config, data, runner
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_st_level import reference as R

STAGE = "st_level"
#: the code of the raw outputs (relative to benchmarks/), part of their cache key (runner.cached, code)
CODE = ("ecg-st-level/raw.py", "ecg-st-level/reference.py", "ecg-fiducial-points/methods.py")
MODELS = ("sample", "line", "quad")
REFERENCES = ("mean", "pr_line")
REF_MS = 10.0                   # ms: the "mean" reference before the QRS onset (st_level_model's default)
#: the st_level parameters the raw outputs depend on (part of their cache key)
RAW_KEYS = ("peak_window_s", "baseline_window_s", "baseline_window_alt_s", "at_ms", "at_fast_ms")
FEATURES = ("STJ_uV", "ST_J40_uV", "ST80_uV", "STJ_iso_uV")
TB_CHARS = 800                  # characters: the end of a traceback kept per failed window
WARN_CHARS = 160                # characters: a warning message kept per window


def params():
    """The st_level parameters of config/protocol.json."""
    return config.protocol()["st_level"]


def at_values():
    """The two reading instants after J (ms): at_ms and at_fast_ms of the EDB rule."""
    p = params()
    return (p["at_ms"], p["at_fast_ms"])


def windows(rec, n, fs):
    """[(name, first sample, end sample)] of the windows of record `rec` of n samples at fs Hz (module help)."""
    p = params()
    out = [("base", 0, min(n, round(p["baseline_window_s"] * fs))),
           ("base_alt", 0, min(n, round(p["baseline_window_alt_s"] * fs)))]
    w = min(n, round(p["peak_window_s"] * fs))
    for pk in R.st_peaks(rec):
        if pk["axis_shift"]:
            continue
        a = min(max(0, pk["sample"] - w // 2), n - w)
        out.append((f"peak_{pk['k']}", a, a + w))
    return out


def _i(v):
    """A point as an int sample (None for an absent or not delineated point)."""
    if v is None or not np.isfinite(v):
        return None
    return round(float(v))


def lead_readings(avg, fs, pts, feats, lead):
    """The ST readings of one lead (module help): {"points", "slm": {"<model>/<reference>/<at>": µV or None},
    <feature>: µV or None}."""
    from oset.ecg.features.st_level_model import st_level_model
    on, j, ton, poff = (_i(pts.get(k)) for k in ("qrs_onset", "qrs_offset", "t_onset", "p_offset"))
    out = {"points": {"qrs_onset": on, "j": j, "t_onset": ton, "p_offset": poff}, "slm": {}}
    for at in at_values():
        for m in MODELS:
            for r in REFERENCES:
                v = st_level_model(avg, fs, on, j, ton, poff, at, m, r, REF_MS) if avg is not None else None
                out["slm"][f"{m}/{r}/{at:g}"] = None if v is None or not np.isfinite(v) else float(v)
    for k in FEATURES:
        v = feats.get(f"{k}[{lead}]")
        out[k] = None if v is None or not np.isfinite(v) else float(v)
    return out


def window_output(x, fs, names, delineator):
    """The readings of one window x (leads x samples, µV) by `delineator` (module help)."""
    from oset.ecg._lead_names import lead_name
    from oset.ecg.features.ecg_features_12lead import ecg_features_12lead
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        out = M.delineate(x, fs, names, delineator)
        f = ecg_features_12lead(x, fs, names, delineation=out)
    leads = [str(n) for n in out["leads"]]
    lp = out["named_points"].get("leads", [])
    avg = np.asarray(out["avg_beat"], float) if out.get("avg_beat") is not None else None
    res = []
    for nm in names:
        ld = lead_name(nm)
        if ld not in leads or avg is None or avg.ndim != 2 or leads.index(ld) >= len(lp):
            res.append(None)
            continue
        i = leads.index(ld)
        res.append(dict(lead=ld, **lead_readings(avg[i], fs, lp[i], f, ld)))
    rate = f.get("ventricular_rate_bpm")
    return {"rate_bpm": None if rate is None or not np.isfinite(rate) else float(rate), "leads": res,
            "warnings": sorted({str(w.message)[:WARN_CHARS] for w in caught})}


def edb_record(rec, delineator):
    """The raw output of `delineator` on EDB record `rec`: {"rec", "method", "fs", "names", "n", "windows": {name:
    {"span", "rate_bpm", "leads": [per signal: readings or None], "warnings"} or {"span", "error"}}, "seconds"}."""
    try:
        x, fs, names = data.read_record(R.DB, rec)
    except Exception as e:      # noqa: BLE001 - a record that cannot be read is reported, not fatal
        return {"error": repr(e), "tb": traceback.format_exc()[-TB_CHARS:]}
    n = int(x.shape[1])
    wins, t0 = {}, time.perf_counter()
    for name, a, b in windows(rec, n, fs):
        try:
            w = window_output(x[:, a:b], fs, names, delineator)
        except Exception as e:  # noqa: BLE001 - a failed window is a miss of its peaks, not a failed record
            w = {"error": repr(e), "tb": traceback.format_exc()[-TB_CHARS:]}
        wins[name] = {"span": [a, b], **w}
    return {"rec": rec, "method": delineator, "fs": fs, "names": names, "n": n, "windows": wins,
            "seconds": time.perf_counter() - t0}


def task(rec, delineator, use_cache):
    """The cached raw output of (record, delineator) (runner.cached with this section's code and parameters)."""
    return runner.cached(STAGE, R.DB, delineator, str(rec), lambda: edb_record(rec, delineator), use_cache,
                         code=CODE, extra={k: params()[k] for k in RAW_KEYS})
