"""Fit the calibrations of the fused features of oset.ecg.features.ecg_features_12lead (PR, P duration, QRS
duration and QT fused across delineators with oset.generic.statistics.fusion_blue) against a reference, on its
training records only, and write them as JSON in oset/data.

    python -m benchmarks.ecg_fiducial_points.features_calibrate [--reference 12sl|cardiologists] [--workers N]
                                                       [--limit N] [--from-values FILE] [--out FILE]

The training values are written next to each calibration (oset/data/ecg_features_12lead_fusion_<reference>_
training_values.json): the databases and records of the training units, the reference intervals and every method's
intervals (ms; null where not given), in unit order; the file records the datasets, the split lists and the OSET commit (its `provenance` field).
With --from-values FILE no record is read and the calibration is refitted from the stored values; it reproduces the
calibration written with them exactly.

1. The methods: the delineators of the point fusion of the same reference (the "methods" of
   oset/data/ecg_delineate_fusion_bayes_<reference>.json: the per-beat median, named "ours" there, the wavedet reimplementation
   and the third configurations), each run by oset.ecg.delineation.ecg_delineate_12lead(x, fs, leads,
   **oset.ecg.features.ecg_features_12lead.method_kwargs(its calibrated parameters)) (``_run_methods``), and the
   default features ("default": ecg_delineate_12lead(x, fs, leads, bayes_reference=<reference>), the benchmarks'
   "Fused points (OSET)"). A method's interval is read from its global points
   (oset.ecg.features.ecg_features_12lead.method_intervals).
2. The training units (the tuning lists of config/splits/; no validation or test record is read):
   * "12sl": the 400 PTB-XL tuning records (ptbxl_legacy "tune"), one unit per record, against GE 12SL's global
     intervals of PTB-XL+ (12sl_features.csv; a 0 is "not measured");
   * "cardiologists": the LUDB tuning half (ludb "tune", 500 Hz), one unit per record, the reference interval being
     the median over the record's reference beats (benchmarks.ecg_fiducial_points.scoring.ludb_reference: the earliest
     onset and latest end over the 12 leads) of each beat's interval; and the QTDB tuning half (qtdb "tune",
     250 Hz, two leads), processed in the overlap-and-discard windows of the delineation benchmarks over the span
     of the annotated beats; one unit per record: each method's interval the median over the windows that hold
     q1c beats in their core, the reference the median over those beats (annotator q1c). Every database thus
     gives one unit per record, so no record weighs more than another.
3. The fit of each interval (fusion_blue_fit): the errors (method - reference) of the units where the reference
   gives the interval; robust bias and SD, the covariance when there are enough units; the SD floor is the sampling
   floor of an interval against a quantized reference, Ts / sqrt(3) at the lowest sampling rate of the training
   data (benchmarks.common.stats.FLOOR_DIV_INTERVAL).

Revision History:
    2026: First release (ecg-diagnosis migration, step 4b)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import json
import platform
import sys
import warnings

import numpy as np
import scipy

from benchmarks.common import config, data, metadata, runner, windows
from benchmarks.common.stats import FLOOR_DIV_INTERVAL, MS_PER_S
from benchmarks.ecg_fiducial_points.scoring import ludb_reference, qtdb_reference, sl_table

REFERENCES = ("12sl", "cardiologists")
CAL_DIR = data.NEW / "python" / "src" / "oset" / "data"
POINT_CAL = {r: CAL_DIR / f"ecg_delineate_fusion_bayes_{r}.json" for r in REFERENCES}
OUT = {r: CAL_DIR / f"ecg_features_12lead_fusion_{r}.json" for r in REFERENCES}
VALUES = {r: CAL_DIR / f"ecg_features_12lead_fusion_{r}_training_values.json" for r in REFERENCES}
VALUES_LAYOUT = 1               # version of the layout of the training-values file
SCHEMA_VERSION = 1              # version of the calibration layout (ecg_features_12lead.CALIBRATION_SCHEMA)
SCRIPT_VERSION = "1.0"
STAGE_VERSION = 2               # version of the cached per-record outputs of this script
QTDB_ANNOTATOR = "q1c"          # the first cardiologist of QTDB, the benchmark's reference
#: the reference points of each fused interval (the delineator's point names)
REF_POINTS = {"PR_interval_ms": ("p_onset", "qrs_onset"), "P_dur_ms": ("p_onset", "p_offset"),
              "QRS_dur_ms": ("qrs_onset", "qrs_offset"), "QT_interval_ms": ("qrs_onset", "t_offset")}
#: 12SL's column of each fused interval (benchmarks.ecg_fiducial_points.scoring.SL_COLUMNS keys)
SL_KEYS = {"PR_interval_ms": "PR", "P_dur_ms": "Pdur", "QRS_dur_ms": "QRSdur", "QT_interval_ms": "QT"}
DATASET = {"12sl": "PTB-XL 1.0.3 (500 Hz records) with GE 12SL's global intervals of PTB-XL+ 1.0.1",
           "cardiologists": "LUDB 1.0.1 (the cardiologists' marks across the 12 leads, 500 Hz) and the QT Database "
                            "1.0.0 (annotator q1c, 250 Hz, two leads)"}
SPLIT = {"12sl": "benchmarks/config/splits/ptbxl_legacy.json 'tune' (400 records; the list of "
                 "benchmarks/config/sources/ptbxl_tune_ids.json, on which the point fusion is fitted)",
         "cardiologists": "benchmarks/config/splits/ludb.json 'tune' (100 records) and qtdb.json 'tune' (52 records)"}
DESCRIPTION = ("Calibration of the fused features of oset.ecg.features.ecg_features_12lead (PR, P duration, QRS "
               "duration and QT fused across delineators with oset.generic.statistics.fusion_blue) against {ref}, "
               "on the training records only ({split}); one generic calibration (fusion_blue_fit schema) per "
               "interval, aggregate parameters only. Fitted by benchmarks/ecg-fiducial-points/features_calibrate.py from the "
               "training values stored next to it in {values}; the fit reproduces this calibration exactly from "
               "them (--from-values). The methods are those of the point fusion of the same reference "
               "({point_cal}).")
REF_TEXT = {"12sl": "GE 12SL's global intervals (PTB-XL+)",
            "cardiologists": "the cardiologists' marks (LUDB across the 12 leads; QTDB q1c)"}


def _kwargs(spec):
    from oset.ecg.features.ecg_features_12lead import method_kwargs
    return method_kwargs(spec)


def _run_methods(x, fs, names, methods, reference):
    """{method: {interval: ms}} of every method on one ECG, and "default": the intervals of the default features
    (the global points of ecg_delineate_12lead's default fusion calibrated to `reference`)."""
    from oset.ecg.delineation import ecg_delineate_12lead
    from oset.ecg.features.ecg_features_12lead import FUSED_INTERVALS, method_intervals
    out = {}
    for m, spec in [("default", {"bayes_reference": reference}), *methods.items()]:
        kw = spec if m == "default" else _kwargs(spec)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")     # the point fusion at 250 Hz warns (calibrated at 500 Hz)
                out[m] = method_intervals(ecg_delineate_12lead(x, fs, names, **kw), fs)
        except Exception as e:  # noqa: BLE001 - a method that fails on this record gives no interval
            out[m] = dict.fromkeys(FUSED_INTERVALS, None)
            out.setdefault("_failed", {})[m] = repr(e)[:200]
    return {m: ({q: (None if v is None or not np.isfinite(v) else float(v)) for q, v in iv.items()}
                if m != "_failed" else iv) for m, iv in out.items()}


def _median_interval(beats, a, b, fs):
    """Median over the beats having both points of the interval b - a (ms); None without such a beat."""
    v = [(bt[b] - bt[a]) * MS_PER_S / fs for bt in beats if bt.get(a) is not None and bt.get(b) is not None]
    return float(np.median(v)) if v else None


def ptbxl_units(eid, methods, reference):
    """The unit of PTB-XL record `eid`: its methods' intervals and 12SL's."""
    try:
        path = data.db_dir("ptbxl") / "records500" / f"{int(eid) // 1000 * 1000:05d}" / f"{int(eid):05d}_hr"
        x, fs, names = data.read_signals(path)
        x = np.asarray(x, float) * data.UV_PER_MV
        vals = _run_methods(x, float(fs), names, methods, reference)
        sl = sl_table().get(int(eid), {})
        ref = {q: sl.get(k) for q, k in SL_KEYS.items()}
        return [{"db": "ptbxl", "rec": str(eid), "unit": 0, "fs": float(fs), "ref": ref, "values": vals}]
    except Exception as e:  # noqa: BLE001
        return [{"db": "ptbxl", "rec": str(eid), "error": repr(e)[:200]}]


def ludb_units(rec, methods, reference):
    """The unit of LUDB record `rec`: its methods' intervals and the median of the cardiologists' across-lead beat
    intervals."""
    try:
        x, fs, names = data.read_record("ludb", rec)
        vals = _run_methods(x, fs, names, methods, reference)
        beats = [b["across"] for b in ludb_reference(rec, fs)]
        ref = {q: _median_interval(beats, a, b, fs) for q, (a, b) in REF_POINTS.items()}
        return [{"db": "ludb", "rec": str(rec), "unit": 0, "fs": fs, "ref": ref, "values": vals}]
    except Exception as e:  # noqa: BLE001
        return [{"db": "ludb", "rec": str(rec), "error": repr(e)[:200]}]


def qtdb_units(rec, methods, reference):
    """The windows of QTDB record `rec` (those of the delineation benchmarks, over the span of the annotated beats)
    that hold q1c beats in their core: each window's method intervals and the intervals of those beats (one unit
    per record is made of them by `record_unit`)."""
    from benchmarks.ecg_fiducial_points.raw import qtdb_span
    try:
        x, fs, names = data.read_record("qtdb", rec)
        p = config.protocol()
        lo, hi = qtdb_span(rec, fs, x.shape[1])
        if hi - lo <= p["window_s"] * fs * (1 + windows.TAIL_FRACTION):
            wins = [(lo, hi, lo, hi)]
        else:
            wins = windows.windows(x.shape[1], fs, p["window_s"], p["window_overlap_s"], lo, hi)
        beats = qtdb_reference(rec, QTDB_ANNOTATOR)
        out = []
        for i, (s, e, c0, c1) in enumerate(wins):
            core = [b for b in beats if c0 <= b["r"] < c1]
            if not core:
                continue
            ref_beats = {q: [(bt[b] - bt[a]) * MS_PER_S / fs for bt in core if bt.get(a) is not None
                             and bt.get(b) is not None] for q, (a, b) in REF_POINTS.items()}
            vals = _run_methods(x[:, s:e], fs, names, methods, reference)
            out.append({"db": "qtdb", "rec": str(rec), "unit": i, "fs": fs, "ref_beats": ref_beats, "values": vals})
        return out
    except Exception as e:  # noqa: BLE001
        return [{"db": "qtdb", "rec": str(rec), "error": repr(e)[:200]}]


def _median(v):
    v = [x for x in v if x is not None]
    return float(np.median(v)) if v else None


def record_unit(wins):
    """One unit of a QTDB record from its windows: each method's interval the median over the windows that give
    it, the reference the median over all the q1c beats of those windows."""
    w0 = wins[0]
    methods = [m for m in w0["values"] if not m.startswith("_")]
    values = {m: {q: _median([w["values"][m][q] for w in wins]) for q in REF_POINTS} for m in methods}
    ref = {q: _median([v for w in wins for v in w["ref_beats"][q]]) for q in REF_POINTS}
    return {"db": w0["db"], "rec": w0["rec"], "unit": 0, "fs": w0["fs"], "ref": ref, "values": values,
            "windows": len(wins)}


UNITS = {"ptbxl": ptbxl_units, "ludb": ludb_units, "qtdb": qtdb_units}


def _cached_units(rec, db, methods, reference, use_cache):
    """The units of one record (cached per database, reference and record, keyed by the code, this stage's version
    and the methods)."""
    tag = runner.cache_key(methods, reference, STAGE_VERSION)
    return runner.cached("features", db, f"{reference}_{tag}", rec,
                         lambda: {"units": UNITS[db](rec, methods, reference)}, use_cache)["units"]


def collect(db, records, methods, reference, workers, use_cache=True):
    """The units of `records` of `db` (a flat list, record order kept) and the records that failed."""
    res = runner.pmap(_cached_units, records, (db, methods, reference, use_cache), workers, label=f"{db} {reference}")
    units, failed = [], []
    for r in res:
        if any("error" in u for u in r):
            failed += [u for u in r if "error" in u]
        elif db == "qtdb" and r:
            units.append(record_unit(r))
        else:
            units += r
    return units, failed


def point_methods(reference):
    """The methods of the point fusion of `reference` (their stored parameters)."""
    return json.loads(POINT_CAL[reference].read_text())["references"][reference]["methods"]


def training_values(reference, workers, limit, use_cache=True):
    """The training values of `reference`, in the layout of the values file."""
    methods = point_methods(reference)
    if reference == "12sl":
        parts = [("ptbxl", config.split("ptbxl_legacy")["lists"]["tune"])]
    else:
        parts = [("ludb", config.split("ludb")["lists"]["tune"]), ("qtdb", config.split("qtdb")["lists"]["tune"])]
    units, failed = [], []
    for db, recs in parts:
        u, f = collect(db, [str(r) for r in recs][:limit], methods, reference, workers, use_cache)
        units += u
        failed += f
    if not units:
        raise ValueError(f"no training unit; first error: {failed[0]['error'] if failed else None}")
    return {"layout_version": VALUES_LAYOUT, "reference": reference, "units": "ms",
            "methods": methods, "intervals": list(REF_POINTS), "provenance": _provenance(reference),
            "fs_hz": sorted({u["fs"] for u in units}),
            "failed": [{"db": f["db"], "rec": f["rec"], "error": f["error"]} for f in failed],
            "method_failures": [{"db": u["db"], "rec": u["rec"], "failed": u["values"]["_failed"]} for u in units
                                if "_failed" in u["values"]],
            "databases": [u["db"] for u in units], "records": [u["rec"] for u in units],
            "ref": {q: [u["ref"][q] for u in units] for q in REF_POINTS},
            "values": {m: {q: [u["values"][m][q] for u in units] for q in REF_POINTS} for m in methods}}


def _provenance(reference):
    """The dataset, split and OSET commit recorded with the values (the `provenance` field): oset_commit is the commit whose code produced them (HEAD), marked "+dirty" when
    python/src or benchmarks have uncommitted changes other than package data and results (a calibration written
    by an earlier run is not code)."""
    h, _ = metadata.oset_commit()
    st = metadata._git("status", "--porcelain", "--", "python/src", "benchmarks") or ""
    dirty = [ln for ln in st.splitlines() if ln and "python/src/oset/data/" not in ln and "/results/" not in ln]
    return {"dataset": DATASET[reference], "split": SPLIT[reference], "oset_commit": h + ("+dirty" if dirty else ""),
            "numpy": np.__version__, "scipy": scipy.__version__, "python": platform.python_version()}


def fit(tv):
    """The feature calibration fitted from the training values `tv` (the layout of the values file)."""
    from oset.generic.statistics import fusion_blue_fit
    ref = tv["reference"]
    names = list(tv["methods"])
    floor = (MS_PER_S / min(tv["fs_hz"])) / FLOOR_DIV_INTERVAL     # ms: Ts / sqrt(3) at the lowest rate
    prov = {k: tv["provenance"][k] for k in ("dataset", "split", "oset_commit")}
    quantities = {}
    for q in tv["intervals"]:
        # The units where the reference gives the interval; a method without it is NaN there.
        keep = [i for i, r in enumerate(tv["ref"][q]) if r is not None]
        E = np.array([[np.nan if tv["values"][m][q][i] is None else tv["values"][m][q][i] - tv["ref"][q][i]
                       for m in names] for i in keep], float)
        quantities[q] = fusion_blue_fit(E, names, sd_floor=floor, quantity=q, units="ms", reference=REF_TEXT[ref],
                                        provenance=prov)
    return {"schema_version": SCHEMA_VERSION, "reference": ref, "fs_hz": tv["fs_hz"],
            "description": DESCRIPTION.format(ref=REF_TEXT[ref], split=SPLIT[ref], values=VALUES[ref].name,
                                              point_cal=POINT_CAL[ref].name),
            "source": "OSET benchmarks/ecg-fiducial-points/features_calibrate.py", "script_version": SCRIPT_VERSION,
            "sd_floor_ms": floor, "n_units": len(tv["records"]),
            "provenance": dict(tv["provenance"]), "methods": tv["methods"], "quantities": quantities}


def _dump(obj, path, compact=False):
    with open(path, "w") as fh:
        if compact:
            json.dump(obj, fh, allow_nan=False, separators=(",", ":"))
        else:
            json.dump(obj, fh, indent=1, allow_nan=False)
        fh.write("\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reference", choices=REFERENCES, default="12sl")
    ap.add_argument("--workers", type=int, default=runner.DEFAULT_WORKERS)
    ap.add_argument("--limit", type=int, default=None, help="only the first N records of each list (a quick check)")
    ap.add_argument("--from-values", default=None, help="refit from this training-values JSON (no record is read)")
    ap.add_argument("--out", default=None, help="calibration JSON to write (default: the shipped one)")
    ap.add_argument("--values-out", default=None, help="training values JSON to write (default: next to it)")
    ap.add_argument("--no-cache", action="store_true")
    a = ap.parse_args(argv)
    ref = a.reference
    if a.from_values:
        with open(a.from_values) as fh:
            tv = json.load(fh)
    else:
        tv = training_values(ref, a.workers, a.limit, not a.no_cache)
        _dump(tv, a.values_out or VALUES[ref], compact=True)
    cal = fit(tv)
    _dump(cal, a.out or OUT[ref])
    for q, c in cal["quantities"].items():
        print(q, c["mode"], "n", c["n_records"], "bias", [round(b, 2) if b is not None else None for b in c["bias"]],
              "sd", [round(s, 2) if s is not None else None for s in c["sd"]], file=sys.stderr)
    return cal


if __name__ == "__main__":
    main()
