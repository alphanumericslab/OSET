"""Fit the calibration of the Bayesian fusion of delineators (oset.ecg.delineation.ecg_delineate_fusion_bayes)
against a reference, "12sl" or "cardiologists", and write it as a JSON file.

    python benchmarks/ecg-fiducial-points/bayes_calibrate.py [--reference 12sl|cardiologists] [--out FILE] [--methods FILE]
                                                     [--errors-out FILE] [--from-errors FILE]
                                                     [--workers N] [--limit N] [--evaluate [--split NAME]]

The training errors are written next to the calibration (--errors-out, default
oset/data/ecg_delineate_fusion_bayes_<reference>_training_errors.json): one error per record, method and point (ms),
in the record order of the fit, with the alignment of 12SL; the file records the dataset, the split and the OSET commit (its `provenance` field). With
--from-errors FILE no record is read: the calibration is refitted from a stored errors file, and reproduces the
calibration written with it exactly.

With --evaluate nothing is fitted: the fusion with the calibration given by --methods (default the shipped one) is
run on records not used for the fit (--split: 12sl "test" (default; config/splits/ptbxl_legacy.json, 500 records
drawn patient-wise; spent since 2026-12-20, see benchmarks/PROTOCOL.md) or "validation" (the 500 PTB-XL records of config/sources/ptbxl_heldout_ids.json);
cardiologists: the LUDB half not used for the fit, config/splits/ludb.json "validation", since LUDB has no fresh
test list), and the errors of the fused points and of the per-beat median ("ours" in the calibration files) against the reference are summarized (n, mean, SD,
robust SD, RMS; ms), to set against the in-sample fused_sd_ms of the calibration.

Data (read in place, never copied): the data root is $OSET_DATA_ROOT, or datasets/test-data of the repository
when the variable is not set. Under it:
    ptb-xl/records500/<NNNNN>/<ecg_id>_hr.{hea,dat}            PTB-XL 1.0.3
    ptb-xl-plus/features/12sl_features.csv                     PTB-XL+ 1.0.1, GE 12SL's features
    ludb/1.0.1/RECORDS, ludb/1.0.1/data/<n>.{hea,dat,i,...,v6} LUDB 1.0.1, with the annotations

1. The methods: the configurations of ecg_delineate_12lead stored under "methods" of the calibration given by
   --methods (default the shipped calibration of the reference): the per-beat median (the method named "ours" in
   the calibration files: fiducial_source "per_beat_median", the benchmarks' "Per-beat median (OSET)"), the wavedet
   port ("wavedet", ecg-kit) and, per wave (P, QRS, T), one third configuration, chosen by the delineation
   benchmark on the reference's tuning data. Every method is run as
   oset.ecg.delineation.ecg_delineate_12lead(x, fs, leads, **its stored parameters) (``_kwargs``); --evaluate runs
   "ours" (fiducial_source "per_beat_median") and "fused" (fiducial_source "bayes", bayes_reference, bayes_calibration)
   the same way.
2. The training errors, one value per record and point:
   * "12sl": the 400 PTB-XL tuning records (config/sources/ptbxl_tune_ids.json): each method's global points (ms from its aligned
     R peak) against 12SL's global points put on our time axis at the R peak: 12SL's QRS onset is our R peak in the
     lead where 12SL's R wave is largest, minus 12SL's R-peak time in that lead. The alignment noise is measured with
     the lead of the second largest R wave.
   * "unig" (benchmark-only, benchmarks.ecg_fiducial_points.ptbxl_unig.refit_unig; never shipped): the 12SL procedure
     with Uni-G's global points (PTB-XL+ unig_features.csv; its P points void where Uni-G found no P wave, as
     benchmarks.ecg_fiducial_points.scoring.unig_table) in place of 12SL's, and the alignment of the ptbxl_unig
     benchmark in place of 12SL's R-peak time (Uni-G gives none per lead): Uni-G's points lie on its median beat
     (median_beats/unig), put on our axis by the lag that maximizes the correlation of the "ours" average beat with
     it, summed over the common leads (benchmarks.ecg_fiducial_points.export.median_alignment). The methods and third
     methods are those of the shipped 12SL calibration (``fit_calibration``'s `source_reference`).
   * "cardiologists": the LUDB tuning half (the records sorted by name, shuffled with numpy default_rng(96), the
     first half): every detected beat matched to the cardiologists' waves (a QRS peak within 60 ms of its R peak in
     any lead), the reference points across the 12 leads (QRS: the earliest onset and latest end over the leads; P:
     the waves peaking within 400 ms before the QRS onset and within 60 ms of the latest P peak; T: the waves peaking
     within 600 ms after the QRS end and within 80 ms of the earliest T peak; the earliest onset and latest end); the
     error of each beat's point (ms), the median over the record's beats. Only the records all methods delineate.
3. The fit of every point (ecg_delineate_fusion_bayes_fit, on the generic oset.generic.statistics.fusion_blue_fit):
   robust bias and SD, the covariance when there are enough records, the non-negative minimum-variance weights.
   Only aggregate values are written.

The OSET API is the only toolbox code used (LUDB's annotation files are read by `read_annotations` below, the WFDB
MIT format).

Revision History:
    2026: First release (ecg-diagnosis project, tools/bayes_calibrate.py and tools/physionet_check.py, R104)
    2026: Moved to OSET (step 2 of the migration), with --reference, --evaluate and the calibration metadata
    2026: The tuning and held-out ids are read from config/sources/ (the duplicates in delineation/ removed)
    2026: The fit goes through the generic fusion_blue_fit (step 4a); the written calibration is unchanged
    2026: The training errors are written next to the calibration (with the OSET commit, dataset and split) and can
          be refitted (--from-errors); --evaluate scores the legacy PTB-XL test list by default (step 4b; that list is spent since 2026-12-20)
    2026: Records read with WFDB-x (wfdb-x) instead of OSET's archived read_samp and wfdb_desc; same values
    2026: Physical units left to WFDB-x (read_record(physical=True)); the hand-written ADC conversion removed
    2026: read_wfdb names an unnamed signal ECG1, ECG2, ... (as benchmarks/common/data.py), not WFDB's default
          "record <name>, signal <i>"
    2026: WFDB-x loaded through oset._optional.require_wfdbx (optional dependency, actionable ImportError)
    2026: reference "unig" (Uni-G, PTB-XL+), for the benchmark-only calibration of
          benchmarks.ecg_fiducial_points.ptbxl_unig.refit_unig (the 12SL procedure, the median-beat alignment)
    2026: training_errors takes the records to fit on (the LUDB cross-fitting, benchmarks.ecg_fiducial_points.ludb_crossfit;
          the PTB-XL refit, benchmarks.ecg_fiducial_points.ptbxl_12sl.refit_12sl);
          moved with the benchmarks to benchmarks/ecg-fiducial-points/ (the shipped calibrations keep the path they were
          fitted under)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import csv
import json
import multiprocessing as mp
import os
import platform
import subprocess
import time
from pathlib import Path

import numpy as np
import scipy

from oset._compat import mround
from oset._optional import require_wfdbx
from oset.ecg.delineation import ecg_delineate_12lead, ecg_delineate_fusion_bayes_fit

HERE = Path(__file__).resolve().parent
NEW = HERE.parents[1]
DATA_ROOT = Path(os.environ.get("OSET_DATA_ROOT", NEW / "datasets" / "test-data"))
PTBXL = DATA_ROOT / "ptb-xl"
SL_FEATURES = DATA_ROOT / "ptb-xl-plus" / "features" / "12sl_features.csv"
LUDB = DATA_ROOT / "ludb" / "1.0.1"
TUNE_IDS = HERE.parent / "config" / "sources" / "ptbxl_tune_ids.json"
HELDOUT_IDS = HERE.parent / "config" / "sources" / "ptbxl_heldout_ids.json"
SPLITS = HERE.parent / "config" / "splits"
SCRIPT_VERSION = "1.3"          # version of this script, written into the calibration
SCHEMA_VERSION = 1              # version of the calibration layout (ecg_delineate_fusion_bayes.SCHEMA_VERSION)
CAL_DIR = NEW / "python" / "src" / "oset" / "data"
DEFAULT_CAL = {ref: CAL_DIR / f"ecg_delineate_fusion_bayes_{ref}.json" for ref in ("12sl", "cardiologists")}
DEFAULT_ERRORS = {ref: CAL_DIR / f"ecg_delineate_fusion_bayes_{ref}_training_errors.json"
                  for ref in ("12sl", "cardiologists")}
ERRORS_LAYOUT = 1               # version of the layout of the training-errors file
#: the training data of each reference, as recorded (dataset and split) in the `provenance` field of the calibration and of its errors
DATASET = {"12sl": "PTB-XL 1.0.3 (500 Hz records) with GE 12SL's global points of PTB-XL+ 1.0.1",
           "unig": "PTB-XL 1.0.3 (500 Hz records) with Uni-G's global points and median beats of PTB-XL+ 1.0.1",
           "cardiologists": "LUDB 1.0.1 (the cardiologists' marks taken across the 12 leads)"}
SPLIT = {"12sl": "benchmarks/config/sources/ptbxl_tune_ids.json (400 records; ptbxl_legacy 'tune')",
         "unig": "the records given to training_errors (benchmarks.ecg_fiducial_points.ptbxl_unig.refit_unig: "
                 "config/protocol.json, refit_unig)",
         "cardiologists": "LUDB tuning half: RECORDS names sorted, permuted with numpy default_rng(96), the first 100 "
                          "(ludb 'tune')"}
#: the description written into each calibration
DESCRIPTION = {
    "12sl": "Calibration of oset.ecg.delineation.ecg_delineate_fusion_bayes against GE 12SL's global points (PTB-XL+ "
            "12sl_features.csv) on the 400 PTB-XL tuning records only (benchmarks/config/sources/ptbxl_tune_ids.json, "
            "the ptbxl_legacy 'tune' list); aggregate parameters only (biases, SDs, covariances, weights). Fitted by "
            "benchmarks/ecg-fiducial-points/bayes_calibrate.py from the training errors of the delineators at oset_commit, "
            "stored next to it in "
            "ecg_delineate_fusion_bayes_12sl_training_errors.json; the fit reproduces this calibration exactly from "
            "them (bayes_calibrate.py --from-errors). The methods, and the third method per wave, are those chosen "
            "by the ecg-diagnosis delineation benchmark (R104, R107; ecg-diagnosis 6f4ef07; kept, ecg-diagnosis "
            "RQ-945).",
    "unig": "Benchmark-only calibration of oset.ecg.delineation.ecg_delineate_fusion_bayes against Uni-G's global points "
            "(University of Glasgow program; PTB-XL+ unig_features.csv, the points put on our axis by the median-beat "
            "alignment with Uni-G's median beats) on the PTB-XL v2 training pool (config/protocol.json, refit_unig); "
            "aggregate parameters only (biases, SDs, covariances, weights). Fitted by "
            "benchmarks.ecg_fiducial_points.ptbxl_unig.refit_unig (bayes_calibrate.py, reference 'unig') from the "
            "training errors stored next to it, with the methods and third methods of the shipped 12SL calibration. "
            "Not shipped: written under the benchmark's results folder, never under python/src.",
    "cardiologists": "Calibration of oset.ecg.delineation.ecg_delineate_fusion_bayes against the cardiologists' "
                     "across-lead marks of LUDB on its tuning half only (the RECORDS names sorted, permuted with "
                     "numpy default_rng(96), the first 100; ludb 'tune'); aggregate parameters only (biases, SDs, "
                     "covariances, weights). Fitted by benchmarks/ecg-fiducial-points/bayes_calibrate.py --reference "
                     "cardiologists from the training errors of the delineators at oset_commit, stored next to "
                     "it in ecg_delineate_fusion_bayes_cardiologists_training_errors.json; the fit reproduces this "
                     "calibration exactly from them (bayes_calibrate.py --from-errors). The methods, and the third "
                     "method per wave, are those chosen by the ecg-diagnosis delineation benchmark (R104; "
                     "ecg-diagnosis 6f4ef07; kept, ecg-diagnosis RQ-945)."}
POINTS = ("p_onset", "p_offset", "qrs_onset", "qrs_offset", "t_offset")
FIDUCIAL = {"p_onset": "Pon", "p_offset": "Poff", "qrs_onset": "QRSon", "qrs_offset": "QRSoff", "t_offset": "Toff"}
WAVES = {"P": ("p_onset", "p_offset"), "QRS": ("qrs_onset", "qrs_offset"), "T": ("t_offset",)}
SL = {"p_onset": "P_On_Global", "p_offset": "P_Off_Global", "qrs_onset": "QRS_On_Global",
      "qrs_offset": "QRS_Off_Global", "t_offset": "T_Off_Global"}
LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")
LUDB_LEADS = ("i", "ii", "iii", "avr", "avl", "avf", "v1", "v2", "v3", "v4", "v5", "v6")   # annotation files
UV_PER_MV = 1000.0              # uV per mV
ERROR_CHARS = 200               # characters: the error message kept per record
MAD_TO_SD = 1.4826              # unitless: median absolute deviation -> SD of a normal distribution
ALIGN_LARGE_MS = 4              # ms: an alignment difference counted as large
HUNDRED = 100.0                 # 1/ms: 0.01 ms is the resolution of the evaluation tables
# the params a method spec may set: the internal names of the calibration's "methods" (delineator =
# ecg_delineate_12lead's delineator_params), and those of the fusion for --evaluate
SPEC_KEYS = ("fiducial_source", "delineator", "wavedet_params", "avg_kind", "bayes_reference", "bayes_calibration")
SPLIT_SEED = 96                 # unitless: seed of the random tune/test split of the LUDB records
LUDB_QRS_MATCH_S = 0.06         # s: an annotated QRS peak within this of our R peak belongs to the beat
LUDB_P_SEARCH_S = 0.4           # s: P peaks are searched this far before the QRS onset
LUDB_P_GROUP_S = 0.06           # s: P peaks of different leads within this of the latest are one P wave
LUDB_T_SEARCH_S = 0.6           # s: T peaks are searched this far after the QRS end
LUDB_T_GROUP_S = 0.08           # s: T peaks of different leads within this of the earliest are one T wave
BEAT_MATCH_MS = 60.0            # ms: an annotated beat is scored against the nearest detected beat within this
# WFDB MIT annotation format: codes of the special words and of the symbols LUDB uses
ANN_SKIP, ANN_NUM, ANN_SUB, ANN_CHN, ANN_AUX = 59, 60, 61, 62, 63
ANN_CODE_BITS = 10              # bits: the time increment of an annotation word (the code is in the upper 6)
ANN_SYMBOLS = {1: "N", 24: "p", 27: "t", 28: "u", 39: "(", 40: ")"}


def _r2(x):
    """x (ms) rounded half away from zero (MATLAB round) to 0.01 ms, for the evaluation tables."""
    return float(mround(float(x) * HUNDRED)) / HUNDRED


def _f(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def _kwargs(spec):
    bad = set(spec) - set(SPEC_KEYS)
    if bad:
        raise ValueError(f"method spec: unsupported params {sorted(bad)}")
    kw = dict(spec)
    if "delineator" in kw:
        kw["delineator_params"] = kw.pop("delineator")
    return kw


def read_wfdb(path):
    """(ecg in uV, leads x samples; fs; lead names) of a WFDB record in mV, read with WFDB-x in physical units
    (``wfdbx.read_record(path, physical=True)``: invalid samples NaN; an uncalibrated signal raises a ValueError).
    A signal the header leaves unnamed (WFDB's default name "record <name>, signal <i>") is ECG1, ECG2, ... (as
    benchmarks/common/data.py). WFDB-x is optional: pip install -e "python[wfdb-x]"."""
    wfdbx = require_wfdbx("bayes_calibrate (read_wfdb)")
    rec = wfdbx.read_record(str(path), physical=True, checksum_warning=False)
    names = [s.desc if s.desc != f"record {rec.name}, signal {i}" else f"ECG{i + 1}"
             for i, s in enumerate(rec.siginfo)]
    return np.asarray(rec.signals).T * UV_PER_MV, float(rec.fs), names


def read_annotations(path):
    """(0-based samples, symbols) of a WFDB annotation file in the MIT format (16-bit little-endian words)."""
    w = np.fromfile(path, dtype="<u2")
    t, i, samples, symbols = 0, 0, [], []
    while i < w.size:
        code, v = int(w[i]) >> ANN_CODE_BITS, int(w[i]) & ((1 << ANN_CODE_BITS) - 1)
        i += 1
        if code == 0 and v == 0:
            break
        if code == ANN_SKIP:            # a 32-bit interval in the next two words, high word first
            t += (int(w[i]) << 16) | int(w[i + 1])
            i += 2
        elif code in (ANN_NUM, ANN_SUB, ANN_CHN):
            pass
        elif code == ANN_AUX:           # v bytes of text, padded to an even count
            i += (v + 1) // 2
        else:
            t += v
            samples.append(t)
            symbols.append(ANN_SYMBOLS.get(code, str(code)))
    return np.asarray(samples, dtype=int), symbols


def ptbxl_one(task):
    """Training errors (ms) of every method on one PTB-XL record against 12SL; task = (ecg_id, methods, 12SL row)
    or (ecg_id, methods, Uni-G points, "unig"): ``ptbxl_one_unig``. A record that fails gets "error" and is left out
    of the fit."""
    if len(task) == 4 and task[3] == "unig":
        return ptbxl_one_unig(task[:3])
    eid, methods, sl = task
    out = {"rec": eid, "methods": {}}
    try:
        x, fs, names = read_wfdb(PTBXL / "records500" / f"{eid // 1000 * 1000:05d}" / f"{eid:05d}_hr")
        out["fs"] = fs
        ms = 1000.0 / fs
        # Each method's global points, in ms from its own aligned R peak.
        for name, spec in methods.items():
            res = ecg_delineate_12lead(x, fs, names, **_kwargs(spec))
            g, r = res["global_points"], res["avg_center"]
            out["methods"][name] = {k: (None if r is None or not np.isfinite(g[FIDUCIAL[k]]) else
                                        (int(g[FIDUCIAL[k]]) - int(r)) * ms) for k in POINTS}
            # 12SL's points lie on 12SL's own median beat: they are put on our axis at the R peak, which anchors
            # better than any boundary (an alignment error then gives a bias, not a larger variance). The lead of
            # the largest 12SL R wave aligns; the second largest measures the alignment noise.
            if name == "ours":
                amps = sorted(((_f(sl.get(f"R_Amp_{lead}")) or -1.0, lead) for lead in LEADS), reverse=True)
                q0, q1 = g["QRSon"], g["QRSoff"]
                al = []
                for _, lead in amps[:2]:
                    rpt = _f(sl.get(f"R_PeakTime_{lead}"))
                    if rpt is None or not np.isfinite(q0) or not np.isfinite(q1) or lead not in res["leads"]:
                        al.append(None)
                        continue
                    seg = res["avg_beat"][res["leads"].index(lead)][int(q0):int(q1) + 1]
                    rl = (int(q0) + int(np.argmax(seg)) - int(r)) * ms
                    al.append(rl - rpt)         # 12SL's QRS onset on our axis (ms from our R peak)
                out["align_ms"] = al
        # 12SL's global points on our axis, and each method's error against them.
        on12 = _f(sl.get("QRS_On_Global"))
        a0 = (out.get("align_ms") or [None])[0]
        ref = {k: (None if a0 is None or on12 is None or _f(sl.get(v)) is None else a0 + _f(sl.get(v)) - on12)
               for k, v in SL.items()}
        out["errors"] = {m: {k: (None if e.get(k) is None or ref.get(k) is None else e[k] - ref[k]) for k in POINTS}
                         for m, e in out["methods"].items()}
    except Exception as e:      # noqa: BLE001 - a record that fails is left out and reported
        out["error"] = repr(e)[:ERROR_CHARS]
    return out


def ptbxl_one_unig(task):
    """Training errors (ms) of every method on one PTB-XL record against Uni-G; task = (ecg_id, methods, Uni-G's
    points {point: ms on its median beat, or None}). Each method's global points are in ms from its own R peak (as
    against 12SL); Uni-G's are put on that axis by the median-beat alignment of the "ours" average beat
    (export.unig_alignment, the alignment of the ptbxl_unig benchmark): reference = Uni-G point - the position of
    our R on Uni-G's median beat. "align_ms" is [that position (ms), the correlation]."""
    from benchmarks.ecg_fiducial_points import export
    eid, methods, ug = task
    out = {"rec": eid, "methods": {}}
    try:
        x, fs, names = read_wfdb(PTBXL / "records500" / f"{eid // 1000 * 1000:05d}" / f"{eid:05d}_hr")
        out["fs"] = fs
        ms = 1000.0 / fs
        off = None
        for name, spec in methods.items():
            res = ecg_delineate_12lead(x, fs, names, **_kwargs(spec))
            g, r = res["global_points"], res["avg_center"]
            out["methods"][name] = {k: (None if r is None or not np.isfinite(g[FIDUCIAL[k]]) else
                                        (int(g[FIDUCIAL[k]]) - int(r)) * ms) for k in POINTS}
            if name == "ours":
                off, corr = export.unig_alignment(eid, res["avg_beat"], r, list(res["leads"]), fs)
                if corr is None or not np.isfinite(corr):
                    off, corr = None, None
                out["align_ms"] = [off, corr]
        ref = {k: (None if off is None or ug.get(k) is None else ug[k] - off) for k in POINTS}
        out["errors"] = {m: {k: (None if e.get(k) is None or ref.get(k) is None else e[k] - ref[k]) for k in POINTS}
                         for m, e in out["methods"].items()}
    except Exception as e:      # noqa: BLE001 - a record that fails is left out and reported
        out["error"] = repr(e)[:ERROR_CHARS]
    return out


def ptbxl_tasks(methods, limit, ids_file=TUNE_IDS, ref="12sl"):
    """The tasks of ptbxl_one for the records of `ids_file` (a JSON list of {"ecg_id": ...}, or a list of ids; the
    first `limit` when given), against `ref` ("12sl", or "unig": Uni-G's points, scoring.unig_table)."""
    if isinstance(ids_file, (list, tuple)):
        ids = [int(i) for i in ids_file][:limit]
    else:
        with open(ids_file) as fh:
            ids = [d["ecg_id"] for d in json.load(fh)][:limit]
    if ref == "unig":
        from benchmarks.ecg_fiducial_points.scoring import unig_table
        tab = unig_table()
        return [(i, methods, {k: tab.get(i, {}).get(k) for k in POINTS}, "unig") for i in ids]
    with open(SL_FEATURES) as fh:
        sl = {int(r["ecg_id"]): r for r in csv.DictReader(fh)}
    return [(i, methods, sl.get(i, {})) for i in ids]


def split_list(name, part):
    """A record list of config/splits/<name>.json ("ptbxl_legacy" or "ludb"; part "tune", "validation", "test")."""
    with open(SPLITS / f"{name}.json") as fh:
        return json.load(fh)["lists"][part]


def ludb_split(part="tune"):
    """The LUDB records of the tune or test half (record names)."""
    with open(LUDB / "RECORDS") as fh:
        names = [r.strip().split("/")[-1] for r in fh if r.strip()]
    order = sorted(names)
    rng = np.random.default_rng(SPLIT_SEED)
    order = [order[i] for i in rng.permutation(len(order))]
    half = len(order) // 2
    return {"tune": order[:half], "test": order[half:], "all": order}[part]


def ludb_reference_beats(rec, r_peaks, fs):
    """The cardiologists' points of the detected beats (r_peaks), across the 12 leads (see the module text)."""
    # Every annotated wave of every lead as (onset, peak, end) samples, from the "(", peak, ")" triplets.
    waves = {"p": [], "N": [], "t": []}
    for ld in LUDB_LEADS:
        s, y = read_annotations(LUDB / "data" / f"{rec}.{ld}")
        for i in range(1, len(y) - 1):
            if y[i] in waves and y[i - 1] == "(" and y[i + 1] == ")":
                waves[y[i]].append((s[i - 1], s[i], s[i + 1]))
    # Per detected beat: the QRS marks near its R peak in any lead, then the P waves before and the T waves after it,
    # grouped around the latest P peak and the earliest T peak so that a neighboring beat's wave is not taken.
    beats = []
    for rp in r_peaks:
        q = [w for w in waves["N"] if abs(w[1] - rp) <= LUDB_QRS_MATCH_S * fs]
        if not q:
            continue
        a = {"r": int(rp), "qrs_onset": min(w[0] for w in q), "qrs_offset": max(w[2] for w in q)}
        pw = [w for w in waves["p"] if a["qrs_onset"] - LUDB_P_SEARCH_S * fs <= w[1] < a["qrs_onset"]]
        if pw:
            pk = max(w[1] for w in pw)
            pw = [w for w in pw if abs(w[1] - pk) <= LUDB_P_GROUP_S * fs]
            a["p_onset"], a["p_offset"] = min(w[0] for w in pw), max(w[2] for w in pw)
        tw = [w for w in waves["t"] if a["qrs_offset"] < w[1] <= a["qrs_offset"] + LUDB_T_SEARCH_S * fs]
        if tw:
            tk = min(w[1] for w in tw)
            tw = [w for w in tw if abs(w[1] - tk) <= LUDB_T_GROUP_S * fs]
            a["t_offset"] = max(w[2] for w in tw)
        beats.append(a)
    return beats


def ludb_one(task):
    """Training errors (ms) of every method on one LUDB record against the cardiologists' across-lead marks;
    task = (record name, methods). Each point's error is the median over the record's matched beats."""
    rec, methods = task
    out = {"rec": rec, "errors": {}}
    try:
        x, fs, names = read_wfdb(LUDB / "data" / rec)
        out["fs"] = fs
        for name, spec in methods.items():
            res = ecg_delineate_12lead(x, fs, names, **_kwargs(spec))
            r = res["r_peaks"]
            beats = res["named_points"]["beats"]
            e = {k: [] for k in POINTS}
            # Each annotated beat is matched to our nearest beat (within BEAT_MATCH_MS).
            for a in ludb_reference_beats(rec, r, fs):
                if not len(r):
                    continue
                j = int(np.argmin(np.abs(r - a["r"])))
                if abs(int(r[j]) - a["r"]) * 1000.0 / fs > BEAT_MATCH_MS:
                    continue
                for k in POINTS:
                    if a.get(k) is not None and beats[j].get(k) is not None:
                        e[k].append((beats[j][k] - a[k]) * 1000.0 / fs)
            out["errors"][name] = {k: (float(np.median(v)) if v else None) for k, v in e.items()}
    except Exception as e:      # noqa: BLE001 - a record that fails is left out and reported
        out["error"] = repr(e)[:ERROR_CHARS]
    return out


def _oset_commit():
    """The short commit id of the OSET tree this script runs in ("unknown" outside git), recorded in the file."""
    try:
        return subprocess.run(["git", "-C", str(HERE), "rev-parse", "--short", "HEAD"], capture_output=True,
                              text=True, check=True).stdout.strip() or "unknown"
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _run(fn, tasks, workers):
    """fn over the tasks in `workers` processes: (records done, records that failed)."""
    with mp.get_context("spawn").Pool(workers) as pool:
        rows = pool.map(fn, tasks, chunksize=2)
    return [r for r in rows if "error" not in r], [r for r in rows if "error" in r]


def _stats(v):
    """n, mean, SD, robust SD and RMS (ms) of the errors v (None left out), or None when empty."""
    v = np.asarray([e for e in v if e is not None], dtype=float)
    if not v.size:
        return None
    med = float(np.median(v))
    return {"n": int(v.size), "mean_ms": _r2(np.mean(v)), "sd_ms": _r2(np.std(v)),
            "robust_sd_ms": _r2(MAD_TO_SD * np.median(np.abs(v - med))), "rms_ms": _r2(np.sqrt(np.mean(v ** 2)))}


def evaluate(ref, cal_path, workers, limit, split="test"):
    """The held-out errors of the fused points and of the per-beat median ("ours" in the calibration files) against
    the reference (see the module text)."""
    methods = {"ours": {"fiducial_source": "per_beat_median"},
               "fused": {"fiducial_source": "bayes", "bayes_reference": ref, "bayes_calibration": str(cal_path)}}
    if ref == "12sl":
        ids = HELDOUT_IDS if split == "validation" else split_list("ptbxl_legacy", split)
        tasks, fn = ptbxl_tasks(methods, limit, ids), ptbxl_one
    else:
        # LUDB has no fresh test list: the half not used for the fit (validation) is scored.
        tasks, fn = [(rec, methods) for rec in ludb_split("test")[:limit]], ludb_one
    rows, failed = _run(fn, tasks, workers)
    with open(cal_path) as fh:
        cal = json.load(fh)["references"][ref]
    out = {"reference": ref, "split": split if ref == "12sl" else "ludb validation", "n_records": len(rows),
           "n_failed": len(failed), "points": {}}
    for k in POINTS:
        out["points"][k] = {"in_sample_fused_sd_ms": cal["points"][k]["fused_sd_ms"],
                            "heldout_fused": _stats([r["errors"]["fused"][k] for r in rows]),
                            "heldout_ours": _stats([r["errors"]["ours"][k] for r in rows])}
    return out


def _alignment(align_ms):
    """The alignment statistics of 12SL (ms) from the per-record alignments [by the largest, by the second largest
    12SL R wave] (None when there is no record with both)."""
    d = np.asarray([a[0] - a[1] for a in align_ms if a is not None and len(a) == 2 and None not in a], dtype=float)
    if not d.size:
        return None
    return {"n": int(d.size), "median_diff_ms": round(float(np.median(d)), 2),
            "sd_diff_ms": round(float(np.std(d)), 2),
            "robust_sd_diff_ms": round(float(MAD_TO_SD * np.median(np.abs(d - np.median(d)))), 2),
            "pct_equal": round(100.0 * float(np.mean(d == 0)), 1),
            "pct_over_4ms": round(100.0 * float(np.mean(np.abs(d) > ALIGN_LARGE_MS)), 1),
            "note": "difference of the alignments by the leads of the largest and second largest 12SL R "
                    "wave; the alignment's random error is about this SD / sqrt(2)"}


def _provenance(ref):
    """The dataset, split and OSET commit recorded in a calibration and its training errors (the `provenance` field)."""
    return {"oset_commit": _oset_commit(), "dataset": DATASET[ref], "split": SPLIT[ref],
            "numpy": np.__version__, "scipy": scipy.__version__, "python": platform.python_version()}


def training_errors(ref, methods, workers, limit, records=None):
    """The training errors of every method on the tuning records of `ref`, in the layout of the errors file;
    `records`: these records instead (LUDB record names for the cardiologists, the cross-fitting of
    benchmarks.ecg_fiducial_points.ludb_crossfit; PTB-XL ecg_ids for 12SL, the benchmark-only refit of
    benchmarks.ecg_fiducial_points.ptbxl_12sl.refit_12sl)."""
    if ref == "12sl":
        tasks, fn = ptbxl_tasks(methods, limit, TUNE_IDS if records is None else list(records)), ptbxl_one
    elif ref == "unig":
        if records is None:
            raise ValueError("reference 'unig': the records to fit on must be given (refit_unig)")
        tasks, fn = ptbxl_tasks(methods, limit, list(records), "unig"), ptbxl_one
    else:
        recs = ludb_split("tune") if records is None else [str(r) for r in records]
        tasks, fn = [(rec, methods) for rec in recs[:limit]], ludb_one
    rows, failed = _run(fn, tasks, workers)
    if ref == "cardiologists":
        rows = sorted(rows, key=lambda r: r["rec"])  # record order of the original fit (sums are order-dependent)
    if not rows:
        raise ValueError(f"no training record was delineated; first error: {failed[0]['error'] if failed else None}")
    # The calibration records one sampling frequency (fs_hz): mixed rates are refused.
    fss = sorted({r["fs"] for r in rows})
    if len(fss) != 1:
        raise ValueError(f"the training records have several sampling frequencies: {fss}")
    return {"layout_version": ERRORS_LAYOUT, "reference": ref, "fs_hz": fss[0], "units": "ms",
            "provenance": _provenance(ref), "points": list(POINTS), "methods": list(methods),
            "records": [str(r["rec"]) for r in rows], "failed": [str(r["rec"]) for r in failed],
            "errors": {m: {k: [r["errors"][m][k] for r in rows] for k in POINTS} for m in methods},
            "align_ms": [r.get("align_ms") for r in rows] if ref in ("12sl", "unig") else None}


def _unig_alignment(align_ms):
    """The statistics of the median-beat alignment with Uni-G from the per-record [position (ms), correlation]."""
    c = np.asarray([a[1] for a in align_ms if a and a[1] is not None and np.isfinite(a[1])], dtype=float)
    if not c.size:
        return None
    return {"n": int(c.size), "median_corr": round(float(np.median(c)), 4),
            "p05_corr": round(float(np.percentile(c, 5)), 4),
            "note": "the correlation, summed over the common leads, of the 'ours' average beat with Uni-G's median "
                    "beat at the lag chosen (benchmarks.ecg_fiducial_points.export.median_alignment)"}


def fit_calibration(ref, source, te, source_reference=None):
    """The calibration of `ref` fitted from the training errors `te` (the layout of the errors file), with the
    methods and third methods of `source` (a calibration), those of its reference `source_reference` (default
    `ref`; "12sl" for the Uni-G calibration, which has no calibration of its own to start from)."""
    old = source["references"][source_reference or ref]
    # The third method per wave is the one stored with the methods: it was chosen by the delineation benchmark on
    # the tuning data, which this script does not rerun (kept, ecg-diagnosis RQ-945).
    third = {w: c["config"] for w, c in old["third_methods"].items()}
    pts = {}
    for k in POINTS:
        wave = next(w for w, ps in WAVES.items() if k in ps)
        ms_ = ["ours", "wavedet"] + ([f"third:{third[wave]}"] if wave in third else [])
        E = {m: [np.nan if e is None else e for e in te["errors"][m][k]] for m in ms_}
        pts[k] = ecg_delineate_fusion_bayes_fit(E, ms_)
    new = dict(old)
    align = (_alignment(te["align_ms"]) if ref == "12sl" else _unig_alignment(te["align_ms"]) if ref == "unig"
             else None)
    new.update({"n_records": len(te["records"]), "alignment": align, "points": pts})
    if ref == "unig":
        new["training"] = ("PTB-XL records (config/protocol.json, refit_unig) against Uni-G's global points (PTB-XL+) "
                           "aligned on its median beat; the methods and third methods of the shipped 12SL calibration")
    return {"schema_version": SCHEMA_VERSION, "fs_hz": te["fs_hz"], "reference": ref,
            "source": "OSET benchmarks/ecg-fiducial-points/bayes_calibrate.py (the methods: ecg-diagnosis 6f4ef07)",
            "oset_commit": te["provenance"]["oset_commit"], "provenance": dict(te["provenance"]),
            "bayes_calibrate_version": SCRIPT_VERSION, "description": DESCRIPTION[ref],
            "points": list(POINTS), "references": {ref: new}}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reference", choices=("12sl", "cardiologists"), default="12sl")
    ap.add_argument("--out", default=None, help="JSON to write (default: the shipped calibration; with --evaluate, "
                                                "none: printed only)")
    ap.add_argument("--methods", default=None, help="calibration JSON whose methods are fitted (default: shipped)")
    ap.add_argument("--errors-out", default=None, help="training errors JSON to write (default: next to the "
                                                       "shipped calibration)")
    ap.add_argument("--from-errors", default=None, help="refit from this training errors JSON (no record is read)")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--limit", type=int, default=None, help="only the first N records (a quick check)")
    ap.add_argument("--evaluate", action="store_true", help="evaluate the calibration on records not used for it")
    ap.add_argument("--split", choices=("test", "validation"), default="test",
                    help="with --evaluate and 12sl: the PTB-XL list scored (default: the legacy test list, spent)")
    a = ap.parse_args(argv)
    ref = a.reference
    t0 = time.perf_counter()
    cal_in = a.methods or DEFAULT_CAL[ref]
    if a.evaluate:
        res = evaluate(ref, cal_in, a.workers, a.limit, a.split)
        print(json.dumps(res, indent=1))
        if a.out:
            with open(a.out, "w") as fh:
                json.dump(res, fh, indent=1)
        return 0
    out_path = a.out or str(DEFAULT_CAL[ref])
    with open(cal_in) as fh:
        source = json.load(fh)
    if a.from_errors:
        with open(a.from_errors) as fh:
            te = json.load(fh)
        if te.get("reference") != ref or te.get("layout_version") != ERRORS_LAYOUT:
            raise ValueError(f"{a.from_errors}: not a training errors file of reference {ref!r}")
    else:
        # Training errors of every method on every tuning record, in parallel, stored for the refit.
        te = training_errors(ref, source["references"][ref]["methods"], a.workers, a.limit)
        errors_path = a.errors_out or str(DEFAULT_ERRORS[ref])
        with open(errors_path, "w") as fh:
            json.dump(te, fh, allow_nan=False, separators=(",", ":"))
            fh.write("\n")
    cal = fit_calibration(ref, source, te)
    with open(out_path, "w") as fh:
        json.dump(cal, fh, indent=1)
    print(f"wrote {out_path} in {time.perf_counter() - t0:.0f} s; {len(te['records'])} records, "
          f"{len(te['failed'])} failed")
    for k, v in cal["references"][ref]["points"].items():
        print(f"  {k:10s} {v['mode']:10s} n={v['n_all_methods']:3d} bias {v['bias_ms']} sd {v['sd_ms']} "
              f"w {v['weights']} fused sd {v['fused_sd_ms']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
