"""Raw outputs of the 12-lead measurement benchmark: OSET's measurements of one PTB-XL record by one configuration
of oset.ecg.features.ecg_features_12lead (cached per record and configuration).

Each record: the 500 Hz record of PTB-XL (benchmarks.common.data.read_record: leads x samples in µV, the header's
lead names), numpy's global random state reset first (benchmarks.ecg_fiducial_points.methods.LSIM_SEED, as for every
delineation of the benchmarks: the default delineation's fusion runs LSIM), then

    ecg_features_12lead(x, fs, leads, **kwargs)

with the configuration's keyword arguments (config/methods.json, measurement_methods: every other argument its
default; the detectors run). Only the features the entries read are kept (benchmarks.ecg_12lead_measurements.entries,
oset_keys: the global ones and the twelve leads of the per-lead ones; NaN stored as None), with the run time (s)
and the warnings raised. A record whose call fails holds its error (a miss of every entry).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math
import time
import traceback
import warnings

import numpy as np

from benchmarks.common import config, data, runner
from benchmarks.ecg_12lead_measurements import entries as EN
from benchmarks.ecg_fiducial_points import methods as M

STAGE = "measurements"
DB = "ptbxl"
#: the code of the raw outputs (relative to benchmarks/), part of their cache key (runner.cached, code)
CODE = ("ecg-12lead-measurements/raw.py", "ecg-12lead-measurements/entries.py", "ecg-fiducial-points/methods.py")
TB_CHARS = 800                  # characters: the end of a traceback kept per failed record
WARN_CHARS = 160                # characters: a warning message kept per record


def spec(method):
    """The config/methods.json entry (measurement_methods) of `method`."""
    return {m["key"]: m for m in config.methods()["measurement_methods"]}[method]


def keep(feats):
    """The features of `feats` the entries read ({name: float, str or None})."""
    want = EN.oset_keys()
    out = {}
    for k, v in feats.items():
        if k.split("[")[0] not in want:
            continue
        if isinstance(v, str) or v is None:
            out[k] = v
        else:
            v = float(v)
            out[k] = v if math.isfinite(v) else None
    return out


def ptbxl_record(eid, method):
    """The raw output of configuration `method` on PTB-XL record `eid`: {"rec", "method", "fs", "features",
    "seconds", "warnings"} or {"error", "tb"}."""
    from oset.ecg.features.ecg_features_12lead import ecg_features_12lead
    try:
        x, fs, names = data.read_record(DB, str(eid))
        np.random.seed(M.LSIM_SEED)
        t0 = time.perf_counter()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            f = ecg_features_12lead(x, fs, names, **spec(method)["kwargs"])
        return {"rec": str(eid), "method": method, "fs": fs, "features": keep(f),
                "seconds": time.perf_counter() - t0,
                "warnings": sorted({str(w.message)[:WARN_CHARS] for w in caught})}
    except Exception as e:      # noqa: BLE001 - a failed record is a miss, not fatal
        return {"error": repr(e), "tb": traceback.format_exc()[-TB_CHARS:]}


def task(eid, method, use_cache):
    """The cached raw output of (record, configuration) (runner.cached with this section's code and the call's
    keyword arguments)."""
    return runner.cached(STAGE, DB, method, str(eid), lambda: ptbxl_record(eid, method), use_cache,
                         code=CODE, extra={"kwargs": spec(method)["kwargs"]})
