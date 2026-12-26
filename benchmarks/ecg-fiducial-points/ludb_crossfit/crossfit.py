"""The cross-fitting harness of benchmarks.ecg_fiducial_points.ludb_crossfit: the training errors of the methods of the
shipped cardiologists' calibration on every LUDB record (once), and a calibration per fold fitted on the other folds
(bayes_calibrate.fit_calibration).

Every calibration written here is a benchmark-only file under the run's results folder (crossfit/fold_<k>.json);
the shipped calibrations under python/src/oset/data are read, never written.

Revision History:
    2026: First release (protocol_version 2, the LUDB cross-fitting)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import hashlib
import json
from pathlib import Path

from benchmarks.common import archive
from benchmarks.ecg_fiducial_points import bayes_calibrate as BC

REFERENCE = "cardiologists"


def folds(split):
    """[(fold name, records)] of a cross-fitting split (config/splits/ludb_crossfit.json), in fold order."""
    return [(k, [str(r) for r in v]) for k, v in sorted(split["lists"].items(), key=lambda kv: int(kv[0].split("_")[1]))]


def shipped_source():
    """The shipped cardiologists' calibration (read only): its methods and third methods are those cross-fitted."""
    with open(BC.DEFAULT_CAL[REFERENCE]) as fh:
        return json.load(fh)


def training_errors(records, workers):
    """The training errors (bayes_calibrate's layout) of every method of the shipped calibration on `records`
    (taped in the run archive: a report regenerated from the archive fits the folds on the archived errors)."""
    return _training_errors(list(records), workers)


@archive.taped("crossfit.training_errors")
def _training_errors(records, workers):
    methods = shipped_source()["references"][REFERENCE]["methods"]
    return BC.training_errors(REFERENCE, methods, workers, None, records=records)


def subset(te, records):
    """The training errors `te` restricted to `records` (the record order of `te` kept)."""
    keep = set(records)
    idx = [i for i, r in enumerate(te["records"]) if r in keep]
    return dict(te, records=[te["records"][i] for i in idx], failed=[r for r in te["failed"] if r in keep],
                errors={m: {k: [v[i] for i in idx] for k, v in e.items()} for m, e in te["errors"].items()})


def fit_folds(te, fold_list, out_dir):
    """{fold: (calibration path, digest)}: per fold, the calibration fitted on the records of the other folds,
    written to out_dir/fold_<k>.json (with the fold's training records); the digest is the sha256 of the fitted
    statistics alone (not of the origin fields, which name the commit), the cache name of its delineations."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    source = shipped_source()
    paths = {}
    for name, recs in fold_list:
        train = [r for n, rr in fold_list if n != name for r in rr]
        cal = BC.fit_calibration(REFERENCE, source, subset(te, train))
        cal["crossfit"] = {"scored_fold": name, "training_records": sorted(train, key=int),
                           "note": "benchmark-only calibration of benchmarks.ecg_fiducial_points.ludb_crossfit; not shipped"}
        p = out_dir / f"{name}.json"
        p.write_text(json.dumps(cal, indent=1) + "\n")
        digest = hashlib.sha256(json.dumps(cal["references"], sort_keys=True).encode()).hexdigest()
        paths[name] = (p, digest)
    return paths
