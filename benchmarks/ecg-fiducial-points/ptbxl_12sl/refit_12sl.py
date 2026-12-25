"""A benchmark-only refit of the 12SL-trained Bayesian fusion on the PTB-XL training pool of the patient split v2.

    python -m benchmarks.ecg_fiducial_points.ptbxl_12sl.refit_12sl [--workers N] [--limit N] [--out DIR]

The shipped calibration (python/src/oset/data/ecg_delineate_fusion_bayes_12sl.json) was fitted on the 400 records of
the legacy tuning list; its patients are excluded from ptbxl_patient_v2, so its validation and test lists hold no
patient it was trained on. This refit fits the same methods and third methods (those of the shipped calibration) on
the training pool of ptbxl_patient_v2 (folds 1-8, patients never used during development), for a benchmark that wants
a calibration fitted on the same split it is scored on. Parameters: config/protocol.json, refit_12sl (split, list,
max_records: the first N records of the list, null for all; out: the folder under benchmarks/). The calibration and
its training errors are written there (refit_12sl.json, refit_12sl_training_errors.json), never under python/src: the
shipped calibrations are not changed. The refit is not run by run_all; the PTB-XL training pool is large (about
15400 records).

Revision History:
    2026: First release (protocol_version 2)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import json
import sys
from pathlib import Path

from benchmarks.common import config, runner
from benchmarks.ecg_fiducial_points import bayes_calibrate as BC

REFERENCE = "12sl"


def refit(workers, limit=None, out=None):
    """(calibration path, training errors path) of the refit (see the module text); `limit` cuts the list further
    (a quick check), `out` replaces the folder of config/protocol.json, refit_12sl."""
    p = config.protocol()["refit_12sl"]
    sp = config.split(p["split"])
    ids = [int(i) for i in sp["lists"][p["list"]]]
    n = min(x for x in (p.get("max_records"), limit or None, len(ids)) if x)
    ids = ids[:n]
    folder = Path(out) if out else config.CONFIG.parent / p["out"]
    if BC.CAL_DIR.resolve() in [folder.resolve(), *folder.resolve().parents]:
        raise SystemExit(f"refit_12sl: {folder} is under the shipped calibrations' folder; refused")
    folder.mkdir(parents=True, exist_ok=True)
    with open(BC.DEFAULT_CAL[REFERENCE]) as fh:
        source = json.load(fh)
    te = BC.training_errors(REFERENCE, source["references"][REFERENCE]["methods"], workers, None, records=ids)
    te["provenance"]["split"] = f"benchmarks/config/splits/{p['split']}.json '{p['list']}' (first {n} records)"
    cal = BC.fit_calibration(REFERENCE, source, te)
    cal["provenance"]["split"] = te["provenance"]["split"]
    cal["refit"] = {"note": "benchmark-only calibration (benchmarks.ecg_fiducial_points.ptbxl_12sl.refit_12sl); not shipped",
                    "split": p["split"], "list": p["list"], "records": n}
    cal_path, err_path = folder / "refit_12sl.json", folder / "refit_12sl_training_errors.json"
    err_path.write_text(json.dumps(te, allow_nan=False, separators=(",", ":")) + "\n")
    cal_path.write_text(json.dumps(cal, indent=1) + "\n")
    return cal_path, err_path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--workers", type=int, default=runner.DEFAULT_WORKERS)
    ap.add_argument("--limit", type=int, default=0, help="only the first N records of the list (a quick check)")
    ap.add_argument("--out", default="", help="folder of the refit (default: config/protocol.json, refit_12sl)")
    a = ap.parse_args(argv)
    cal, err = refit(a.workers, a.limit, a.out or None)
    print(f"refit_12sl: wrote {cal} and {err}", file=sys.stderr)
    return cal


if __name__ == "__main__":
    main()
