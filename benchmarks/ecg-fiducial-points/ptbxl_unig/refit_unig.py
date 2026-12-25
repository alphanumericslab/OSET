"""A benchmark-only calibration of the Bayesian fusion against Uni-G, on the PTB-XL training pool of the patient
split v2.

    python -m benchmarks.ecg_fiducial_points.ptbxl_unig.refit_unig [--workers N] [--limit N] [--out DIR]

No calibration of the fusion against Uni-G is shipped. This script fits one by the procedure of the 12SL
calibration (benchmarks/ecg-fiducial-points/bayes_calibrate.py, reference "unig"): the methods and third methods of the
shipped 12SL calibration (python/src/oset/data/ecg_delineate_fusion_bayes_12sl.json), their training errors against
Uni-G's global points (PTB-XL+ unig_features.csv; the P points void where Uni-G found no P wave) put on our axis by
the median-beat alignment of the ptbxl_unig benchmark (Uni-G gives no per-lead R-peak time, so 12SL's R alignment
cannot be used), on the training pool of ptbxl_patient_v2 (folds 1-8, patients never used during development), then
the same fit. Parameters: config/protocol.json, refit_unig (split, list, max_records: the first N records of the
list, null for all; out: the folder under benchmarks/). The calibration and its training errors are written there
(refit_unig.json, refit_unig_training_errors.json), never under python/src. Once it exists, the fusion with it is
scored as bayes_unig (config/methods.json, unig_calibration_methods) by ptbxl_12sl, ptbxl_unig, ludb_lead,
ludb_across and qtdb: the calibration x reference grid. The fit is not run by run_all; the training pool is large
(about 15400 records).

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

REFERENCE = "unig"
SOURCE_REFERENCE = "12sl"       # the calibration whose methods and third methods are fitted


def refit(workers, limit=None, out=None):
    """(calibration path, training errors path) of the fit (see the module text); `limit` cuts the list further
    (a quick check), `out` replaces the folder of config/protocol.json, refit_unig."""
    p = config.protocol()["refit_unig"]
    sp = config.split(p["split"])
    ids = [int(i) for i in sp["lists"][p["list"]]]
    n = min(x for x in (p.get("max_records"), limit or None, len(ids)) if x)
    ids = ids[:n]
    folder = Path(out) if out else config.CONFIG.parent / p["out"]
    if BC.CAL_DIR.resolve() in [folder.resolve(), *folder.resolve().parents]:
        raise SystemExit(f"refit_unig: {folder} is under the shipped calibrations' folder; refused")
    folder.mkdir(parents=True, exist_ok=True)
    with open(BC.DEFAULT_CAL[SOURCE_REFERENCE]) as fh:
        source = json.load(fh)
    te = BC.training_errors(REFERENCE, source["references"][SOURCE_REFERENCE]["methods"], workers, None,
                            records=ids)
    te["provenance"]["split"] = f"benchmarks/config/splits/{p['split']}.json '{p['list']}' (first {n} records)"
    cal = BC.fit_calibration(REFERENCE, source, te, source_reference=SOURCE_REFERENCE)
    cal["provenance"]["split"] = te["provenance"]["split"]
    cal["refit"] = {"note": "benchmark-only calibration (benchmarks.ecg_fiducial_points.ptbxl_unig.refit_unig); not shipped",
                    "split": p["split"], "list": p["list"], "records": n, "methods_from": SOURCE_REFERENCE}
    cal_path, err_path = folder / "refit_unig.json", folder / "refit_unig_training_errors.json"
    err_path.write_text(json.dumps(te, allow_nan=False, separators=(",", ":")) + "\n")
    cal_path.write_text(json.dumps(cal, indent=1) + "\n")
    return cal_path, err_path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--workers", type=int, default=runner.DEFAULT_WORKERS)
    ap.add_argument("--limit", type=int, default=0, help="only the first N records of the list (a quick check)")
    ap.add_argument("--out", default="", help="folder of the fit (default: config/protocol.json, refit_unig)")
    a = ap.parse_args(argv)
    cal, err = refit(a.workers, a.limit, a.out or None)
    print(f"refit_unig: wrote {cal} and {err}", file=sys.stderr)
    return cal


if __name__ == "__main__":
    main()
