"""Write the stored references of the 12-lead ECG detectors, computed with the ecg-diagnosis code.

The references of python/tests/unit/test_ecg_detections_12lead.py: for the sample-data and synthetic inputs of the
delineation tests (ecg_0006, ecg_0007 10 s, ecg_0006 with pace spikes, the synthetic ECG), the detection part of
the delineation document of ecg_diagnosis.delineate.build (default parameters): the record detections, the per-lead
detections of the average beats, the beat classes and usable flags, the record fields p_waves, atrial_activity,
atrial_cycle_ms, pace_spikes and lead_status, and the detectors that failed. The MEANS emulation (rhythm_means) of
ecg-diagnosis is left out. The files are written to this folder, tests/reference/ecg_diagnosis_data/ecg_detections/
(<case>.mat, format of python/tests/stored_reference.py), with a PROVENANCE.txt that names the ecg-diagnosis
commit. The --ptbxl form writes one JSON file per PTB-XL record (read in place; nothing of PTB-XL is stored) for a
comparison on PTB-XL.

This generator imports ecg_diagnosis, so it runs only in an ecg-diagnosis environment; OSET's code and tests never
import it, and the test suite reads only the files it writes. Run it with the ecg-diagnosis venv, pinned to a commit
from a `git archive` of it (ED_COMMIT names the archive's commit; without it the commit is read from the git
checkout that holds the ecg_diagnosis package, and the generator stops if there is none):

Usage:
    PYTHONPATH=<archive>:<archive>/oset/python/src ED_COMMIT=<sha> python make_ecg_diagnosis_detections.py [<new>]
    ... python make_ecg_diagnosis_detections.py [<new>] --ptbxl <ptb-xl folder> --ids 1,2,3 --json <out folder>

where <new> is the OSET repository root (default: the one that holds this file).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""
import csv
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import ecg_diagnosis
import numpy as np
from ecg_diagnosis.delineate import record as R
from ecg_diagnosis.delineate.build import delineate_with_report
from ecg_diagnosis.delineate.detections import rhythm_means

#: the names the MEANS emulation supplies (left out of the comparison)
MEANS_NAMES = set(rhythm_means._NAMES)


def _plain(v):
    if isinstance(v, dict):
        return {str(k): _plain(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v]
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating,)):
        return float(v)
    return v


def extract(rec):
    _, rep = delineate_with_report(rec)
    doc = rep["document"]
    det = {k: v for k, v in (doc.get("detections") or {}).items() if k not in MEANS_NAMES}
    lead = {}
    for name, ab in (doc.get("average_beats") or {}).items():
        d = {k: v for k, v in (ab.get("detections") or {}).items() if k not in MEANS_NAMES}
        if d:
            lead[name] = d
    out = {"leads": list(doc["leads"]), "detections": det, "lead_detections": lead,
           "beat_class": [b.get("class") for b in doc["beats"]], "usable": [b.get("usable") for b in doc["beats"]],
           "p_waves": doc.get("p_waves"), "atrial_activity": doc.get("atrial_activity"),
           "atrial_cycle_ms": doc.get("atrial_cycle_ms"), "pace_spikes": doc.get("pace_spikes"),
           "lead_status": doc.get("lead_status"),
           "failed": [n for n, _ in rep["detectors_failed"] if not n.startswith("rhythm_means")]}
    return _plain(out)


def _stored(new):
    spec = importlib.util.spec_from_file_location("stored_reference", new / "python" / "tests" / "stored_reference.py")
    sr = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sr)
    spec = importlib.util.spec_from_file_location("inp", new / "python" / "tests" / "unit" / "_ecg_12lead_inputs.py")
    inp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(inp)
    return sr, inp


def main_sample(new):
    sr, inp = _stored(new)
    out_dir = new / "tests" / "reference" / "ecg_diagnosis_data" / "ecg_detections"
    leads = inp.LEADS
    cases = {}
    for name in ("ecg_0006", "ecg_0007_10s", "synthetic"):
        x, fs = inp.inputs(name, new)
        cases[name] = (x, fs, None)
    x, fs = inp.inputs("ecg_0006", new)
    from ecg_diagnosis.delineate.core import build_context
    r = np.asarray(build_context(R.from_arrays(x, fs, leads, "uV")).r_peaks)
    cases["ecg_0006_paced"] = (inp.add_pace_spikes(x, fs, r), fs, r)
    for case, (x, fs, rp) in cases.items():
        ref = extract(R.from_arrays(x, fs, leads, "uV"))
        ref["paced_r_peaks"] = np.zeros(0, dtype=int) if rp is None else np.asarray(rp, dtype=int)
        sr.save(out_dir / f"{case}.mat", ref)
        print(case, len(ref["beat_class"]), "beats; failed:", ref["failed"])
    sha = ecg_diagnosis_commit()
    (out_dir / "PROVENANCE.txt").write_text(
        f"Computed with ecg-diagnosis commit {sha} (ecg_diagnosis.delineate.build.delineate_with_report, default "
        "params): the detection part of the delineation document (detections, per-lead detections, beat class and "
        "usable, p_waves, atrial_activity, atrial_cycle_ms, pace_spikes, lead_status); the MEANS emulation "
        "(rhythm_means) left out; by make_ecg_diagnosis_detections.py in this folder (it imports ecg_diagnosis: run it "
        "in an ecg-diagnosis environment).\n")


def ecg_diagnosis_commit():
    """The ecg-diagnosis commit of the imported ecg_diagnosis package: ED_COMMIT when it is set, else the HEAD of the
    git checkout that holds the package (never the commit of the working directory). Raises SystemExit when ED_COMMIT
    is not set and the package is not in a git checkout of ecg-diagnosis (e.g. a `git archive`)."""
    sha = os.environ.get("ED_COMMIT")
    if sha:
        return sha
    pkg = Path(ecg_diagnosis.__file__).resolve().parent

    def git(*args):
        return subprocess.run(["git", "-C", str(pkg), *args], capture_output=True, text=True, check=False)

    top = git("rev-parse", "--show-toplevel")
    if top.returncode != 0 or Path(top.stdout.strip()).resolve() != pkg.parent:
        raise SystemExit(f"{pkg} is not in a git checkout of ecg-diagnosis: set ED_COMMIT to the commit it was taken "
                         "from")
    return git("rev-parse", "HEAD").stdout.strip()


def main_ptbxl(root, ids, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(root / "ptbxl_database.csv", newline="") as f:
        rows = {int(r["ecg_id"]): r for r in csv.DictReader(f)}
    for i in ids:
        path = root / rows[i]["filename_hr"]
        try:
            ref = extract(R.read(path))
        except Exception as e:          # noqa: BLE001
            ref = {"error": repr(e)}
        (out_dir / f"{i}.json").write_text(json.dumps(ref, sort_keys=True))
        print(i, ref.get("error", "ok"), flush=True)


if __name__ == "__main__":
    GIVEN = len(sys.argv) > 1 and not sys.argv[1].startswith("--")
    NEW = Path(sys.argv[1]).resolve() if GIVEN else Path(__file__).resolve().parents[4]
    if "--ptbxl" in sys.argv:
        a = sys.argv
        main_ptbxl(Path(a[a.index("--ptbxl") + 1]), [int(v) for v in a[a.index("--ids") + 1].split(",")],
                   Path(a[a.index("--json") + 1]))
    else:
        main_sample(NEW)
