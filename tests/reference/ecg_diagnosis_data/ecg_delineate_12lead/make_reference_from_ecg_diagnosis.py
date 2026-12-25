"""Stored references of ecg_delineate_12lead, computed with the ecg-diagnosis code.

This generator imports ecg_diagnosis, so it runs only in an ecg-diagnosis environment; OSET's code and tests never
import it, and the test suite reads only the files it writes. Run it with the ecg-diagnosis venv from the
ecg-diagnosis repository (no PYTHONPATH override), or pinned to a commit from a `git archive` of it
(PYTHONPATH=<archive>:<archive>/oset/python/src, ED_COMMIT=<sha>):

    .venv/bin/python <this file> [<OSET repository root>]

The OSET repository root defaults to the one that holds this file.

Writes <root>/tests/reference/ecg_diagnosis_data/ecg_delineate_12lead/<case>.mat (format of
python/tests/stored_reference.py). Inputs: datasets/sample-data ecg_0006 (PTB-XL, 500 Hz), ecg_0007 (first 10 s,
1 kHz), ecg_0006 with pace spikes added 40 ms before every R peak, and a synthetic 12-lead ECG at 257.3 Hz (ecg_0006 and
the synthetic ECG also with bayes_reference="cardiologists"; ecg_0006 with other options and its lead II alone) (the same
generator as python/tests/unit/test_ecg_delineate_12lead.py).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
from ecg_diagnosis.delineate import record as R
from ecg_diagnosis.delineate.core import build_context

NEW = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[4]
spec = importlib.util.spec_from_file_location("stored_reference", NEW / "python" / "tests" / "stored_reference.py")
SR = importlib.util.module_from_spec(spec)
spec.loader.exec_module(SR)
spec = importlib.util.spec_from_file_location("syn", NEW / "python" / "tests" / "unit" / "_ecg_12lead_inputs.py")
INP = importlib.util.module_from_spec(spec)
spec.loader.exec_module(INP)
OUT = NEW / "tests" / "reference" / "ecg_diagnosis_data" / "ecg_delineate_12lead"
FID = {"Pon": "p_onset", "P": "p_peak", "Poff": "p_offset", "QRSon": "qrs_onset", "R": None, "QRSoff": "qrs_offset",
       "Ton": "t_onset", "T": "t_peak", "Toff": "t_offset"}
UF = {"Uon": "u_onset", "U": "u_peak", "Uoff": "u_offset"}


def fid(d, r, extra=False):
    names = {**FID, **(UF if extra else {})}
    return {k: float(r) if v is None else (np.nan if d.get(v) is None else float(d[v])) for k, v in names.items()}


def stack(ds, rs, extra=False):
    rows = [fid(d, r, extra) for d, r in zip(ds, rs)]
    return {k: np.asarray([row[k] for row in rows], dtype=float) for k in list(FID) + (list(UF) if extra else [])}


def summary(c):
    r = np.asarray(c.r_peaks, dtype=int)
    k = c.avg_r_index
    return {"r_peaks": r, "beat_labels": np.asarray(c.extra["core"]["labels"], dtype=int),
            "avg_center": int(k), "avg_beats_used": np.asarray(c.avg_beats_used, dtype=int),
            "global_points": fid(c.global_points, k), "own_points": fid(c.own_points or c.global_points, k),
            "lead_points": stack([c.avg_points[lead] for lead in c.leads], [k] * len(c.leads), True),
            "beat_points": stack([b["points"] for b in c.beats], r),
            "avg_beat": np.vstack([c.avg[lead] for lead in c.leads])}


def main():
    L = INP.LEADS
    cases = {}
    for name in ("ecg_0006", "ecg_0007_10s", "synthetic"):
        x, fs = INP.inputs(name, NEW)
        cases[name] = (x, fs, None, {})
    x, fs = INP.inputs("ecg_0006", NEW)
    r = np.asarray(build_context(R.from_arrays(x, fs, L, "uV")).r_peaks)
    cases["ecg_0006_paced"] = (INP.add_pace_spikes(x, fs, r), fs, r, {})
    for src in ("per_beat_median", "average", "wavedet"):
        cases[f"ecg_0006_{src}"] = (x, fs, None, {"fiducial_source": src})
    for name in ("ecg_0006", "synthetic"):
        xs, fss = INP.inputs(name, NEW)
        cases[f"{name}_cardiologists"] = (xs, fss, None, {"bayes_reference": "cardiologists"})
    cases["ecg_0006_lsim"] = (x, fs, None, {"fiducial_source": "lsim"})
    cases["ecg_0006_baseline_median"] = (x, fs, None, {"baseline_method": "median_200_600"})
    cases["ecg_0006_extremes"] = (x, fs, None, {"global_points": "extremes"})
    cases["ecg_0006_t_end_leads"] = (x, fs, None, {"t_end_global": "leads"})
    cases["ecg_0006_lead_ii"] = (x[[L.index("II")]], fs, None, {})     # one lead: a fusion component fails (RQ-944)
    import oset._compat as compat
    for case, (x, fs, r, kw) in cases.items():
        compat.rng(INP.LSIM_SEED)               # LSIM draws from OSET's random stream: a fixed start
        np.random.seed(INP.LSIM_SEED)
        c = build_context(R.from_arrays(x, fs, ("II",) if case.endswith("_lead_ii") else L, "uV"), kw or None)
        out = summary(c)
        out["params"] = {k: v for k, v in kw.items()}
        out["paced_r_peaks"] = np.zeros(0, dtype=int) if r is None else np.asarray(r, dtype=int)
        SR.save(OUT / f"{case}.mat", out)
        print(case, out["r_peaks"].size, "beats")
    sha = os.environ.get("ED_COMMIT") or subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, check=True,
                                                         text=True).stdout.strip()
    (OUT / "PROVENANCE.txt").write_text(f"Computed with ecg-diagnosis commit {sha} (ecg_diagnosis.delineate.core."
                                        "build_context, default params unless the case says otherwise) by\n"
                                        "make_reference_from_ecg_diagnosis.py in this folder (it imports "
                                        "ecg_diagnosis: run it in an ecg-diagnosis environment).\n")


if __name__ == "__main__":
    main()
