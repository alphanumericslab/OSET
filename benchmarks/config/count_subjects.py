"""Count the subjects of every stored list whose database names them (config/split_subjects.json).

Run once, from the repository root, with the databases under the data root:

    python -m benchmarks.config.count_subjects

PTB-XL is the only database of the suite whose records carry a subject (``patient_id`` of ptbxl_database.csv); for
every list of a PTB-XL split (config/splits/ptbxl_*.json) the file stores the record count, the patient count and
the patients the list shares with each other list of the data splits (config/data_splits.json), which
benchmarks/common/splits.py prints (0 is the patient-disjoint claim, checked by the test suite against this file).
MIT-BIH's two records of one subject (201 and 202) are stated by its source and kept in config/data_splits.json.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import csv
import json
from pathlib import Path

from benchmarks.common import data

HERE = Path(__file__).resolve().parent
OUT = HERE / "split_subjects.json"


def ptbxl_patients():
    """{record (ecg_id as text): patient_id} of PTB-XL's ptbxl_database.csv."""
    path = data.db_dir("ptbxl") / "ptbxl_database.csv"
    with open(path, newline="") as f:
        return {str(int(float(r["ecg_id"]))): str(int(float(r["patient_id"]))) for r in csv.DictReader(f)}


def ptbxl_lists():
    """{"split/list": [record names]} of the PTB-XL lists the data splits name (config/data_splits.json)."""
    ds = json.loads((HERE / "data_splits.json").read_text())["databases"]["ptbxl"]
    out = {}
    for e in ds["training"] + [ds["validation"], ds["test"]]:
        sp = json.loads((HERE / "splits" / f"{e['split']}.json").read_text())
        out[f"{e['split']}/{e['list']}"] = [str(r) for r in sp["lists"][e["list"]]]
    return out


def main():
    pid = ptbxl_patients()
    lists = ptbxl_lists()
    pats = {k: {pid[r] for r in v} for k, v in lists.items()}
    out = {"description": __doc__.strip().splitlines()[0], "database": "ptbxl",
           "source": "ptbxl_database.csv (patient_id)",
           "lists": {k: {"records": len(v), "subjects": len(pats[k]),
                         "shared_subjects": {o: len(pats[k] & pats[o]) for o in lists if o != k}}
                     for k, v in lists.items()}}
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
