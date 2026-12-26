"""The data splits of the benchmark pages: per database, the records and subjects used to train (fit or tune) a
method, to validate it, and the unseen test set, in the standard machine-learning layout (training, validation and
test reported separately, the databases never pooled; a database without an unseen test set says so).

Every benchmark page opens with this table (benchmarks/common/pages.py; the chapter of ecg-wavedet-variants), and
the user's manual prints it (``latex``). Inputs, all in config/: data_splits.json (which list trains, validates and
tests, and what for; the database totals as their source states them), splits/<split>.json (the record lists, their
locked and spent state) and split_subjects.json (the subjects of the PTB-XL lists and the subjects two lists share,
written by ``python -m benchmarks.config.count_subjects``). No count is typed in here.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import json
from functools import cache

from benchmarks.common import config

#: the database names of the tables (as the pages name them)
NAMES = {"ludb": "LUDB", "qtdb": "QTDB", "ptbxl": "PTB-XL", "mitdb": "MIT-BIH arrhythmia",
         "nstdb": "MIT-BIH noise stress test", "edb": "European ST-T", "butpdb": "BUT PDB", "pwave": "PWAVE"}
HEADER = ["Database", "Reference", "In the database", "Training (fit or tuning)", "Validation", "Unseen test set"]


@cache
def spec():
    return json.loads((config.CONFIG / "data_splits.json").read_text())


@cache
def _split(name):
    return json.loads((config.CONFIG / "splits" / f"{name}.json").read_text())


@cache
def _subjects():
    f = config.CONFIG / "split_subjects.json"
    return json.loads(f.read_text())["lists"] if f.is_file() else {}


def records_of(entry):
    """The record names of one entry of data_splits.json (every list of the split for list '*')."""
    lists = _split(entry["split"])["lists"]
    names = lists if entry["list"] == "*" else [entry["list"]]
    return sorted({str(r) for k in names for r in lists[k]})


def subjects_of(db, entry, recs):
    """The subject count of the records `recs` of `entry` (None when the database does not name its subjects)."""
    d = spec()["databases"][db]
    s = _subjects().get(f"{entry['split']}/{entry['list']}")
    if s is not None:
        return s["subjects"]
    if d.get("subjects") is not None and len(recs) == d["records"]:
        return d["subjects"]
    if "subjects_of_every_list" in d:
        return d["subjects_of_every_list"]
    if "same_subject" in d:
        rs = set(recs)
        return len(rs) - sum(1 for grp in d["same_subject"] if len(rs & set(grp)) > 1)
    return None


def count_text(n_rec, n_sub):
    """'N records (M subjects)', or 'N records' when the database does not name its subjects."""
    return f"{n_rec:,} records" + (f" ({n_sub:,} subjects)" if n_sub is not None else "")


def cell(db, entry):
    recs = records_of(entry)
    txt = count_text(len(recs), subjects_of(db, entry, recs))
    if entry.get("folds"):
        txt += f" in {len(_split(entry['split'])['lists'])} folds"
    return f"{txt}, {entry['use']}"


def test_state(entry):
    """'locked', 'scored once' or '' of a test entry (its split file: test_locked, spent)."""
    sp = _split(entry["split"])
    if entry["list"] in (sp.get("spent") or []):
        return "scored once"
    return "locked" if sp.get("test_locked") else ""


def rows(dbs=None):
    """The rows of the table (HEADER), for the databases `dbs` (default every database of data_splits.json)."""
    out = []
    for db in dbs or spec()["databases"]:
        d = spec()["databases"][db]
        train = "; ".join(cell(db, e) for e in d["training"]) or "none set aside"
        test = d.get("test")
        if test:
            st = test_state(test)
            tcell = cell(db, test) + (f", **{st}**" if st else "")
        else:
            tcell = f"**none**: {d['no_test']}"
        out.append([NAMES.get(db, db), d["reference"], count_text(d["records"], d["subjects"]), train,
                    cell(db, d["validation"]), tcell])
    return out


def notes(dbs=None):
    """The lines under the table: the disjointness of each database's lists (and their source)."""
    out = []
    for db in dbs or spec()["databases"]:
        d = spec()["databases"][db]
        if d.get("disjoint"):
            line = f"{NAMES.get(db, db)}: {d['disjoint'][0].upper()}{d['disjoint'][1:]}"
            shared = {k: v["shared_subjects"] for k, v in _subjects().items() if k.startswith(_prefixes(db))}
            if shared:
                n = sum(v for s in shared.values() for v in s.values())
                line += f" ({n} subjects shared between any two of its {len(shared)} lists, config/split_subjects.json)"
            out.append(line + ".")
    return out


def _prefixes(db):
    d = spec()["databases"][db]
    return tuple(f"{e['split']}/" for e in d["training"] + [d["validation"]] + ([d["test"]] if d.get("test") else []))


def markdown(dbs=None, lead=True):
    """The table in Markdown, with its lead sentence and notes."""
    head = ("Training, validation and the unseen test set, per database, reported separately: the databases are never "
            "pooled, and an unseen test set shares no record with training or validation. **Training**: records used to "
            "fit or tune a method; **validation**: records the numbers on these pages come from; **unseen test "
            "set**: records held out of every fit, tuning and choice, scored once. A database without an unseen test "
            "set gives validation numbers only, never test numbers. Subjects are given where the database names "
            "them (PTB-XL: patients).")
    tab = ["| " + " | ".join(HEADER) + " |", "|" + "|".join("---" for _ in HEADER) + "|"]
    tab += ["| " + " | ".join(r) + " |" for r in rows(dbs)]
    parts = ([head, ""] if lead else []) + tab
    nts = notes(dbs)
    if nts:
        parts += [""] + [f"- {n}" for n in nts]
    return "\n".join(parts)


def latex(dbs=None):
    """The table in LaTeX (the user's manual), the same cells."""
    from benchmarks.common import report
    rs = [[c.replace("**", "") for c in r] for r in rows(dbs)]
    return report.latex_table(HEADER, rs, caption="Training, validation and unseen test records per database",
                              label="tab:bench-splits")
