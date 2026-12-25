"""The stored protocol of the OSET benchmarks: the scoring switches, the fixed method set and the record lists.

Everything a benchmark scores is read from benchmarks/config/ (never computed at run time):

* ``protocol.json``: the named switches (``test_set``, ``ptbxl_split``), the bootstrap, the tolerances, the
  windows, the cross-fitting, and the sha256 of every frozen record list (``frozen_lists``): a split whose stored
  list does not match its hash is refused (``split``);
* ``methods.json``: the delineators and the peak detectors compared;
* ``splits/<name>.json``: the record lists (tune, validation, test), how they were derived, their history of use and
  the ``test_locked`` flag; built once by ``config/build_splits.py`` from the inputs in ``config/sources/``;
* ``expected_counts.json``: the record, beat and annotation counts the smoke test checks;
* ``databases.json``: the folder, version, terms of use and PhysioNet page of every database (read by
  ``common/data.py``).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import hashlib
import json
from functools import cache
from pathlib import Path

#: benchmarks/config/
CONFIG = Path(__file__).resolve().parents[1] / "config"
SPLITS = CONFIG / "splits"
#: the review whose checklist the protocol implements (cited in every report)
REVIEW = "the benchmark review of 2026-12-20 (OSET development records)"


@cache
def _load(rel):
    return json.loads((CONFIG / rel).read_text())


def protocol():
    """The protocol (config/protocol.json)."""
    return _load("protocol.json")


def methods():
    """The method set (config/methods.json)."""
    return _load("methods.json")


def list_sha256(records):
    """sha256 of a record list's canonical JSON: the list as stored (order kept), every id a string, no spaces
    (json.dumps(..., separators=(",", ":")))."""
    return hashlib.sha256(json.dumps([str(r) for r in records], separators=(",", ":")).encode()).hexdigest()


def check_frozen(name, sp, frozen=None):
    """Raise SystemExit when a list of split `name` (the split dict `sp`) does not match its sha256 in
    protocol.json's frozen_lists ({"<split>/<list>": sha256}); a frozen list missing from the split is refused too."""
    frozen = protocol().get("frozen_lists", {}) if frozen is None else frozen
    for key, sha in frozen.items():
        sname, lst = key.split("/", 1)
        if sname != name:
            continue
        got = sp.get("lists", {}).get(lst)
        if got is None or list_sha256(got) != sha:
            raise SystemExit(f"config/splits/{name}.json: list {lst!r} does not match its frozen sha256 in "
                             f"config/protocol.json (frozen_lists[{key!r}]); a frozen list is never edited")


def split(name):
    """The split file config/splits/<name>.json, its frozen lists checked against protocol.json (check_frozen)."""
    sp = _load(f"splits/{name}.json")
    check_frozen(name, sp)
    return sp


def expected_counts():
    return _load("expected_counts.json")


#: ptbxl_split option -> split file
PTBXL_SPLITS = {"by_patient_v2": "ptbxl_patient_v2", "legacy_lists": "ptbxl_legacy", "by_patient": "ptbxl_by_patient"}


def ptbxl_split_name():
    """The split file of the ptbxl_split switch: 'ptbxl_patient_v2' (by_patient_v2, the default). The options
    legacy_lists and by_patient are withdrawn (their lists were used during development, and the legacy test list
    is spent): selecting one is refused with the reason."""
    p = protocol()
    s = p["ptbxl_split"]
    if s in p.get("ptbxl_split_withdrawn", {}):
        raise SystemExit(f"config/protocol.json: ptbxl_split {s!r} is withdrawn: {p['ptbxl_split_withdrawn'][s]}")
    if s not in p["ptbxl_split_options"]:
        raise SystemExit(f"config/protocol.json: ptbxl_split {s!r} is not one of {list(p['ptbxl_split_options'])}")
    return PTBXL_SPLITS[s]


#: the data-use label of a list when its split file states none
DATA_USE = {"tune": "tuning (records used to fit or select the methods)",
            "validation": "validation (records seen during development)", "test": "test"}


def data_use(name, which):
    """The data-use label of list `which` of split `name`: the split file's ``data_use`` entry, else DATA_USE."""
    return split(name).get("data_use", {}).get(which, DATA_USE.get(which, which))


def scored_list(name):
    """The list a benchmark ranks on, from the test_set switch.

    Returns
    -------
    dict
        split (the split file's name), list ('validation' or 'test'), records, locked (True: the test list is
        locked, its scores must not be printed), disclosure (the sentence every report prints) and history (the
        list's history of use), data_use (the data-use label of its numbers).
    """
    sp = split(name)
    mode = protocol()["test_set"]
    if mode not in protocol()["test_set_options"]:
        raise SystemExit(f"config/protocol.json: test_set {mode!r} is not one of {list(protocol()['test_set_options'])}")
    # The switch exists because every annotated list was seen during development: the default prints validation
    # numbers and says so; "locked" scores only a fresh test list (PROTOCOL.md, "The locked test").
    which = "validation" if mode == "validation_disclosed" else "test"
    recs = list(sp["lists"].get(which, []))
    locked = which == "test" and bool(sp.get("test_locked", True))  # locked unless the split file says otherwise
    hist = sp.get("history", {}).get(which, "")
    use = data_use(name, which)
    if which == "validation":
        disc = (f"Scored list: `{name}` / validation ({len(recs)} records). Data use: {use} (test_set = "
                f"validation_disclosed, config/protocol.json). History: {hist}")
    elif locked:
        disc = (f"Scored list: `{name}` / test ({len(recs)} records), locked: the scores are not printed until "
                f"config/splits/{name}.json sets test_locked to false (test_set = locked).")
    else:
        disc = f"Scored list: `{name}` / test ({len(recs)} records), unlocked. History: {hist}"
    if which == "test" and not recs:
        disc = (f"Scored list: `{name}` / test: no fresh records exist for this database (every record was used "
                f"during development); nothing is scored (test_set = locked).")
    return {"split": name, "list": which, "records": recs, "locked": locked, "disclosure": disc, "history": hist,
            "data_use": use}


def tune_list(name):
    """The tuning list of split `name` (reported in an appendix, never ranked)."""
    return list(split(name)["lists"].get("tune", []))
