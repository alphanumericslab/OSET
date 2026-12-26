"""Build the stored record lists (config/splits/*.json) and the expected counts (config/expected_counts.json).

Run once, from the repository root, with the databases under the data root:

    python -m benchmarks.config.build_splits

The lists are then stored and read by every benchmark; they are never recomputed at run time. Inputs:
config/sources/ (the ecg-diagnosis split seed and PTB-XL id lists, copies of ecg-diagnosis
docs/delineation-results/ptbxl_*_ids.json), the RECORDS files, PTB-XL's ptbxl_database.csv (patient_id,
strat_fold, filename_hr) and PTB-XL+'s 12SL feature table.

Besides the development lists, it writes:

* ``ptbxl_patient_v2.json``, the PTB-XL split by patient that replaces the withdrawn ones: strat_fold 10 is the
  test pool, 9 the validation pool, 1-8 the training pool; every patient with any record in a previously used list
  (``ptbxl_legacy``: tune, validation, e2e and the spent test list; ``ptbxl_by_patient``: validation and test; the
  ecg-diagnosis tuning, held-out and end-to-end lists) is left out of all three pools, and a record is eligible
  only with its 500 Hz record and GE 12SL's global QRS onset, QRS end and T end (PTB-XL+). Test, validation and
  training are every eligible record of their pools. The sha256 of each list (``config.list_sha256``) goes into
  protocol.json's frozen_lists by hand: a benchmark refuses a list that does not match it. The test list was
  scored once on 2026-12-25 and is spent; the stored file records it (``test_locked`` false, ``spent``, ``history``),
  and a rebuild keeps that state (``keep_use_state``) and refuses to change the lists of a spent split.
* ``ludb_crossfit.json``, the 5-fold record-level cross-fitting of the LUDB records (protocol.json, crossfit): the
  record names sorted, permuted with numpy default_rng(seed), the i-th record of the permutation in fold
  (i mod 5) + 1.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import csv
import json
from collections import Counter

import numpy as np

from benchmarks.common import config, data
from benchmarks.common.config import CONFIG, SPLITS
from benchmarks.ecg_fiducial_points.scoring import qtdb_reference

SOURCES = CONFIG / "sources"
PTBXL_TEST_FOLD = 10            # strat_fold of the PTB-XL v2 test list (PTB-XL's recommended test fold; scored once, spent)
PTBXL_VAL_FOLD = 9              # strat_fold of the by-patient validation list (PTB-XL's recommended validation fold)
PTBXL_TUNE_FOLDS = (1, 2, 3, 4, 5, 6, 7, 8)     # strat_folds of the by-patient tuning list
PTBXL_LIST_N = 500              # count: records drawn for the by-patient validation list and the locked test list
PTBXL_DRAW_SEED = 96            # seed of numpy default_rng for those draws
PTBXL_V2 = "ptbxl_patient_v2"   # the split file of the PTB-XL split by patient (ptbxl_split = by_patient_v2)
#: the 12SL global points a PTB-XL record must have to be eligible for ptbxl_patient_v2 (PTB-XL+ 12sl_features.csv)
PTBXL_V2_SL_POINTS = ("QRS_On_Global", "QRS_Off_Global", "T_Off_Global")
#: the lists used before ptbxl_patient_v2, whose patients it leaves out: (split file, list)
PTBXL_USED = (("ptbxl_legacy", "tune"), ("ptbxl_legacy", "validation"), ("ptbxl_legacy", "e2e"),
              ("ptbxl_legacy", "test"), ("ptbxl_by_patient", "validation"), ("ptbxl_by_patient", "test"))
#: the ecg-diagnosis lists (config/sources/, copies of ecg-diagnosis docs/delineation-results/)
ECG_DIAGNOSIS_LISTS = ("ptbxl_tune_ids.json", "ptbxl_heldout_ids.json", "ptbxl_e2e_ids.json")
SPENT_LEGACY_TEST = ("SPENT: scored by benchmarks.ecg_fiducial_points.features_fusion (its 12SL rows, migration step 4b, "
                     "run of 2026-12-20) while it was locked, so it is no longer an untouched test list; never to be "
                     "used as a test list again. Its patients are left out of ptbxl_patient_v2.")
DATA_USE_DEV = {"tune": "tuning (records used to fit or select the methods)",
                "validation": "validation (records seen during development)",
                "test": "no fresh records (every record was seen during development)"}
HISTORY_DEV = ("used in ecg-diagnosis to choose and tune methods: the R98 default was chosen on all records; rounds "
               "R99-R107 were judged on this list (review item A1)")


def halves(names, seed):
    """ecg-diagnosis physionet_check.py: names sorted as strings, permuted with default_rng(seed), first half."""
    order = sorted(names)
    order = [order[i] for i in np.random.default_rng(seed).permutation(len(order))]
    h = len(order) // 2
    return order[:h], order[h:]


def dumps(obj, level=0):
    """JSON with one key per line and every list of numbers or strings on a single line (compact id lists)."""
    pad = " " * (level + 1)
    if isinstance(obj, dict):
        items = [f"{pad}{json.dumps(k)}: {dumps(v, level + 1)}" for k, v in obj.items()]
        return "{\n" + ",\n".join(items) + "\n" + " " * level + "}" if items else "{}"
    return json.dumps(obj)


#: the fields of a stored split that record its use: a rebuild keeps them once a list of the split is spent
USE_STATE = ("test_locked", "spent", "history", "data_use")


def keep_use_state(obj, stored):
    """`obj` (a rebuilt split) with the data-use state of the `stored` one, when the stored split has a spent list
    (its ``spent`` field is not empty): ``test_locked``, ``spent``, ``history`` and ``data_use`` are carried over, so
    a rebuild never turns a scored list back into a locked, unscored one. The rebuilt lists must then equal the
    stored ones (ValueError otherwise: the scores of a spent list belong to the stored records). A split without a
    spent list is returned as rebuilt."""
    if not stored or not stored.get("spent"):
        return obj
    if obj.get("lists") != stored.get("lists"):
        diff = sorted(k for k in set(obj.get("lists", {})) | set(stored.get("lists", {}))
                      if obj.get("lists", {}).get(k) != stored.get("lists", {}).get(k))
        raise ValueError(f"the rebuilt lists {diff} differ from the stored split, whose lists {stored['spent']} are "
                         "spent (scored): a spent split is not rebuilt with other records")
    out = dict(obj)
    for k in USE_STATE:
        if k in stored:
            out[k] = stored[k]
    return out


def write(name, obj, folder=None):
    """Write the split `name` into `folder` (default config/splits/), keeping the use state of a stored split with
    a spent list (keep_use_state)."""
    folder = SPLITS if folder is None else folder
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"{name}.json"
    stored = json.loads(path.read_text()) if path.is_file() else None
    try:
        obj = keep_use_state(obj, stored)
    except ValueError as e:
        raise SystemExit(f"{path.name}: {e}") from None
    path.write_text(dumps(obj) + "\n")


def annotated(db, seed, extra):
    tune, val = halves(data.records(db), seed)
    write(db, {"database": db, "derivation": f"RECORDS names sorted as strings, permuted with "
               f"numpy.random.default_rng({seed}).permutation; first half tune, rest validation (ecg-diagnosis "
               f"physionet_check.py, R95; config/sources/annotated_split.json)",
               "lists": {"tune": tune, "validation": val, "test": []}, "test_locked": True,
               "data_use": DATA_USE_DEV,
               "history": {"tune": "tuning half of ecg-diagnosis", "validation": HISTORY_DEV + extra,
                           "test": "no fresh records: every record was used during development"}})


def _positive(r, cols):
    try:
        return all(float(r[c]) > 0 for c in cols)
    except (KeyError, ValueError):
        return False


def ptbxl_tables(with_points=False):
    """({ecg_id: (patient_id, strat_fold)}, the ids with 12SL QT and QRS duration); with `with_points`, also the ids
    with the 12SL global points PTBXL_V2_SL_POINTS and the ids whose 500 Hz record (filename_hr) is present."""
    rows, hr = {}, set()
    with open(data.db_dir("ptbxl") / "ptbxl_database.csv", newline="") as f:
        for r in csv.DictReader(f):
            rows[int(r["ecg_id"])] = (int(float(r["patient_id"])), int(r["strat_fold"]))
            if with_points and (data.db_dir("ptbxl") / f"{r['filename_hr']}.hea").is_file():
                hr.add(int(r["ecg_id"]))
    sl, pts = set(), set()
    with open(data.db_dir("ptbxl_plus") / "features" / "12sl_features.csv", newline="", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            try:
                eid = int(float(r["ecg_id"]))
            except (KeyError, ValueError):
                continue
            if _positive(r, ("QT_Int_Global", "QRS_Dur_Global")):
                sl.add(eid)
            if _positive(r, PTBXL_V2_SL_POINTS):
                pts.add(eid)
    return (rows, sl, pts, hr) if with_points else (rows, sl)


def patients(ids, rows):
    return {rows[i][0] for i in ids if i in rows}


def ptbxl_splits():
    """{split name: split object} of the two PTB-XL splits, and the counts; regenerated exactly from PTB-XL's
    ptbxl_database.csv (patient_id, strat_fold), PTB-XL+'s 12SL features and config/sources/."""
    rows, sl = ptbxl_tables()
    tune = [int(r["ecg_id"]) for r in json.loads((SOURCES / "ptbxl_tune_ids.json").read_text())]
    held = [int(r["ecg_id"]) for r in json.loads((SOURCES / "ptbxl_heldout_ids.json").read_text())]
    e2e = json.loads((SOURCES / "ptbxl_e2e_ids.json").read_text())["ecg_ids"]
    used = patients(tune + held + e2e, rows)
    rng = np.random.default_rng(PTBXL_DRAW_SEED)
    pool = sorted(i for i, (p, f) in rows.items() if f == PTBXL_TEST_FOLD and p not in used and i in sl)
    test = sorted(int(i) for i in rng.choice(pool, PTBXL_LIST_N, replace=False))
    sets = {"tune": tune, "validation": held, "e2e": e2e}
    overlap = {f"{a}/{b}": {"records": len(set(sets[a]) & set(sets[b])),
                            "patients": len(patients(sets[a], rows) & patients(sets[b], rows))}
               for a, b in (("tune", "validation"), ("tune", "e2e"), ("validation", "e2e"))}
    out = {}
    out["ptbxl_legacy"] = {
        "database": "ptbxl", "derivation": "the ecg-diagnosis id lists (config/sources/), split by record, not by "
        "patient; test: a fresh draw (see ptbxl_by_patient)",
        "lists": {"tune": tune, "validation": held, "e2e": e2e, "test": test}, "test_locked": True,
        "withdrawn": "ptbxl_split = legacy_lists is withdrawn (protocol.json, ptbxl_split_withdrawn): the lists are "
                     "split by record, not by patient, and the test list is spent; the default is ptbxl_patient_v2",
        "spent": ["test"],
        "patient_overlaps": overlap,
        "data_use": {"tune": "tuning (the training records of the 12SL-trained Bayesian fusion)",
                     "validation": "validation (records seen during development)",
                     "e2e": "validation (records seen during development)",
                     "test": "spent (scored once while locked; not a test list)"},
        "history": {"tune": "the training records of the 12SL-trained Bayesian fusion (in sample for it)",
                    "validation": "the 500 'held-out' records: R107 selected the 12SL-trained fusion on them, and "
                    "rounds R99-R107 were judged on them (review item A1)",
                    "e2e": "the 1000 end-to-end records (seed 2030) that decided R99, R101, R104 and R107",
                    "test": "drawn for this split (not used by ecg-diagnosis). " + SPENT_LEGACY_TEST}}
    pval = sorted(i for i, (p, f) in rows.items() if f == PTBXL_VAL_FOLD and i in sl)
    val = sorted(int(i) for i in np.random.default_rng(PTBXL_DRAW_SEED).choice(pval, PTBXL_LIST_N, replace=False))
    tune_bp = sorted(i for i, (p, f) in rows.items() if f in PTBXL_TUNE_FOLDS)
    out["ptbxl_by_patient"] = {
        "database": "ptbxl", "derivation": f"PTB-XL strat_fold (patient-wise folds): tune folds {list(PTBXL_TUNE_FOLDS)}, "
        f"validation {PTBXL_LIST_N} records of fold {PTBXL_VAL_FOLD}, test {PTBXL_LIST_N} records of fold "
        f"{PTBXL_TEST_FOLD} whose patients are in none of the ecg-diagnosis lists; draws with "
        f"numpy.random.default_rng({PTBXL_DRAW_SEED}).choice among the records with 12SL QT and QRS duration",
        "lists": {"tune": tune_bp, "validation": val, "test": test}, "test_locked": True,
        "withdrawn": "ptbxl_split = by_patient is withdrawn (protocol.json, ptbxl_split_withdrawn): its test list is "
                     "the spent legacy test list; the default is ptbxl_patient_v2",
        "spent": ["test"],
        "data_use": {"tune": "tuning pool (never delineated by the benchmarks)",
                     "validation": "validation (drawn for this split; withdrawn)",
                     "test": "spent (the legacy test list, scored once while locked)"},
        "history": {"tune": "not used as such by ecg-diagnosis; the 12SL-trained fusion was trained on "
                    "ptbxl_legacy/tune, whose records spread over all folds (rows of its training records are "
                    "marked in sample)",
                    "validation": "not a list of ecg-diagnosis; some of its records or patients may be in the "
                    "ecg-diagnosis lists (counted in each report)",
                    "test": "the test list of ptbxl_legacy (the same 500 records). " + SPENT_LEGACY_TEST}}
    return out, {"ptbxl_legacy": {k: len(v) for k, v in sets.items()} | {"test": len(test)},
            "ptbxl_by_patient": {"tune": len(tune_bp), "validation": len(val), "test": len(test)},
            "ptbxl_patient_overlaps": overlap}


def _ids(name):
    """The ecg ids of a config/sources/ list (a list of {"ecg_id": ...}, or {"ecg_ids": [...]})."""
    obj = json.loads((SOURCES / name).read_text())
    return [int(r["ecg_id"]) for r in obj] if isinstance(obj, list) else [int(i) for i in obj["ecg_ids"]]


def ptbxl_v2(previous):
    """The split ptbxl_patient_v2 (see the module text) and its counts. `previous`: {split name: split object} of
    the earlier PTB-XL splits (ptbxl_splits), whose lists define the patients left out."""
    rows, _, pts, hr = ptbxl_tables(with_points=True)
    used_lists = {f"{n}/{lst}": [int(r) for r in previous[n]["lists"][lst]] for n, lst in PTBXL_USED}
    used_lists.update({f"ecg-diagnosis/{f}": _ids(f) for f in ECG_DIAGNOSIS_LISTS})
    used = set().union(*(patients(v, rows) for v in used_lists.values()))
    pools = {"test": (PTBXL_TEST_FOLD,), "validation": (PTBXL_VAL_FOLD,), "tune": PTBXL_TUNE_FOLDS}
    lists, counts = {}, {}
    for name, folds in pools.items():
        pool = [i for i, (p, f) in rows.items() if f in folds]
        left_out = [i for i in pool if rows[i][0] in used]
        no_data = [i for i in pool if rows[i][0] not in used and not (i in pts and i in hr)]
        keep = sorted(i for i in pool if rows[i][0] not in used and i in pts and i in hr)
        lists[name] = keep
        counts[name] = {"pool_records": len(pool), "pool_patients": len(patients(pool, rows)),
                        "excluded_records_used_patient": len(left_out),
                        "excluded_patients_used": len(patients(left_out, rows)),
                        "excluded_records_no_12sl_points_or_500hz": len(no_data),
                        "records": len(keep), "patients": len(patients(keep, rows))}
    # no patient may be in two pools (strat_fold is patient-wise; checked, not assumed)
    for a, b in (("test", "validation"), ("test", "tune"), ("validation", "tune")):
        assert not patients(lists[a], rows) & patients(lists[b], rows), (a, b)
    obj = {
        "database": "ptbxl",
        "derivation": (f"PTB-XL 1.0.3 strat_fold (patient-wise): test pool fold {PTBXL_TEST_FOLD}, validation pool "
                       f"fold {PTBXL_VAL_FOLD}, training pool folds {list(PTBXL_TUNE_FOLDS)}; each list is every "
                       "eligible record of its pool, sorted by ecg_id"),
        "exclusion_rule": ("a record is left out of every pool when its patient (ptbxl_database.csv patient_id) has "
                           "any record in a previously used list: "
                           + ", ".join(f"{n} '{lst}'" for n, lst in PTBXL_USED)
                           + " (config/splits/), and the ecg-diagnosis lists "
                           + ", ".join(ECG_DIAGNOSIS_LISTS) + " (config/sources/, copies of ecg-diagnosis "
                           "docs/delineation-results/); ptbxl_by_patient 'tune' (every record of folds 1-8) was never "
                           "delineated or scored, so it does not count as used (counting it would empty the training "
                           "pool)"),
        "eligibility": ("the 500 Hz record (filename_hr) is present and GE 12SL gives the global points "
                        + ", ".join(PTBXL_V2_SL_POINTS) + " (> 0) in PTB-XL+ 1.0.1 features/12sl_features.csv"),
        "used_lists": {k: len(v) for k, v in used_lists.items()},
        "excluded_patients": len(used),
        "counts": counts,
        "lists": {"tune": lists["tune"], "validation": lists["validation"], "test": lists["test"]},
        "test_locked": True,
        "data_use": {"tune": "training pool (records not seen during development; for benchmark-only refits)",
                     "validation": "validation (records not seen during development; fold 9)",
                     "test": "test (locked: records not seen during development; fold 10)"},
        "history": {"tune": "built 2026-12-23 for this split; not delineated or fitted before",
                    "validation": "built 2026-12-23 for this split; no score before",
                    "test": "built 2026-12-23 for this split; locked, never scored; unlocked only for the final run"},
        "frozen": "the sha256 of each list (benchmarks.common.config.list_sha256) is stored in config/protocol.json "
                  "frozen_lists; a list that does not match is refused",
    }
    return obj, {k: {"records": v["records"], "patients": v["patients"]} for k, v in counts.items()}


def fold_assignment(names, folds, seed):
    """{record: fold (1..folds)}: the names sorted, permuted with numpy default_rng(seed), the i-th record of the
    permutation in fold (i mod folds) + 1. Deterministic, disjoint and covering."""
    order = sorted(str(n) for n in names)
    perm = np.random.default_rng(seed).permutation(len(order))
    return {order[j]: int(i % folds) + 1 for i, j in enumerate(perm)}


def ludb_crossfit():
    """The split ludb_crossfit (5-fold record-level cross-fitting of LUDB; protocol.json crossfit)."""
    cf = config.protocol()["crossfit"]
    names = data.records("ludb")
    fa = fold_assignment(names, cf["folds"], cf["seed"])
    lists = {f"fold_{k}": sorted((r for r, f in fa.items() if f == k), key=int) for k in range(1, cf["folds"] + 1)}
    return {"database": "ludb",
            "derivation": (f"the {len(names)} LUDB record names sorted as strings, permuted with "
                           f"numpy.random.default_rng({cf['seed']}).permutation; the i-th record of the permutation "
                           f"in fold (i mod {cf['folds']}) + 1 (benchmarks.config.build_splits.fold_assignment; "
                           "seed and fold count: config/protocol.json, crossfit)"),
            "folds": cf["folds"], "seed": cf["seed"], "lists": lists, "test_locked": True,
            "data_use": {k: "cross-fitted validation (records seen during development; the trained method is "
                            "calibrated on the other folds only)" for k in lists},
            "history": {"all": "every LUDB record was seen during development (config/splits/ludb.json); the folds "
                               "only keep each record out of the calibration that scores it"}}


def ptbxl():
    """Write the PTB-XL splits (the development lists and ptbxl_patient_v2); returns their counts."""
    objs, c = ptbxl_splits()
    for name, obj in objs.items():
        write(name, obj)
    v2, c2 = ptbxl_v2(objs)
    write(PTBXL_V2, v2)
    c[PTBXL_V2] = c2
    return c


def counts():
    out = {}
    q = {"records": 0, "q1c_beats": 0, "q2c_beats": 0, "strata": Counter(), "type_sources": Counter()}
    for r in data.records("qtdb"):
        if data.has_ann("qtdb", r, "q1c"):
            q["records"] += 1
            beats = qtdb_reference(r, "q1c")
            q["q1c_beats"] += len(beats)
            q["strata"].update(b["stratum"] for b in beats)
            q["type_sources"].update(b["type_source"] for b in beats)
        if data.has_ann("qtdb", r, "q2c"):
            q["q2c_beats"] += sum(1 for s in data.ann("qtdb", r, "q2c")[1] if s in data.BEAT_CODES)
    q["strata"] = dict(sorted(q["strata"].items()))
    q["type_sources"] = dict(sorted(q["type_sources"].items()))
    out["qtdb"] = q
    out["ludb"] = {"records": len(data.records("ludb")),
                   "qrs_marks": sum(sum(1 for s in data.ann("ludb", r, ld)[1] if s == "N")
                                    for r in data.records("ludb") for ld in ("i", "ii", "iii", "avr", "avl", "avf",
                                                                             "v1", "v2", "v3", "v4", "v5", "v6"))}
    aami = set("NLRejaJSAVEF/fQ")
    out["mitdb"] = {"records": len(data.records("mitdb")),
                    "beats": sum(sum(1 for s in data.ann("mitdb", r, "atr")[1] if s in aami)
                                 for r in data.records("mitdb"))}
    for db in ("butpdb", "pwave"):
        out[db] = {"records": len(data.records(db)),
                   "p_marks": sum(len(data.ann(db, r, "pwave")[0]) for r in data.records(db))}
    out["nstdb"] = {"records": sum(1 for r in data.records("nstdb") if r[:3] in ("118", "119"))}
    out["edb"] = edb_counts()
    return out


def edb_split():
    """The European ST-T database split (the ST-level benchmark): every record is scored; no fresh records."""
    return {"database": "edb", "derivation": "every record (no tuning list)",
            "lists": {"tune": [], "validation": sorted(data.records("edb")), "test": []}, "test_locked": True,
            "data_use": {"validation": "validation (records seen during development)", "test": "no fresh records"},
            "history": {"validation": ("ecg-diagnosis scored the ST deviation at every ST-episode peak (368) during "
                                       "development and chose its baseline filter and ST reading on them (its "
                                       "delineation results, Section 4.6, Table 11)"),
                        "test": "no fresh records"}}


def edb_counts():
    """The record and ST-peak counts of the European ST-T database (benchmarks.ecg_st_level.reference.counts)."""
    from benchmarks.ecg_st_level import reference
    return reference.counts(data.records("edb"))


def main():
    src = json.loads((SOURCES / "annotated_split.json").read_text())
    annotated("ludb", src["seed"], "")
    annotated("qtdb", src["seed"], "")
    ds1, ds2 = [str(r) for r in src["mitdb_ds1"]], [str(r) for r in src["mitdb_ds2"]]
    paced = ["102", "104", "107", "217"]
    write("mitdb", {"database": "mitdb", "derivation": "DS1 / DS2 of de Chazal et al. 2004 "
                    "(doi:10.1109/TBME.2004.827359); the paced records 102, 104, 107, 217 in neither (AAMI EC57)",
                    "lists": {"tune": ds1, "validation": ds1, "test": ds2, "paced": paced,
                              "all": sorted(data.records("mitdb"))}, "test_locked": True,
                    "data_use": {"tune": "development (DS1)", "validation": "development (DS1; records seen during "
                                 "development)", "test": "test (DS2; reported during development by ecg-diagnosis, "
                                 "so not untouched; locked)", "paced": "paced records (in neither DS1 nor DS2)",
                                 "all": "every record (holds DS2)"},
                    "history": {"tune": "DS1, the development set", "validation": "DS1, the development set: the "
                                "R-peak detectors were developed with MIT-BIH results in view",
                                "test": "DS2, the test set of de Chazal et al.; ecg-diagnosis reported DS1 + DS2 "
                                "during development, so DS2 is not untouched; locked until the maintainer unlocks "
                                "it"}})
    nst = sorted(r for r in data.records("nstdb") if r[:3] in ("118", "119"))
    for db, recs in (("nstdb", nst), ("butpdb", data.records("butpdb")), ("pwave", data.records("pwave"))):
        write(db, {"database": db, "derivation": "every record (no tuning list)",
                   "lists": {"tune": [], "validation": sorted(recs), "test": []}, "test_locked": True,
                   "data_use": {"validation": "validation (records seen during development)",
                                "test": "no fresh records"},
                   "history": {"validation": "reported by ecg-diagnosis during development (snapshot tables)",
                               "test": "no fresh records"}})
    write("ludb_crossfit", ludb_crossfit())
    write("edb", edb_split())
    c = counts()
    c.update(ptbxl())
    (CONFIG / "expected_counts.json").write_text(json.dumps(c, indent=1) + "\n")
    print(json.dumps(c, indent=1))


if __name__ == "__main__":
    main()
