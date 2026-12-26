"""Smoke test of the benchmark suite (benchmarks/, not part of the oset package).

With the databases absent (an empty data root), every benchmark entry point must skip with a message and write
nothing. The shared code is exercised on synthetic data: the annotation reader, the one-to-one matching and the
window tiling (no event dropped silently), the keyed rows (misses counted, comparisons joined on keys), the
paired differences with their bootstrap intervals and the mark rule, the locked test list, the statistics, the figures and the report tables. The stored
record lists are checked for overlaps, and, when the databases are present, the record, beat and annotation counts
are checked against config/expected_counts.json so that a silent drop fails, and the wavedet reimplementation is
checked against the published table of Martinez et al. 2004 (marked slow). The protocol_version 2 helpers are
checked with known answers: the application aliases, the robust statistics, the bold rule, the frozen-list check and
the cross-fitting folds; and the ST-level and measurement sections: the EDB annotation parser and counts, the
sums-based statistics, the angle wrap, the unit transforms of the measurement entries, the chapter blocks and the
LaTeX escape.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import importlib
import itertools
import sys
from pathlib import Path

import numpy as np
import pytest

NEW = Path(__file__).resolve().parents[2]
if not (NEW / "benchmarks" / "__init__.py").exists():     # e.g. the tests of an sdist (benchmarks/ not shipped)
    pytest.skip("benchmarks/ is not in this tree", allow_module_level=True)
if str(NEW) not in sys.path:
    sys.path.insert(0, str(NEW))

ENTRY_POINTS = ("ecg_fiducial_points.ludb_lead", "ecg_fiducial_points.ludb_across", "ecg_fiducial_points.ludb_crossfit",
                "ecg_fiducial_points.qtdb", "ecg_fiducial_points.wavedet_martinez", "ecg_fiducial_points.pwave",
                "ecg_fiducial_points.ptbxl_12sl", "ecg_fiducial_points.ptbxl_unig", "ecg_fiducial_points.features_fusion",
                "ecg_fiducial_points.nstdb", "ecg_fiducial_points.timing", "ecg_fiducial_points.options", "ecg_r_peak_detection.mitdb",
                "ecg_r_peak_detection.ludb", "ecg_r_peak_detection.nstdb", "ecg_st_level.edb", "ecg_12lead_measurements.ptbxl_12sl")


@pytest.fixture(autouse=True)
def _no_archive(monkeypatch, tmp_path):
    """The smoke tests never write a run archive: archive mode off and the archive root in tmp_path."""
    monkeypatch.setenv("OSET_BENCH_ARCHIVE_MODE", "off")
    monkeypatch.setenv("OSET_BENCH_ARCHIVE", str(tmp_path / "archive"))
    monkeypatch.delenv("OSET_BENCH_RUN", raising=False)
    from benchmarks.common import archive
    archive.reset()
    yield
    archive.reset()


def test_application_aliases():
    """Every ecg-* folder of benchmarks/ is importable as benchmarks.ecg_<name> (found from the folder names), its
    benchmarks as submodules, and runnable with python -m."""
    import subprocess

    import benchmarks
    from benchmarks.common import report
    folders = sorted(p.name for p in (NEW / "benchmarks").iterdir() if p.is_dir() and p.name.startswith("ecg-")
                     and (p / "__init__.py").exists())  # an ecg-* folder without code is a document, not an application
    assert folders == sorted(report.APPLICATIONS)
    for f in folders:
        mod = importlib.import_module("benchmarks." + benchmarks.module_name(f))
        assert Path(mod.__file__).parent.name == f
        for b in report.ORDER[f]:
            assert importlib.import_module(report.module(f, b)).main
    assert benchmarks.module_name("ecg-r-peak-detection") == "ecg_r_peak_detection"
    assert [p.name for p in benchmarks.application_folders()] == folders
    env = {"PYTHONPATH": str(NEW) + ":" + ":".join(sys.path), "PATH": "/usr/bin:/bin"}
    r = subprocess.run([sys.executable, "-m", "benchmarks.ecg_fiducial_points.qtdb", "--help"], cwd=NEW, env=env,
                       capture_output=True, text=True, timeout=120, check=False)
    assert r.returncode == 0 and "usage" in r.stdout


@pytest.mark.parametrize("name", ENTRY_POINTS)
def test_entry_point_skips_without_data(name, tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("OSET_DATA_ROOT", str(tmp_path / "no-data"))
    out = tmp_path / "results"
    mod = importlib.import_module(f"benchmarks.{name}")
    assert mod.main(["--out", str(out)]) is None
    msg = capsys.readouterr().out
    assert "skipped: database(s) not found" in msg
    assert not out.exists()


def test_annotation_reader_roundtrip(tmp_path):
    from benchmarks.common.data import read_annotations
    # '(' at 10, 'N' at 25 (+ an aux string of 3 bytes), ')' at 40, SKIP of 100000 samples, 't' at 100040
    words = [39 << 10 | 10, 1 << 10 | 15, 63 << 10 | 3, int.from_bytes(b"ab", "little"),
             int.from_bytes(b"c\0", "little"), 40 << 10 | 15, 59 << 10, 1, 100000 - 65536, 27 << 10 | 0, 0]
    np.asarray(words, dtype="<u2").tofile(tmp_path / "rec.atr")
    s, y = read_annotations(tmp_path / "rec", "atr")
    assert y == ["(", "N", ")", "t"]
    assert list(s) == [10, 25, 40, 100040]


def test_signal_readers_name_unnamed_signals(tmp_path):
    """read_signals, header and bayes_calibrate.read_wfdb name an unnamed signal ECG1, ECG2, ... alike."""
    pytest.importorskip("wfdbx")
    from benchmarks.common.data import header, read_signals
    from benchmarks.ecg_fiducial_points.bayes_calibrate import read_wfdb
    np.array([[1, 2], [3, 4], [5, 6]], dtype="<i2").tofile(tmp_path / "rec.dat")
    (tmp_path / "rec.hea").write_text("rec 2 250 3\nrec.dat 16 200/mV 16 0 1 0 0\n"
                                      "rec.dat 16 200/mV 16 0 2 0 0 II\n")
    x, fs, names = read_signals(tmp_path / "rec")
    assert names == ["ECG1", "II"] and fs == 250.0
    np.testing.assert_allclose(x, [[0.005, 0.015, 0.025], [0.01, 0.02, 0.03]])
    assert header(tmp_path / "rec")[1] == names
    assert read_wfdb(tmp_path / "rec")[2] == names


def test_matching_counts_every_event():
    from benchmarks.common import matching, windows
    pairs, missed, false = matching.match([100, 200, 300, 400], [102, 199, 260, 405, 900], 10)
    assert pairs == [(0, 0), (1, 1), (3, 3)] and missed == [2] and false == [2, 4]
    matching.check_counts(4, 5, pairs, missed, false)
    with pytest.raises(AssertionError):
        matching.check_counts(5, 5, pairs, missed, false)
    # a detection is used once: the closer reference wins it
    pairs, missed, _ = matching.match([100, 104], [103], 10)
    assert pairs == [(1, 0)] and missed == [0]
    # the window cores tile the span without gaps or overlaps
    w = windows.windows(10_000, 100.0, 10.0, 1.0, 0, 10_000)
    assert w[0][2] == 0 and w[-1][3] == 10_000
    assert all(a[3] == b[2] for a, b in itertools.pairwise(w))
    assert all(s <= c0 and c1 <= e for s, e, c0, c1 in w)


def test_matching_is_optimal():
    """Known answers: greedy closest-first pairs 10-6 and loses both other events; the optimal rule pairs 0-6 and
    10-17."""
    from benchmarks.common import matching
    assert matching.match([0, 10], [6, 17], 7) == ([(0, 0), (1, 1)], [], [])
    # the largest number of pairs first, then the smallest total distance
    assert matching.match([0, 10, 20], [5, 15], 5)[0] in ([(0, 0), (1, 1)], [(1, 0), (2, 1)])
    assert matching.match([0, 10], [9], 10) == ([(1, 0)], [0], [])
    assert matching.match([0, 10], [5], 5) == ([(0, 0)], [1], [])          # tie: the earlier reference
    assert matching.match([], [1, 2], 5) == ([], [], [0, 1])
    assert matching.match([0], [], 5) == ([], [0], [])
    # beyond the tolerance there is no pair, however close the rest
    assert matching.match([0], [7.5], 7) == ([], [0], [0])
    # brute force on random events: the optimal count is the largest one-to-one matching
    rng = np.random.default_rng(0)
    for _ in range(50):
        r, d = np.sort(rng.uniform(0, 100, 6)), np.sort(rng.uniform(0, 100, 6))
        best = max(sum(1 for i, j in enumerate(perm) if abs(r[i] - d[j]) <= 8)
                   for perm in itertools.permutations(range(6)))
        assert len(matching.match(r, d, 8)[0]) == best


def test_rows_count_misses_and_join_on_keys():
    from benchmarks.common import stats
    from benchmarks.ecg_fiducial_points import framework
    from benchmarks.ecg_fiducial_points.scoring import Rows, score_beat
    fs = 250.0
    ref = {"r": 150, "p_onset": 100, "qrs_onset": 140, "qrs_offset": 165, "t_offset": 260}
    rows = Rows()
    pts = {"p_onset": 101, "qrs_onset": 141, "qrs_offset": 166, "t_offset": 262}
    score_beat(rows, "r1", 150, "global", "N", ref, pts, 150, 151, fs, True)
    # a second reference beat the method did not detect: every point is a miss, not an exclusion
    score_beat(rows, "r1", 400, "global", "N", {k: v + 250 for k, v in ref.items()}, {}, 400, None, fs, False)
    a = rows.arrays()
    ev = framework.point_eval(a, "qrs_onset", 150.0, boot=False)
    assert ev["ref_n"] == 2 and ev["tp"] == 1 and ev["fn"] == 1 and ev["fp"] == 0
    assert ev["err"]["n"] == 1 and ev["err"]["mean"] == 4.0
    ev = framework.point_eval(a, "QT", 150.0, boot=False)
    assert ev["err"]["mean"] == 4.0
    # QRS onset 4 ms off is within its CSE tolerance; the missed beat counts in the denominator
    assert framework.point_eval(a, "qrs_onset", 150.0, boot=False)["se_cse"] == 0.5
    # a pair beyond the tolerance is an FN and an FP, and stays out of the error statistics
    ev = framework.point_eval(a, "qrs_onset", 3.0, boot=False)
    assert ev["tp"] == 0 and ev["fn"] == 2 and ev["fp"] == 1 and ev["beyond"] == 1 and ev["err"] is None
    k = framework.keyed(a, "qrs_onset")
    assert list(k) == [("r1", 150.0, "global", "qrs_onset")]
    p = stats.paired({("a", i): ("a" if i < 5 else "b", 2.0) for i in range(10)},
                     {("a", i): ("a" if i < 5 else "b", 1.0) for i in range(12)}, 50, 0)
    assert p["n"] == 10 and p["only_b"] == 2 and p["d_rms"] == -1.0


def test_paired_difference_interval_known_answers():
    """The 95 % bootstrap interval of a paired difference, known answers with two records (a resample holds both
    records with probability 1/2, or one of them twice with probability 1/4 each, so the 2.5 and 97.5 percentiles
    are the two one-record values).

    Reference a: errors (2, 2) in r1 and (4, 4) in r2; method b: 1 everywhere. RMS(b) - RMS(a) is 1 - sqrt(10) on
    both records, 1 - 2 = -1 on r1 alone and 1 - 4 = -3 on r2 alone: interval (-3, -1), wholly below 0, marked.
    Method c: errors (4, 4) in r1 and (2, 2) in r2, the reference's records swapped: the difference is 0, +2 on r1
    alone and -2 on r2 alone: interval (-2, +2), includes 0, not marked. The intervals are not adjusted: a table
    of 40 comparisons at the 95 % level expects 2 marks by chance."""
    from benchmarks.common import config, stats
    nb, seed = config.protocol()["bootstrap"]["resamples"], config.protocol()["bootstrap"]["seed"]
    a = {("r1", 0): ("r1", 2.0), ("r1", 1): ("r1", 2.0), ("r2", 0): ("r2", 4.0), ("r2", 1): ("r2", 4.0)}
    b = {k: (r, 1.0) for k, (r, _) in a.items()}
    c = {k: (r, 6.0 - e) for k, (r, e) in a.items()}
    q = stats.paired(a, b, nb, seed)
    assert q["n"] == 4 and q["records"] == 2
    assert np.isclose(q["d_rms"], 1.0 - np.sqrt(10.0)) and np.allclose(q["d_rms_ci"], (-3.0, -1.0))
    assert stats.excludes_zero(q["d_rms_ci"]) and stats.highlight(q["d_rms_ci"])
    assert not stats.highlight(q["d_rms_ci"], higher=True)                  # the wrong side for a rate
    assert q["d_rms_p"] == 1.0 / nb                                         # the unadjusted p, floored at 1 / B
    q = stats.paired(a, c, nb, seed)
    assert q["d_rms"] == 0.0 and np.allclose(q["d_rms_ci"], (-2.0, 2.0))
    assert not stats.excludes_zero(q["d_rms_ci"]) and not stats.highlight(q["d_rms_ci"]) and q["d_rms_p"] == 1.0
    # the same seed gives the same interval (a page rebuilt from the same run prints the same marks)
    assert stats.paired(a, c, nb, seed)["d_rms_ci"] == q["d_rms_ci"]
    # no adjusted p value is computed anywhere
    assert not [k for k in q if k.endswith(("_adj", "_adjusted"))] and not hasattr(stats, "bh")
    assert stats.expected_by_chance(40) == pytest.approx(2.0)
    # a difference of two rates on the same records (Se): b finds 9 of 10 in each record, a 5 of 10
    r = stats.paired_ratio([5, 5, 5], [10, 10, 10], [9, 9, 9], [10, 10, 10], nb, seed)
    assert r["d"] == pytest.approx(0.4) and np.allclose(r["ci"], (0.4, 0.4)) and stats.highlight(r["ci"], higher=True)


def test_bootstrap_known_answers():
    """Two records, errors (1, 1) and (3, 3): a resample holds both records with probability 1/2 (pooled mean 2) or
    one record twice with probability 1/4 each (mean 1 or 3), so the 2.5 and 97.5 percentiles of the resampled mean
    are 1 and 3; the SD of a resample is 1 or 0. A paired difference that is the same in every record has a
    degenerate interval and p = 1 / B."""
    from benchmarks.common import stats
    nb = 4000
    c = stats.boot_error_ci([1.0, 1.0, 3.0, 3.0], ["a", "a", "b", "b"], nb, 0)
    assert c["mean"] == (1.0, 3.0) and c["median"] == (1.0, 3.0) and c["sd"] == (0.0, 1.0)
    assert c["mae"] == (1.0, 3.0) and c["mean_within_sd"] == (0.0, 0.0) and c["gross"] == (0.0, 0.0)
    w = stats._weights(2, nb, 0)
    assert np.all(w.sum(axis=1) == 2)
    share = np.mean(w[:, 0] == 1)                                       # both records drawn
    assert abs(share - 0.5) < 0.03
    # every record lower by exactly 1 ms: interval [-1, -1], p at its floor 1 / B
    a = {("r", i): (f"r{i % 5}", 2.0) for i in range(20)}
    b = {("r", i): (f"r{i % 5}", 1.0) for i in range(20)}
    p = stats.paired(a, b, nb, 0)
    assert p["d_rms"] == -1.0 and p["d_rms_ci"] == (-1.0, -1.0) and p["p"] == 1.0 / nb
    # within-record SD uses n - 1
    e = stats.error_stats([1.0, 3.0, 5.0, 7.0], ["a", "a", "b", "b"])
    assert np.isclose(e["mean_within_sd"], np.std([1.0, 3.0], ddof=1))
    # a ratio that is the same in every record has a degenerate interval
    assert stats.boot_ratio_ci([1, 2, 3], [2, 4, 6], 500, 0) == (0.5, 0.5)


def test_locked_test_list_is_not_printed(monkeypatch):
    from benchmarks.common import config
    prot = dict(config.protocol(), test_set="locked")
    monkeypatch.setattr(config, "protocol", lambda: prot)
    sl = config.scored_list("ptbxl_patient_v2")
    sp = config.split("ptbxl_patient_v2")
    if sp.get("test_locked", True):
        assert sl["list"] == "test" and sl["locked"] and "locked" in sl["disclosure"]
    else:
        # scored once (2026-12-25) and unlocked: the list is spent and its history says so
        assert sl["list"] == "test" and not sl["locked"] and "test" in sp["spent"]
        assert "scored" in sp["history"]["test"] and "unlocked" in sl["disclosure"]
    # a split whose test list is locked is not printed
    monkeypatch.setattr(config, "split", lambda name, _s=config.split: dict(_s(name), test_locked=True))
    sl = config.scored_list("ptbxl_patient_v2")
    assert sl["locked"] and "locked" in sl["disclosure"]
    monkeypatch.undo()
    monkeypatch.setattr(config, "protocol", lambda: prot)
    # the withdrawn PTB-XL splits are refused
    for name in ("legacy_lists", "by_patient"):
        monkeypatch.setattr(config, "protocol", lambda name=name: dict(prot, ptbxl_split=name))
        with pytest.raises(SystemExit):
            config.ptbxl_split_name()
    sl = config.scored_list("qtdb")
    assert sl["records"] == [] and "no fresh records" in sl["disclosure"]


def test_stored_lists():
    from benchmarks.common import config
    exp = config.expected_counts()
    for name in ("ludb", "qtdb", "mitdb", "ptbxl_legacy", "ptbxl_by_patient", "ptbxl_patient_v2"):
        lists = {k: set(map(str, v)) for k, v in config.split(name)["lists"].items()}
        # no scored list shares a record with the test list; MIT-BIH DS1 is both the tuning and the validation list
        assert not lists["test"] & (lists["tune"] | lists["validation"]), name
        assert name == "mitdb" or not lists["tune"] & lists["validation"], name
    assert len(config.split("ptbxl_legacy")["lists"]["validation"]) == exp["ptbxl_legacy"]["validation"]
    lg = config.split("ptbxl_legacy")["lists"]
    assert not set(lg["test"]) & (set(lg["tune"]) | set(lg["validation"]) | set(lg["e2e"]))
    assert exp["qtdb"]["q1c_beats"] == 3623 and sum(exp["qtdb"]["strata"].values()) == 3623
    # PTB-XL v2: no patient in two pools, none of a list used before; the legacy test list is spent
    v2 = config.split("ptbxl_patient_v2")
    assert v2["counts"]["test"]["records"] == len(v2["lists"]["test"]) == exp["ptbxl_patient_v2"]["test"]["records"]
    assert not set(map(str, v2["lists"]["test"])) & set(map(str, lg["test"]))
    assert "test" in config.split("ptbxl_legacy").get("spent", [])
    # every split states the data use of its lists
    for name in ("ludb", "qtdb", "mitdb", "nstdb", "ptbxl_patient_v2", "ludb_crossfit"):
        sp = config.split(name)
        assert {k for k, v in sp["lists"].items() if v} <= set(sp["data_use"]), name


def test_data_splits_table():
    """The split table every page opens with: each application has its databases, each named list exists, the
    PTB-XL patient counts match the lists and no two of its lists share a patient, and the counts are the lists'."""
    import json

    from benchmarks.common import config, report, splits
    sp = splits.spec()
    assert set(report.APPLICATIONS) <= set(sp["applications"])
    for app, dbs in sp["applications"].items():
        assert set(dbs) <= set(sp["databases"]), app
    for db, d in sp["databases"].items():
        entries = d["training"] + [d["validation"]] + ([d["test"]] if d.get("test") else [])
        assert d.get("test") or d.get("no_test"), db
        for e in entries:
            assert splits.records_of(e), (db, e)
    subj = json.loads((config.CONFIG / "split_subjects.json").read_text())["lists"]
    for k, v in subj.items():
        name, lst = k.split("/")
        assert v["records"] == len(config.split(name)["lists"][lst]), k
        assert not any(v["shared_subjects"].values()), k
    v2 = config.split("ptbxl_patient_v2")["counts"]
    for lst in ("validation", "test"):
        assert subj[f"ptbxl_patient_v2/{lst}"]["subjects"] == v2[lst]["patients"]
    rows = splits.rows()
    assert all(len(r) == len(splits.HEADER) for r in rows)
    assert "1,341 records (1,233 subjects)" in splits.markdown(["ptbxl"])


def test_ptbxl_by_patient_regenerates():
    """config/splits/ptbxl_by_patient.json and ptbxl_patient_v2.json are regenerated exactly from PTB-XL's
    strat_fold, with no patient shared between the v2 pools."""
    import json

    from benchmarks.common import config, data
    missing = data.require("ptbxl", "ptbxl_plus")
    if missing:
        pytest.skip(missing)
    from benchmarks.config.build_splits import keep_use_state, ptbxl_splits, ptbxl_v2
    objs, _ = ptbxl_splits()
    objs["ptbxl_patient_v2"] = ptbxl_v2(objs)[0]
    for name in ("ptbxl_by_patient", "ptbxl_legacy", "ptbxl_patient_v2"):
        stored = config.split(name)  # its recorded use (a spent list) is kept by a rebuild, as in build_splits
        assert json.loads(json.dumps(keep_use_state(objs[name], stored))) == stored, name


def test_counts_against_the_databases():
    from benchmarks.common import config, data
    from benchmarks.ecg_fiducial_points.scoring import qtdb_reference
    missing = data.require("qtdb", "ludb", "mitdb")
    if missing:
        pytest.skip(missing)
    pytest.importorskip("wfdbx")  # the records are read with WFDB-x (optional: pip install wfdb-x)
    exp = config.expected_counts()
    recs = [r for r in data.records("qtdb") if data.has_ann("qtdb", r, "q1c")]
    beats = [b for r in recs for b in qtdb_reference(r, "q1c")]
    assert len(recs) == exp["qtdb"]["records"] and len(beats) == exp["qtdb"]["q1c_beats"]
    for st, n in exp["qtdb"]["strata"].items():
        assert sum(1 for b in beats if b["stratum"] == st) == n
    # Beat types from the source database's labels (.atr), else from q1c (OSET decision 27).
    for src, n in exp["qtdb"]["type_sources"].items():
        assert sum(1 for b in beats if b["type_source"] == src) == n
    sp = config.split("qtdb")["lists"]
    assert sorted(sp["tune"] + sp["validation"]) == sorted(data.records("qtdb"))
    # sel232 is scored (decision 27): its 30 q1c beats are all S and the record is in the tuning list.
    s232 = qtdb_reference("sel232", "q1c")
    assert len(s232) == 30 and {b["stratum"] for b in s232} == {"S"} and "sel232" in sp["tune"]
    assert len(data.records("ludb")) == exp["ludb"]["records"]
    assert len(data.records("mitdb")) == exp["mitdb"]["records"]
    from benchmarks.ecg_r_peak_detection.detectors import reference_beats
    assert sum(len(reference_beats(r)) for r in data.records("mitdb")) == exp["mitdb"]["beats"]


# The checks of the wavedet reproduction that fail today (docs/TODO.md, T37). Each is strict: it fails the suite when it starts
# passing, so the list is kept honest.
WAVEDET_KNOWN_GAPS = {
    ("p_onset", "m"): "a tail of 6 records (sel853, sele0411, sele0122, sel42, sele0110, sele0405) with the P wave "
                      "40-140 ms early; the core beats are unbiased",
    ("p_onset", "s"): "the same 6-record tail widens the within-record SD",
    ("p_offset", "m"): "the P end is early by about two samples in the core (median -8 ms), cause open",
    ("qrs_onset", "m"): "the reimplementation is unbiased (-0.4 ms) where the paper reports +4.6 ms, cause open",
}
WAVEDET_CHECKS = [(k, st) for k in ("p_onset", "p_offset", "qrs_onset", "qrs_offset", "t_offset") for st in ("m", "s")]


@pytest.fixture(scope="module")
def wavedet_martinez_run(tmp_path_factory):
    """One run of ecg_fiducial_points.wavedet_martinez (minutes; the delineations are cached), or a skip without QTDB."""
    from benchmarks.common import data
    missing = data.require("qtdb")
    if missing:
        pytest.skip(missing)
    pytest.importorskip("wfdbx")  # the records are read with WFDB-x (optional: pip install wfdb-x)
    from benchmarks.ecg_fiducial_points.wavedet_martinez.benchmark import main
    return main(["--out", str(tmp_path_factory.mktemp("wavedet_martinez")), "--allow-dirty"])


@pytest.mark.slow
@pytest.mark.parametrize("point,stat", [
    pytest.param(k, st, marks=pytest.mark.xfail(strict=True, reason=WAVEDET_KNOWN_GAPS[(k, st)]))
    if (k, st) in WAVEDET_KNOWN_GAPS else (k, st) for k, st in WAVEDET_CHECKS])
def test_wavedet_reproduces_martinez_2004(wavedet_martinez_run, point, stat):
    """The wavedet reimplementation, run as Martinez et al. 2004 ran it (variant faithful_raw, the channel with less error per
    point, every q1c beat, the paper's m and s), reproduces Table III within one s_CSE: |m - m_paper| <= s_CSE and
    |s - s_paper| <= s_CSE, where s_CSE is half the 2 s_CSE of Table III's last row (config/protocol.json). The
    reason for this bound: s_CSE is the CSE between-expert SD of the point, so a difference within it is below the
    disagreement of the cardiologists themselves (docs/TODO.md, T37). The checks that fail today are strict xfails."""
    from benchmarks.common import config
    from benchmarks.ecg_fiducial_points.wavedet_martinez.benchmark import MARTINEZ, REPRODUCING
    s_cse = config.protocol()["cse_tolerance_ms"][point] / 2
    e = wavedet_martinez_run[REPRODUCING]["best"][point]["err"]
    port, paper = (e["mean"], MARTINEZ[point][0]) if stat == "m" else (e["mean_within_sd"], MARTINEZ[point][1])
    assert abs(port - paper) <= s_cse, (point, stat, port, paper, s_cse)


@pytest.mark.slow
def test_wavedet_baseline_removal_does_not_shift_p(wavedet_martinez_run):
    """The benchmark's median baseline removal (variant faithful) moves no P mean of the reproducing variant by more
    than one QTDB sample, so it is not the cause of the early P points (docs/TODO.md, T37)."""
    from benchmarks.ecg_fiducial_points.qtdb.benchmark import QTDB_FS
    from benchmarks.ecg_fiducial_points.wavedet_martinez.benchmark import REPRODUCING
    sample_ms = 1000.0 / QTDB_FS        # ms: one QTDB sample
    ev = wavedet_martinez_run
    for k in ("p_onset", "p_peak", "p_offset"):
        d = ev["faithful"]["best"][k]["err"]["mean"] - ev[REPRODUCING]["best"][k]["err"]["mean"]
        assert abs(d) <= sample_ms, (k, d)


def test_statistics_report_and_figure(tmp_path):
    from benchmarks.common import report, stats, style
    e = np.arange(-10.0, 11.0)
    s = stats.error_stats(e, ["a"] * 10 + ["b"] * 11)
    assert s["n"] == 21 and abs(s["mean"]) < 1e-12 and s["records"] == 2
    assert abs(s["rms"] - np.sqrt(np.mean(e ** 2))) < 1e-12
    ci = stats.boot_error_ci(e, ["a"] * 10 + ["b"] * 11, 50, 0)
    assert set(ci) >= {"mean", "sd", "rms", "median", "mae", "p5", "p95", "sd_trim90", "gross", "mean_within_sd",
                       "rms_rec_median"}
    assert abs(stats.sampling_floor_ms(500.0) - 2.0 / np.sqrt(6.0)) < 1e-12
    md = report.table(["Method", "RMS"], [["a", 2.0], ["b", report.bold("1.0")]], [None, None])
    assert "| b | **1.0** |" in md and "| a | 2.0 |" in md
    rng = np.random.default_rng(0)
    ref = rng.normal(400.0, 30.0, 40)
    fig = style.agreement_grid([("m", 0, np.c_[ref, ref + rng.normal(0, 5, 40)],
                                 {"mean": (-1.0, 1.0), "loa_lo": (-12.0, -8.0), "loa_hi": (8.0, 12.0)})],
                               "QT interval (ms)", "ref", {"sampling": 1.0, "interobserver": 10.0, "spread": -5.0})
    pdf, png = style.save(fig, tmp_path, "qt")
    assert (tmp_path / pdf).stat().st_size > 0 and (tmp_path / png).stat().st_size > 0
    fig = style.ecdf_grid([("QT", [("m", 0, np.abs(rng.normal(0, 10, 50)))])])
    assert style.save(fig, tmp_path, "ecdf")


def _method_groups():
    from benchmarks.common import config, models
    mj = config.methods()
    return [m for groups in models.GROUPS.values() for g, *_ in groups for m in mj[g]]


def test_every_model_names_an_oset_function():
    """Every OSET model of config/methods.json names the fully qualified OSET function it calls (and the function of
    its points and its preprocessing), each importable, with its Python source file; its label ends in " (OSET)".
    The external comparison methods are checked by test_external_models_are_not_oset."""
    from benchmarks.common import models
    for m in _method_groups():
        if m.get("external"):
            continue
        assert m["label"].endswith(" (OSET)"), m["label"]
        for f in filter(None, (m["function"], m.get("points_by"), m.get("preprocess"))):
            mod, name = f.rsplit(".", 1)
            assert callable(getattr(importlib.import_module(mod), name)), f
            assert models.sources(f)[0] is not None, f
    labels = [m["label"] for m in _method_groups()]
    assert not any("ours" in s.lower() for s in labels)


def test_external_models_are_not_oset():
    """The external comparison methods (config/methods.json, external_delineators) carry no " (OSET)", their labels
    are those of METHODS in benchmarks/common/external/records.py, and every models table says "external, not OSET" for
    them, linked to benchmarks/common/external/README.md instead of an OSET source."""
    from benchmarks.common import config, models
    from benchmarks.common.data import NEW
    from benchmarks.common.external import records
    from benchmarks.ecg_fiducial_points import framework
    from benchmarks.ecg_fiducial_points import methods as M
    ext = config.methods()["external_delineators"]
    assert [m["key"] for m in ext] == list(records.METHODS) == list(M.EXTERNAL)
    for m in ext:
        assert m["external"] is True and "(OSET)" not in m["label"], m["label"]
        assert m["label"] == records.METHODS[m["key"]][0]
        assert M.is_external(m["key"]) and M.label(m["key"]) == m["label"]
    table = models.models_table("ecg-fiducial-points", NEW / "benchmarks")
    rows = [ln for ln in table.splitlines() if any(ln.startswith(f"| {m['label']} |") for m in ext)]
    assert len(rows) == len(ext)
    for ln in rows:
        assert "external, not OSET" in ln and "(common/external/README.md)" in ln and "python/src" not in ln
    folder = NEW / "benchmarks" / "ecg-fiducial-points" / "qtdb" / "results" / "LATEST"
    md = framework.methods_table(["per_beat_median", *M.EXTERNAL], folder)
    for m in ext:
        ln = next(x for x in md.splitlines() if x.startswith(f"| {m['label']} |"))
        assert "external, not OSET" in ln and "(../../../../common/external/README.md)" in ln
        assert framework.EXTERNAL_TRAINING in ln
    assert "never references" in md
    # OSET's methods only, on request; the default set holds the external ones after OSET's
    assert not any(M.is_external(k) for k in M.selected("oset"))
    assert M.selected()[-len(ext):] == list(M.EXTERNAL)


def test_raw_code_covers_the_external_methods():
    """The cache key covers the code of the external methods (common/runner.RAW_CODE), every file of it exists."""
    from benchmarks.common import runner
    for f in ("records.py", "marks.py", "ecgkit.py", "neurokit.py", "ecgkit_wavedet_batch.m"):
        assert f"common/external/{f}" in runner.RAW_CODE
    for f in runner.RAW_CODE:
        assert (runner.BENCH / f).is_file(), f
    assert {"external", "r_source"} <= set(runner.CALL_FIELDS)


def _ludb_raw(beat_leads):
    """A raw output of one window (raw.record's layout) with three beats, the second not dominant; with
    `beat_leads`, the method's own per-beat lead points (the external methods' layout)."""
    r = [1000, 1400, 1800]
    beats = [{"qrs_onset": v - 20, "qrs_offset": v + 40, "t_offset": v + 200} for v in r]
    w = {"start": 0, "core": [0, 5000], "r": r, "beats": beats, "dominant": [True, False, True],
         "global": {"qrs_onset": 480, "qrs_offset": 540, "t_offset": 700}, "avg_center": 500,
         "lead_points": {"II": {"qrs_onset": 470, "qrs_offset": 545, "t_offset": 705}}}
    if beat_leads:
        w["beat_leads"] = [{"II": {"qrs_onset": v - 30, "qrs_offset": v + 50, "t_offset": None}} for v in r]
    return {"fs": 500.0, "windows": [w]}


def test_ludb_rows_beat_leads(monkeypatch):
    """scoring.ludb_rows: without beat_leads (OSET's methods), a lead point is the window's template point shifted
    by the beat's QRS-onset shift, on dominant beats only; with beat_leads (the external methods), the k-th kept beat
    of the window takes beat_leads[k] (record samples), on every matched beat."""
    from benchmarks.ecg_fiducial_points import scoring
    ref = [{"id": v, "lead": {"II": {"r": v, "qrs_onset": v - 25, "qrs_offset": v + 45, "t_offset": v + 210}},
            "across": {"qrs_onset": v - 25, "qrs_offset": v + 45, "t_offset": v + 210}, "spread": {}, "n_leads": 1}
           for v in (1002, 1398, 1801)]
    monkeypatch.setattr(scoring, "ludb_reference", lambda rec, fs=500.0: ref)
    ms = 2.0                    # ms per sample at 500 Hz

    def lead_vals(raw):
        _, ld = scoring.ludb_rows(raw, "1")
        a = ld.arrays()
        return {(int(b), k): v for b, k, v in zip(a["beat"], a["point"], a["val"])}

    old = lead_vals(_ludb_raw(False))
    # template path: beat 0 is dominant; its shift is (980 - 480) = 500, so QRS onset 470 + 500 = 970
    assert old[(1002, "qrs_onset")] == (970 - 1002) * ms and old[(1002, "t_offset")] == (1205 - 1002) * ms
    assert np.isnan(old[(1398, "qrs_onset")])          # not dominant: a miss
    new = lead_vals(_ludb_raw(True))
    for b, v in ((1002, 1000), (1398, 1400), (1801, 1800)):
        assert new[(b, "qrs_onset")] == (v - 30 - b) * ms and new[(b, "qrs_offset")] == (v + 50 - b) * ms
        assert np.isnan(new[(b, "t_offset")])         # the method gives none: a miss
    # the across-lead rows do not depend on beat_leads
    a0, a1 = (scoring.ludb_rows(_ludb_raw(f), "1")[0].cols for f in (False, True))
    assert a0 == a1


def _write_uncalibrated(folder):
    """A two-signal WFDB record (format 16): signal 0 uncalibrated (gain 0, ADC zero 10), signal 1 at 100 per mV
    with baseline 4; one invalid sample (WFDB_INVALID_SAMPLE) in signal 0."""
    d = np.array([[210, 104], [410, 204], [-32768, 304], [10, 4]], dtype="<i2")
    d.tofile(folder / "unc.dat")
    (folder / "unc.hea").write_text("unc 2 250 4\nunc.dat 16 0 16 10 210 0 0 ECG1\n"
                                    "unc.dat 16 100(4)/mV 16 0 104 0 0 ECG2\n")
    return folder / "unc"


def test_nominal_gain_reading(tmp_path, monkeypatch):
    """An uncalibrated signal (ADC gain 0), which WFDB-x refuses to convert, is read as digital samples and converted
    with WFDB's default gain (200 ADC units per mV, DEFGAIN) and the header baseline; the calibrated signals of the
    record keep their own gain; invalid samples are NaN; the record is counted from its header."""
    wfdbx = pytest.importorskip("wfdbx")
    from benchmarks.common import data
    path = _write_uncalibrated(tmp_path)
    with pytest.raises(ValueError, match="uncalibrated"):
        wfdbx.read_record(str(path), physical=True)
    assert data.NOMINAL_GAIN_ADC_PER_MV == wfdbx.WFDB_DEFGAIN == 200.0
    _, x, nominal = data.physical_samples(path)
    assert nominal == [0] and str(path) in data.NOMINAL_GAIN_READS
    np.testing.assert_allclose(x[[0, 1, 3], 0], [1.0, 2.0, 0.0])          # (adc - 10) / 200 mV
    assert np.isnan(x[2, 0])
    np.testing.assert_allclose(x[:, 1], [1.0, 2.0, 3.0, 0.0])            # (adc - 4) / 100 mV
    xs, fs, names = data.read_signals(path)
    assert fs == 250.0 and names == ["ECG1", "ECG2"] and xs.shape == (2, 4)
    monkeypatch.setattr(data, "record_path", lambda db, r: tmp_path / r)
    xu, _, _, info = data.read_record("qtdb", "unc", with_info=True)
    np.testing.assert_allclose(xu[1], [1000.0, 2000.0, 3000.0, 0.0])     # uV
    assert info == {"nominal_gain_signals": [0]}
    assert data.nominal_gain("qtdb", "unc") and data.nominal_gain_records("qtdb", ["unc"]) == ["unc"]
    note = data.nominal_gain_note("qtdb", ["unc"], "QTDB")
    assert "1 of the 1" in note and "200 ADC units per mV" in note and "unaffected" in note


def test_readme_models_tables_match_config():
    """benchmarks/README.md's "Models and the functions they call" tables are models.models_table's output."""
    from benchmarks.common import models
    from benchmarks.common.data import NEW
    text = (NEW / "benchmarks" / "README.md").read_text()
    for app in models.GROUPS:
        block = text.split(f"<!-- models:{app} -->")[1].split(f"<!-- /models:{app} -->")[0].strip()
        assert block == models.models_table(app, NEW / "benchmarks"), app


def test_paired_p_keys_on_every_path():
    """stats.paired returns every d_X_p key (NaN) when there are no common keys or a single record, as callers read
    them directly (the LUDB cross-fit table met a method with no common pair)."""
    from benchmarks.common import stats
    for a, b in (({}, {}), ({("db", "r", 0, 0, "p"): ("r", 1.0)}, {("db", "r", 0, 0, "p"): ("r", 2.0)})):
        q = stats.paired(a, b, 10, 0)
        for k in ("d_rms_p", "d_sd_p", "d_rbias_p", "d_rsd_p"):
            assert k in q and np.isnan(q[k])


def test_patient_bootstrap_with_one_record_per_patient_is_the_record_bootstrap():
    """With every patient owning one record, the patient-clustered intervals and paired differences are the record
    bootstrap's, value for value (the patients numbered in the order of their first record), whatever the labels."""
    from benchmarks.common import stats
    rng = np.random.default_rng(3)
    recs = [f"r{i:02d}" for i in range(25)]
    rec = [r for r in recs for _ in range(3)]
    e = rng.normal(5.0, 8.0, len(rec))
    clusters = {r: f"patient-{(7 * i) % 25:03d}" for i, r in enumerate(recs)}   # labels not in record order
    assert stats.boot_error_ci(e, rec, 500, 0) == stats.boot_error_ci(e, rec, 500, 0, clusters=clusters)
    a = {(r, j, "global", "QT"): (r, float(v)) for j, (r, v) in enumerate(zip(rec, e))}
    b = {k: (r, v + rng.normal(-1.0, 2.0)) for k, (r, v) in a.items()}
    q0, q1 = stats.paired(a, b, 500, 0), stats.paired(a, b, 500, 0, clusters=clusters)
    assert q1.pop("clusters") == 25
    assert q0 == q1


def test_patient_bootstrap_of_clustered_records_is_wider():
    """A fixed example with a known cluster structure: 20 patients of 4 records each, the records of a patient sharing
    its offset (a between-patient SD of 10 ms, a within-patient SD of 0.5 ms). The record bootstrap treats the 80
    records as independent and is too narrow; resampling the patients widens the interval of the mean by about
    sqrt(4) = 2 (the design effect of 4 nearly identical records per cluster), and of the paired ΔRMS too."""
    from benchmarks.common import stats
    rng = np.random.default_rng(0)
    off = rng.normal(0.0, 10.0, 20)
    rec = [f"p{p:02d}r{j}" for p in range(20) for j in range(4)]
    e = np.asarray([off[p] + rng.normal(0.0, 0.5) for p in range(20) for _ in range(4)])
    clusters = {r: r[:3] for r in rec}
    w = lambda c, k: c[k][1] - c[k][0]
    cr, cp = stats.boot_error_ci(e, rec, 2000, 0), stats.boot_error_ci(e, rec, 2000, 0, clusters=clusters)
    assert 1.6 < w(cp, "mean") / w(cr, "mean") < 2.5
    assert w(cp, "robust_bias") > w(cr, "robust_bias") and w(cp, "sd") > w(cr, "sd")
    a = {(r, 0, "global", "QT"): (r, float(v)) for r, v in zip(rec, e)}
    b = {k: (r, 1.5 * v + off[int(r[1:3])]) for k, (r, v) in a.items()}
    qr, qp = stats.paired(a, b, 2000, 0), stats.paired(a, b, 2000, 0, clusters=clusters)
    assert qp["clusters"] == 20 and qp["d_rms"] == qr["d_rms"]
    assert (qp["d_rms_ci"][1] - qp["d_rms_ci"][0]) > 1.5 * (qr["d_rms_ci"][1] - qr["d_rms_ci"][0])


def test_reference_row_by_scenario_and_its_fallback():
    """config/protocol.json reference_method_by_scenario: the PTB-XL benchmarks compare with their pre-registered
    row (12SL: the 12SL-trained fusion; Uni-G: the fusion calibrated to Uni-G), the others with reference_method.
    The suite's comparisons (framework.compare, scores.csv reference_row) and the patient-clustered bootstrap
    (archive_analyses) take the same row, and a table without it falls back to reference_method, said so."""
    from benchmarks.common import config
    from benchmarks.ecg_fiducial_points import archive_analyses as A
    from benchmarks.ecg_fiducial_points import framework as F
    from benchmarks.ecg_fiducial_points import methods as M
    from benchmarks.ecg_fiducial_points.scoring import Rows
    p = config.protocol()
    assert p["reference_method_by_scenario"] == {"ptbxl_12sl": "bayes", "ptbxl_unig": "bayes_unig"}
    default = p["reference_method"]
    rng = np.random.default_rng(0)
    recs = [f"r{i}" for i in range(8)]

    def rows_of(points):
        out = {}
        for m, pts in points.items():
            r = Rows()
            for rec in recs:
                for k in pts:
                    ref = 400.0
                    r.add(rec, 0, "global", k, "", ref, ref + rng.normal(0.0, 5.0), True)
            out[m] = r.arrays()
        return out

    try:
        rows = rows_of({default: ("QT", "QRSdur"), "bayes": ("QT",), "wavedet": ("QT", "QRSdur")})
        assert M.use_reference_row("ptbxl_12sl", set(rows)) == "bayes"
        cmp = F.compare(rows, ["QT", "QRSdur"], recs)
        assert F.ref_of(cmp, "QT") == "bayes" and set(cmp["QT"]) == {default, "wavedet"}
        # the QRS duration table has no row of the fusion: reference_method, and the row used is recorded
        assert F.ref_of(cmp, "QRSdur") == default and cmp["QRSdur"]["bayes"]["n"] == 0
        assert cmp["QRSdur"]["wavedet"]["reference_row"] == default
        sc = F.score_rows(F.evaluate(rows, ["QT"], recs), cmp, ["QT"], list(rows), "validation")
        assert {r["reference_row"] for r in sc} == {"bayes"}
        note = M.reference_note({"bayes", default})
        assert "pre-registered" in note and "fall back" in note and "reference_row" in note
        # a run without the Uni-G fusion: reference_method for the whole benchmark, said in the report
        assert M.use_reference_row("ptbxl_unig", set(rows)) == default
        assert "is not in this run" in M.reference_note()
        assert M.use_reference_row("ludb_across", set(rows)) == default and M.reference_note() == ""
    finally:
        M.reset_reference_row()
    assert M.reference_row() == default
    # The patient-clustered bootstrap takes the same rows (and the same fallback).
    errs = {m: {(rec, 0, "global", "QT"): (rec, float(rng.normal())) for rec in recs} for m in (default, "bayes")}
    row = {"condition": "12sl", "params": {"list": "validation"}}
    got = A.patient_bootstrap("s", row, errs, {}, 50, 0, "ptbxl_12sl")
    assert {r["reference_row"] for r in got} == {"bayes"}
    got = A.patient_bootstrap("s", row, errs, {}, 50, 0, "ptbxl_unig")
    assert {r["reference_row"] for r in got} == {default}
    assert next(r for r in got if r["method"] == "bayes")["vs_ref_common_records"] == len(recs)


def test_pages_read_a_comparison_in_either_direction():
    """The pages' FF.vs: a method − a named row from the suite's own comparison, read from the method's row, or from
    the named row's comparison with the method, the sign reversed and the interval swapped."""
    from benchmarks.common import figures_fiducial as FF
    keep = dict(FF.SCORES)
    try:
        FF.SCORES["ptbxl"] = {
            ("bayes", "QT"): {"err_mean": 1.0, "reference_row": "bayes", "d_rms_vs_default": float("nan")},
            (FF.REF, "QT"): {"err_mean": 3.0, "reference_row": "bayes", "d_rms_vs_default": 2.0, "d_rms_low": 1.0,
                             "d_rms_high": 3.5, "d_sd": 1.0, "d_sd_low": 0.5, "d_sd_high": 1.5, "d_rbias": 0.2,
                             "d_rbias_low": -0.1, "d_rbias_high": 0.4, "d_rsd": 0.0, "d_rsd_low": -1.0,
                             "d_rsd_high": 2.0},
            ("wavedet", "QT"): {"err_mean": 4.0, "reference_row": "bayes", "d_rms_vs_default": 5.0},
        }
        assert FF.ref_key("ptbxl") == "bayes"
        v = FF.vs("ptbxl", "bayes", "QT")
        assert v["err_mean"] == 1.0 and v["reference_row"] == FF.REF
        assert (v["d_rms_vs_default"], v["d_rms_low"], v["d_rms_high"]) == (-2.0, -3.5, -1.0)
        assert (v["d_rsd_low"], v["d_rsd_high"]) == (-2.0, 1.0)
        assert FF.vs("ptbxl", FF.REF, "QT", against="bayes")["d_rms_vs_default"] == 2.0
        with pytest.raises(LookupError):
            FF.vs("ptbxl", "wavedet", "QT")                     # wavedet − per-beat median: not compared
        assert FF.vs_any("ptbxl", "wavedet", "QT")[1] == "bayes"
        assert "(ref.)" in FF.name_of("bayes", db="ptbxl") and "(ref.)" not in FF.name_of(FF.REF, db="ptbxl")
    finally:
        FF.SCORES.clear()
        FF.SCORES.update(keep)


def test_bold_rule():
    """Bold only when the paired 95 % interval against the reference row excludes 0 on the side of a lower error (or
    a higher rate): never for the best printed value, ties, overlaps, a missing interval, the wrong side or an
    interval that touches 0; no p value, no adjustment and no floor enter. The pages apply the same test to the
    stored interval of a scores row (pagedata.paired_side, pagedata.marked)."""
    from benchmarks.common import pagedata as D
    from benchmarks.common import report, stats
    assert stats.highlight((-2.0, -0.1)) and not stats.highlight((-2.0, 0.0))
    assert not stats.highlight((-1.0, 1.0))
    assert not stats.highlight((0.1, 2.0)) and stats.highlight((0.1, 2.0), higher=True)
    assert not stats.highlight((-0.5, 0.5), higher=True) and not stats.highlight(None)
    assert not stats.highlight((float("nan"), -1.0)) and not stats.highlight((0.0, 0.0))
    # A tiny difference far below any sampling floor is still bold when its interval excludes 0 (no minimal
    # difference).
    assert stats.highlight((-1e-3, -1e-4))
    # The pages: one test for every statistic and both directions, from the stored <stem>_low / <stem>_high.
    row = {"d_rms_low": -2.0, "d_rms_high": -0.1, "d_sd_low": -1.0, "d_sd_high": 1.0, "d_se_cse_low": 0.01,
           "d_se_cse_high": 0.05, "d_rsd_low": 0.5, "d_rsd_high": 2.0, "d_rbias_low": "", "d_rbias_high": ""}
    assert [D.paired_side(row, s) for s in ("d_rms", "d_sd", "d_se_cse", "d_rsd", "d_rbias", "d_ppv")] == [
        -1, 0, 1, 1, None, None]
    assert D.marked(row, "d_rms") and not D.marked(row, "d_sd") and not D.marked(row, "d_rsd")
    assert D.marked(row, "d_se_cse", higher=True) and not D.marked(row, "d_rms", higher=True)
    assert not D.marked(row, "d_rbias") and not D.marked(None, "d_rms") and D.paired_side({}, "d_rms") is None
    for stem in ("d_rms", "d_sd", "d_se_cse", "d_rsd"):     # the pages and the reports mark the same cells
        ci = (row[f"{stem}_low"], row[f"{stem}_high"])
        assert D.marked(row, stem) == stats.highlight(ci) and D.marked(row, stem, True) == stats.highlight(ci, True)
    md = report.table(["Method", "Se %", "SD (ms)"], [["a", 99.5, 4.0], ["b", 99.4, 5.0]], [None, ".1f", ".1f"])
    assert md.count("**") == 0
    assert report.bold("4.0", True) == "**4.0**" and report.bold("–", True) == "–" and report.bold("4.0", False) == "4.0"
    assert report.strip_bold("**4.0** [1, 2]") == "4.0 [1, 2]"
    # A paired comparison where every record is lower by exactly 1 ms is bold; a noisy one is not.
    a = {("r", i): (f"r{i % 8}", 2.0 + (i % 3)) for i in range(40)}
    b = {k: (r, e - 1.0) for k, (r, e) in a.items()}
    rng = np.random.default_rng(1)
    c = {k: (r, e + rng.normal(0, 3)) for k, (r, e) in a.items()}
    qb, qc = stats.paired(a, b, 500, 0), stats.paired(a, c, 500, 0)
    assert qb["d_rms_p"] == qb["p"] and qb["d_rbias_p"] == 1.0 / 500
    assert not [k for k in qb if "adj" in k]                                # only the unadjusted p is kept
    assert stats.highlight(qb["d_rbias_ci"]) and stats.highlight(qb["d_rms_ci"])
    assert not stats.highlight(qc["d_rms_ci"])
    # The wording: never "better" or "relevant".
    assert stats.verdict(-1.0, (-1.5, -0.5)) == "lower by 1.0 ms (95 % CI 0.5 to 1.5 ms)"
    assert stats.verdict(2.0, (0.5, 3.5)) == "higher by 2.0 ms (95 % CI 0.5 to 3.5 ms)"
    assert stats.verdict(-1.0, (-1.5, 0.5)) == "no difference detected"
    assert stats.verdict(0.02, (0.01, 0.03), unit="points", spec="+.1f", scale=100) == "higher by 2.0 points (95 % CI 1.0 to 3.0 points)"


def test_robust_statistics_known_answers():
    """Robust bias = median of the record medians; robust SD = 1.4826 x MAD of the record medians: record medians
    1, 2, 3, 4 and 100 give 3 and 1.4826 (the outlier record moves neither), while the pooled SD is large."""
    from benchmarks.common import stats
    err = [1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 100.0, 100.0]
    rec = ["a", "a", "b", "b", "c", "c", "d", "d", "e", "e"]
    e = stats.error_stats(err, rec)
    assert e["robust_bias"] == 3.0 and np.isclose(e["robust_sd"], 1.4826) and e["sd"] > 30
    # record medians: (0, 10) -> 5 in record a; the robust SD needs two records
    e1 = stats.error_stats([0.0, 10.0], ["a", "a"])
    assert e1["robust_bias"] == 5.0 and np.isnan(e1["robust_sd"])
    recs, med = stats.record_medians(err, rec)
    assert list(recs) == ["a", "b", "c", "d", "e"] and list(med) == [1.0, 2.0, 3.0, 4.0, 100.0]
    c = stats.boot_error_ci(err, rec, 500, 0)
    assert c["robust_bias"][0] <= 3.0 <= c["robust_bias"][1]
    # the same constant error in every record: degenerate robust interval
    c = stats.boot_error_ci([2.0] * 6, ["a", "a", "b", "b", "c", "c"], 200, 0)
    assert c["robust_bias"] == (2.0, 2.0) and c["robust_sd"] == (0.0, 0.0)
    assert np.isclose(stats.pearson([1, 2, 3, 4], [2, 4, 6, 8]), 1.0) and np.isnan(stats.pearson([1, 2], [1, 2]))
    assert np.isclose(stats.sampling_floor_ms(500.0, interval=True), 2.0 / np.sqrt(3.0))


def test_frozen_lists_are_checked(monkeypatch):
    """Every frozen list matches its stored sha256, and a list that does not is refused."""
    from benchmarks.common import config
    frozen = config.protocol()["frozen_lists"]
    assert {k.split("/")[0] for k in frozen} == {"ptbxl_patient_v2", "ludb_crossfit"}
    for key, h in frozen.items():
        name, which = key.split("/")
        assert config.list_sha256(config.split(name)["lists"][which]) == h, key
    bad = dict(config.protocol(), frozen_lists={**frozen, "ptbxl_patient_v2/test": "0" * 64})
    monkeypatch.setattr(config, "protocol", lambda: bad)
    with pytest.raises(SystemExit, match="frozen"):
        config.split("ptbxl_patient_v2")


def test_crossfit_folds():
    """The LUDB folds are disjoint, cover every record, are deterministic for a seed, differ for another, and are
    those stored in config/splits/ludb_crossfit.json."""
    from benchmarks.common import config
    from benchmarks.config.build_splits import fold_assignment
    names = [str(i) for i in range(1, 201)]
    f0 = fold_assignment(names, 5, 0)
    assert f0 == fold_assignment(list(reversed(names)), 5, 0)          # the order given does not matter
    assert f0 != fold_assignment(names, 5, 1)
    assert sorted(f0) == sorted(names)                                  # covering; one fold per record: disjoint
    assert sorted(list(f0.values()).count(k) for k in range(1, 6)) == [40] * 5
    cf = config.protocol()["crossfit"]
    stored = config.split(cf["split"])
    assert stored["seed"] == cf["seed"] and stored["folds"] == cf["folds"]
    fa = fold_assignment(names, cf["folds"], cf["seed"])
    for k, v in stored["lists"].items():
        assert sorted(map(str, v)) == sorted(r for r, f in fa.items() if f"fold_{f}" == k), k
    flat = [str(r) for v in stored["lists"].values() for r in v]
    assert len(flat) == len(set(flat)) == 200


def test_run_outputs_do_not_dirty_the_tree():
    """The files a run writes (results folders, application leaderboards) do not mark the tree dirty; code does."""
    from benchmarks.common.metadata import _is_result
    assert _is_result(" M benchmarks/ecg-fiducial-points/ludb_lead/results/LATEST/report.md")
    assert _is_result("?? benchmarks/ecg-fiducial-points/ptbxl_12sl/results/refit_12sl/")
    assert _is_result(" M benchmarks/ecg-fiducial-points/LEADERBOARD.md")
    assert not _is_result(" M benchmarks/ecg-fiducial-points/ludb.py")
    assert not _is_result(" M benchmarks/LEADERBOARD.md")
    assert not _is_result(" M python/src/oset/ecg/x.py")
    assert _is_result(" M benchmarks/README.md")        # its index, rewritten by every run
    assert _is_result("?? benchmarks/OVERVIEW.md") and _is_result(" M benchmarks/HOW-TO-READ.md")
    assert _is_result(" M benchmarks/figures/overview_qt.png")
    assert _is_result(" M benchmarks/ecg-fiducial-points/METHODS.md")
    assert _is_result(" M benchmarks/ecg-fiducial-points/figures-leaderboard/plane_12sl.png")
    assert not _is_result(" M benchmarks/common/report.py")


def test_readme_index_lists_every_benchmark():
    """benchmarks/README.md's index is report.index_table (every application and every benchmark of report.ORDER,
    those without a stored run marked), and run_all runs every benchmark of every application."""
    from benchmarks import run_all
    from benchmarks.common import report
    text = (report.BENCH / "README.md").read_text()
    a, b = report.INDEX_BLOCK
    assert text.split(a, 1)[1].split(b, 1)[0].strip() == report.index_table()
    names = {n for n, _ in run_all.BENCHMARKS} | set(run_all.FROM_RUN)
    assert names == {report.module(app, x).split(".", 1)[1] for app in report.APPLICATIONS for x in report.ORDER[app]}
    assert set(report.ORDER) == set(report.APPLICATIONS)


def test_report_only_keeps_the_numbers():
    """The report-only rebuild changes labels, wording and bold marks only; a moved number is refused."""
    from benchmarks.common import report_only as R
    old = "# T\n\n## Results\n\n| Method | SD (ms) |\n|---|---|\n| Per-beat median (ours) | 4.0 |\n"
    new = "# T\n\n## Results\n\n| Method | SD (ms) |\n|---|---|\n| Per-beat median (OSET) | **4.0** |\n"
    R.verify(old, new, ["Per-beat median (ours) 4.0 ms"], ["Per-beat median (OSET) **4.0** ms"])
    with pytest.raises(ValueError):
        R.verify(old, new.replace("4.0", "4.1"), [], [])
    with pytest.raises(ValueError):
        R.verify(old, new, ["a 4.0 ms"], ["a 4.1 ms"])
    # A number that moved is refused even when the same value appears in another leaderboard line.
    with pytest.raises(ValueError):
        R.verify(old, new, ["a 40.2 ms (Se 95.8 %)", "b (Se 95.8 %)"], ["a 40.2 ms (Se 95.9 %)", "b (Se 95.8 %)"])


def test_headline_se_from_the_counts():
    """The leaderboard Se within the CSE tolerance of a scores row comes from its counts (cse_tp / ref_n), not from
    the 4-decimal value of scores.csv (3395 / 3542 = 0.958498 prints 95.8; the stored 0.9585 would print 95.9), and
    the headline table names its statistics and never bolds the reference row."""
    from benchmarks.ecg_fiducial_points import framework
    from benchmarks.ecg_fiducial_points import methods as M
    row = {"part": "all", "point": "t_offset", "method": M.DEFAULT, "err_rms": 40.2, "err_robust_bias": -1.0,
           "err_robust_sd": 9.0, "se_cse": 0.9585, "cse_tp": 3395, "se_cse_low": 0.95,
           "se_cse_high": 0.97, "cse_tolerance_ms": 30.6, "err_records": 100, "err_n": 3395, "tp": 3395, "fn": 147,
           "reference_points": 3542}
    assert np.isclose(framework._se_cse(row), 3395 / 3542)
    md = "\n".join(framework.headline([row], ["t_offset"], "q1c", "all"))
    assert "95.8 [95.0, 97.0]" in md and not any("**" in ln for ln in md.split("\n") if ln.startswith("|"))
    assert "Robust bias" in md and "Robust SD" in md and "Se within CSE" in md


def test_secondary_iec_check_and_qt_bins():
    """The IEC-style check drops the share `trim` of errors farthest from the mean before testing |mean| and SD;
    the QT strata are equal-count bins."""
    from benchmarks.ecg_fiducial_points import extras
    err = [1.0] * 92 + [500.0] * 8                    # 8 % outliers: dropped, mean 1 ms, SD 0 ms
    assert extras.iec_check(err, (10.0, 15.0), 0.08) == "pass (+1.0, 0.0)"
    assert extras.iec_check(err, (10.0, 15.0), 0.0).startswith("fail")
    assert extras.iec_check([], (10.0, 15.0), 0.08) == "–"
    qt = {str(i): 300.0 + i for i in range(50)}
    bins = extras.qt_bins(qt)
    assert sum(len(r) for _, r, _ in bins) == 50 and len({len(r) for _, r, _ in bins}) == 1
    assert abs(extras.bpm_window() - 60000.0 / 700.0) < 1e-9


def test_ecgdeli_beat_intervals():
    """ECGDeli's record interval is the median over the beats of its global points (500 Hz samples -> ms)."""
    from benchmarks.common.external import ecgdeli
    b = {"p_onset": 0, "p_offset": 50, "qrs_onset": 80, "qrs_offset": 130, "t_offset": 280}
    out = ecgdeli.beat_intervals([b, dict(b, t_offset=290), dict(b, t_offset=270)])
    assert out == {"PR": 160.0, "Pdur": 100.0, "QRSdur": 100.0, "QT": 400.0}
    assert ecgdeli.SCORED in ecgdeli.DEFINITIONS


def test_option_variants_are_one_documented_option():
    """Every option variant differs from its base fiducial source by one documented option of ecg_delineate_12lead
    (or one rule of the average-beat delineator), set away from its default, and its base is an OSET delineator."""
    import inspect

    from benchmarks.common import config
    from benchmarks.ecg_fiducial_points import methods as M

    from oset.ecg.delineation import ecg_delineate_12lead
    from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS
    sig = inspect.signature(ecg_delineate_12lead).parameters
    bases = {m["key"]: m["kwargs"] for m in config.methods()["delineators"]}
    for v in config.methods()["option_variants"]:
        assert v["label"].endswith(" (OSET)") and v["key"] in M.VARIANTS
        assert v["base"] in bases and v["base"] != "bayes"
        kw = dict(v["kwargs"])
        assert kw.pop("fiducial_source") == bases[v["base"]]["fiducial_source"]
        (opt, val), = kw.items()
        if opt == "delineator_params":
            (k, x), = val.items()
            assert k == v["option"] and DEFAULTS[k] != x
        else:
            assert opt == v["option"] and sig[opt].default != val


def test_dominant_counts_and_forest(tmp_path):
    """The beat-class table counts the matched beats and those kept as dominant; the forest plot saves."""
    from benchmarks.common import style
    from benchmarks.ecg_r_peak_detection import detectors as D
    raw = {"fs": 360.0, "peaks": [100, 400, 700], "dominant": [100, 700]}
    beats = [(101, "N"), (399, "V"), (702, "N"), (1000, "S")]
    c = D.dominant_counts(raw, beats)
    assert c["N"] == [2, 2] and c["V"] == [1, 0] and c["S"] == [0, 0]
    assert D.dominant_counts({"fs": 360.0, "peaks": []}, beats) is None
    fig = style.forest([("a", {(0, 0): (1.0, 0.5, 1.5, True)}), ("b", {(1, 1): (-1.0, -2.0, 0.5, False)})],
                       ["x = 1", "y = 2"], ["PR", "QT"], "ΔRMS (ms)", cols=2)
    pdf, png = style.save(fig, tmp_path, "f")
    assert (tmp_path / png).exists() and (tmp_path / pdf).exists()


# ---- the ST-level and measurement sections ----

def test_edb_peak_parser():
    """The EDB auxiliary texts: an ST peak (signed µV), an axis shift (lower case), anything else None."""
    from benchmarks.ecg_st_level import reference as R
    assert R.parse_peak("AST0-150") == (0, -150.0, False)
    assert R.parse_peak("AST1+200") == (1, 200.0, False)
    assert R.parse_peak("ast0+100") == (0, 100.0, True)
    for a in ("(ST0+", "ST0+)", "AST2+100", "AST0+", "", None):
        assert R.parse_peak(a) is None, a


def test_edb_counts_against_the_database():
    """The EDB records, ST peaks and axis-shift peaks against config/expected_counts.json; every peak value a multiple
    of the 50 µV reference step, of magnitude 100 µV or more."""
    from benchmarks.common import config, data
    from benchmarks.ecg_st_level import reference as R
    missing = data.require("edb")
    if missing:
        pytest.skip(missing)
    pytest.importorskip("wfdbx")
    recs = [str(r) for r in config.split("edb")["lists"]["validation"]]
    assert R.counts(recs) == config.expected_counts()["edb"]
    step = config.protocol()["st_level"]["reference_step_uv"]
    for r in recs:
        for p in R.st_peaks(r):
            if not p["axis_shift"]:
                assert p["uv"] % step == 0 and abs(p["uv"]) >= 2 * step


def test_sums_statistics_known_answers():
    """Pearson's r, MAE / SD and their record bootstrap from per-record sums equal the direct computations; the
    paired difference of a method with itself is 0; angle differences wrap to (-180, 180]."""
    from benchmarks.common import stats
    rng = np.random.default_rng(1)
    ref = rng.normal(0, 10, 60)
    val = ref + rng.normal(1, 2, 60)
    rec = np.repeat(np.arange(12), 5).astype(str)
    _, s = stats.record_sums(rec, stats.pearson_columns(ref, val))
    r, ci, _ = stats.boot_sums(s, stats.pearson_from_sums, 200, 0)
    assert r == pytest.approx(np.corrcoef(ref, val)[0, 1]) and ci[0] <= r <= ci[1]
    _, s = stats.record_sums(rec, stats.mae_sd_columns(ref, val - ref))
    v, _, _ = stats.boot_sums(s, stats.mae_sd_from_sums, 200, 0)
    assert v == pytest.approx(np.mean(np.abs(val - ref)) / np.std(ref))
    cols = stats.mae_sd_columns(ref, val - ref)
    d = stats.paired_sums(rec, cols, cols, stats.mae_sd_from_sums, 200, 0)
    assert d["d"] == 0 and d["ci"] == (0.0, 0.0)
    assert list(stats.wrap_deg([190.0, -190.0, 180.0, -180.0, 10.0])) == [-170.0, 170.0, 180.0, 180.0, 10.0]


def test_measure_rows_and_family_score():
    """evaluate_row counts a missing value as a miss (coverage), wraps angles; the family score is the median of the
    entries' MAE / SD and the paired family difference of a row with itself is 0; agreement and kappa."""
    from benchmarks.common import measure
    ref = {(str(r), "e", "global"): (str(r), float(r % 7) * 10.0) for r in range(20)}
    vals = {k: (r, a, a + 5.0) for k, (r, a) in ref.items() if int(r) < 15}
    row = measure.evaluate_row(vals, ref)
    assert row["coverage"] == pytest.approx(15 / 20) and row["err"]["n"] == 15
    assert row["median_abs"] == pytest.approx(5.0)
    ang = measure.evaluate_row({("1", "a", "g"): ("1", 179.0, -179.0), ("2", "a", "g"): ("2", 10.0, 12.0)},
                               {("1", "a", "g"): ("1", 179.0), ("2", "a", "g"): ("2", 10.0)}, angle=True)
    assert sorted(e for _, e in ang["errors"].values()) == [2.0, 2.0]
    row2 = measure.evaluate_row({k: (r, a, a - 1.0) for k, (r, a) in ref.items()}, ref)
    v, _ = measure.family_score([row, row2])
    assert v == pytest.approx(np.median([row["mae_sd"], row2["mae_sd"]]))
    q = measure.family_paired({"e": row}, {"e": row})
    assert q["d"] == 0 and q["entries"] == 1
    a = measure.agreement({"1": 1.0, "2": 0.0, "3": 1.0}, {"1": 1.0, "2": 0.0, "3": 1.0, "4": 0.0})
    assert a["agree"] == 1.0 and a["kappa"] == pytest.approx(1.0) and a["coverage"] == pytest.approx(0.75)


def test_measurement_entries_units():
    """The unit and sign conventions of the measurement entries: 12SL's Q depth from a negative mV level, STM read in
    µV, a not-measured 0, OSET's Q or QS depth, the P wave presence label."""
    from benchmarks.ecg_12lead_measurements import entries as EN
    q, stm, pr, t = (EN.BY_KEY[k] for k in ("Q_Amp", "ST_Amp116", "PR_Int_Global", "T_Amp"))
    assert EN.sl_value(q, {"Q_Amp_V1": "-0.25"}, "V1", set()) == pytest.approx(250.0)
    assert EN.sl_value(q, {"Q_Amp_V1": "0"}, "V1", set()) == 0.0
    assert EN.sl_value(stm, {"ST_Amp116_V2": "83"}, "V2", set()) == pytest.approx(83.0)
    assert EN.sl_value(t, {"T_Amp_V2": "-0.2"}, "V2", set()) == pytest.approx(-200.0)
    assert EN.sl_value(pr, {"PR_Int_Global": "0"}, None, {"PR_Int_Global"}) is None
    assert EN.sl_value(pr, {"PR_Int_Global": "160"}, None, {"PR_Int_Global"}) == 160.0
    assert EN.deli_value(q, {"Q_Amp_V1": "0.1"}, "V1") == 0.0              # a positive level has no depth
    assert EN.oset_value(q, {"Q_amp_uV[V1]": 0.0, "QS_amp_uV[V1]": 900.0}, "V1") == 900.0
    assert EN.oset_value(q, {"Q_amp_uV[V1]": None, "QS_amp_uV[V1]": 0.0}, "V1") is None
    assert EN.oset_p_present({"P_waves": "none"}) == 0.0 and EN.oset_p_present({"P_waves": "normal"}) == 1.0
    assert EN.oset_p_present({"P_waves": None}) is None
    assert [ld for ld, _ in EN.columns(q)] == list(EN.LEADS) and EN.columns(pr) == [(None, "PR_Int_Global")]
    assert {e["family"] for e in EN.ENTRIES} == {f for f, _ in EN.FAMILIES}
    assert all(e["kind"] == "angle" for e in EN.ENTRIES if e["family"] == "axes")


def test_chapter_blocks_and_latex():
    """A chapter's generated block is replaced and the prose around it kept; the LaTeX escape of a table cell."""
    from benchmarks.common import report
    text = "# T\n\nprose\n\n<!-- generated:headline -->\nold\n<!-- /generated:headline -->\n\nmore prose\n"
    out = report.replace_block(text, "headline", "| a |\n|---|")
    assert "old" not in out and "| a |" in out and out.startswith("# T\n\nprose") and out.endswith("more prose\n")
    assert report.tex_escape("**+1.2 [−3, 4] µV & 5 %**") == r"\textbf{+1.2 {[}--3, 4{]} \textmu{}V \& 5 \%}"


def test_own_cache_keys_leave_the_shared_digest():
    """The groups of the ST-level and measurement sections key their own caches: they are not in code_digest."""
    from benchmarks.common import config, runner
    assert set(runner.OWN_KEY_GROUPS) <= set(config.methods())
    a = runner.cache_path("s", "edb", "m", "100")
    b = runner.cache_path("s", "edb", "m", "100", code=("ecg-st-level/raw.py",), extra={"x": 1})
    assert a != b and a.parent == b.parent


def test_one_style_per_method_in_every_section():
    """Every method of config/methods.json has one figure style (color, marker), unique, its color from the one
    color table (style.METHOD_COLOR, the 8-slot palette and a gray); an option variant takes its base's; the
    ST-level and measurement rows take their delineator's; the pages (pagestyle) read the same table."""
    from benchmarks.common import config, style
    mj = config.methods()
    keys = {m["key"] for g, v in mj.items() if isinstance(v, list) and g not in ("st_level_methods",
                                                                                  "measurement_methods",
                                                                                  "option_variants") for m in v}
    assert keys <= set(style.METHOD_STYLES)
    pairs = list(style.METHOD_STYLES.values())
    assert len(set(pairs)) == len(pairs)
    assert {c for c, _ in pairs} <= set(style.PALETTE) | {style.GREY}
    for v in mj["option_variants"]:
        assert style.method_style(v["key"]) == style.method_style(v["base"])
    for m in mj["st_level_methods"]:
        assert m["delineator"] in style.METHOD_STYLES
    assert style.method_style("ecgdeli") == (style.colour_of("ecgdeli"), "h")
    from benchmarks.common import pagestyle
    assert pagestyle.METHOD_COLOR is style.METHOD_COLOR and pagestyle.METHOD_GREY == style.GREY
    for reg in (pagestyle.DELIN, pagestyle.QRS, pagestyle.MEAS, pagestyle.ST):
        for k, m in reg.items():
            assert m.color == style.colour_of(k), k


def test_page_build_checks_catch_each_problem():
    """The build checks of the benchmark pages (benchmarks.common.pages) find a text crossing a line, two texts
    that collide, two series of a panel with one color, marker and fill, more than eight colored series, a table
    row with a wrong cell count; a value the run lacks raises NotAvailable and its block becomes the note."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from benchmarks.common import pagedata as D
    from benchmarks.common import pages
    from benchmarks.common import pagestyle as S

    def problems(draw):
        S.PROBLEMS.clear()
        fig, ax = plt.subplots(figsize=(S.DOUBLE_IN, 2.0))
        draw(ax)
        S.check_figure(fig, "t.png")
        plt.close(fig)
        return list(S.PROBLEMS)

    assert problems(lambda ax: ax.plot([0, 1], [0, 1])) == []
    assert any("crosses a line" in p for p in problems(
        lambda ax: (ax.plot([0, 1], [0.5, 0.5], zorder=2), ax.text(0.5, 0.5, "label", ha="center", va="center"))))
    assert any("overlaps" in p for p in problems(lambda ax: (ax.text(0.1, 0.1, "one"), ax.text(0.1, 0.1, "two"))))
    blue = S.PALETTE["blue"]
    assert any("share color" in p for p in problems(lambda ax: (
        ax.plot([0], [0], color=blue, marker="o", gid="a|filled"), ax.plot([1], [1], color=blue, marker="o",
                                                                           gid="b|filled"))))
    many = [(c, mk) for c in S.PALETTE.values() for mk in ("o", "s")][:9]
    assert any("colored series" in p for p in problems(lambda ax: [
        ax.plot([i], [i], color=c, marker=mk, gid=f"m{i}|filled") for i, (c, mk) in enumerate(many)]))
    S.PROBLEMS.clear()
    assert pages.table_errors("| a | b |\n|---|---|\n| 1 | 2 |\n") == []
    assert pages.table_errors("| a | b |\n|---|---|\n| 1 | 2 | 3 |\n") == [(3, 4, 3)]
    gone = pages.Missing("a benchmark")
    with pytest.raises(D.NotAvailable):
        f"{gone}"
    with pytest.raises(D.NotAvailable):
        gone + 1
    assert pages.block("the figure", lambda: f"x {gone}") == D.NOT_IN_RUN.format(what="the figure")
    assert pages.diff_words(-2.0, -3.0, -1.0) == "lower by 2.0 ms (95 % CI 1.0 to 3.0 ms)"
    assert pages.diff_words(1.0, -1.0, 3.0) == "no difference detected (Δ = +1.0 ms, 95 % CI -1.0 to +3.0 ms)"
    assert pages.diff_words(2.0, 0.5, 3.5) == "higher by 2.0 ms (95 % CI 0.5 to 3.5 ms)"


def test_pages_of_an_empty_run(tmp_path):
    """The pages of a run that holds no benchmark: every page is written with its "not available in this run"
    notes, nothing is drawn from invented values (only the committed LUDB beat of the conventions figure), and the
    build checks pass; an image that no page shows is an orphan."""
    import json

    from benchmarks.common import pagedata as D
    from benchmarks.common import pages
    rd = tmp_path / "run"
    rd.mkdir()
    (rd / "manifest.json").write_text(json.dumps({"run_id": "empty", "commit": "0000000", "test_set": "locked",
                                                  "sealed": False, "benchmarks": {}}))
    out = tmp_path / "pages"
    assert pages.build(rd, out, quiet=True) == []
    for f in ("OVERVIEW.md", "HOW-TO-READ.md", "ecg-fiducial-points/README.md", "ecg-fiducial-points/LEADERBOARD.md",
              "ecg-fiducial-points/METHODS.md", "ecg-r-peak-detection/README.md", "ecg-st-level/README.md",
              "ecg-12lead-measurements/README.md"):
        assert (out / f).is_file(), f
    readme = (out / "ecg-fiducial-points" / "README.md").read_text()
    assert D.NOT_IN_RUN.format(what="Figure 2") in readme
    assert "## 8. The locked test (pre-registered)" in readme and "shows the plan and no number" in readme
    assert "SYNTHETIC" not in readme and "mock" not in readme.lower()
    assert "the gain of fusing the leads is therefore measured here, not assumed (Figure 3, Table 3)" in readme
    assert {p.name for p in out.rglob("*.png")} == {"conventions_ludb.png"}
    how = (out / "HOW-TO-READ.md").read_text()
    assert "certified cardiologists" in how and "Two cardiologists" in how
    (out / "ecg-st-level" / "figures").mkdir(parents=True, exist_ok=True)
    (out / "ecg-st-level" / "figures" / "stray.png").write_bytes(b"")
    assert pages.orphan_images() == ["ecg-st-level/figures/stray.png"]


def test_recorded_neurokit2_variant_line():
    """PROTOCOL.md's 'Chosen variant' line: pending (or absent) gives None, or NK2VariantPending when required; one
    named key gives that key; a line naming none or two keys is an error, never a guess."""
    from benchmarks.common import pages
    rec = pages.recorded_nk2_variant
    pend = "- **Chosen variant**: to be recorded from the validation run of 2026-12-24 (pending).\n"
    assert rec(text=pend) is None and rec(text="no such line") is None
    with pytest.raises(pages.NK2VariantPending, match="does not record the NeuroKit2 variant"):
        rec(required=True, text=pend)
    assert rec(text="- **Chosen variant**: `neurokit_cwt` (scores.csv sha256 abc)\n") == "neurokit_cwt"
    assert rec(text="Chosen variant: neurokit_peak\n", required=True) == "neurokit_peak"
    for bad in ("- **Chosen variant**: NeuroKit2 CWT\n", "- **Chosen variant**: `neurokit_dwt` or `neurokit_cwt`\n"):
        with pytest.raises(ValueError, match="exactly one"):
            rec(text=bad)
    # the committed protocol parses (pending until the validation run is recorded, then one key)
    assert rec() in (None, *pages.NK_KEYS)


def _run_with_lists(rd, ptbxl, meas):
    """A run folder that holds no score, only the scenarios of the PTB-XL 12SL fiducial points (list `ptbxl`) and
    of the 12-lead measurements (list `meas`)."""
    import csv
    import json
    rd.mkdir()
    (rd / "manifest.json").write_text(json.dumps({"run_id": "lists", "commit": "0000000", "test_set": "locked",
                                                  "sealed": False, "benchmarks": {}}))
    rows = [("ecg-fiducial-points.ptbxl_12sl/ptbxl/12sl", "ecg-fiducial-points/ptbxl_12sl", "ptbxl", "12sl",
             "GE 12SL (PTB-XL+)", {"list": ptbxl, "split": "ptbxl_patient_v2"}),
            ("ecg-12lead-measurements.ptbxl_12sl/ptbxl/validation", "ecg-12lead-measurements/ptbxl_12sl", "ptbxl",
             "validation", "GE 12SL (PTB-XL+ 12sl_features)", {"list": meas, "split": "ptbxl_patient_v2"})]
    with open(rd / "scenarios.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["scenario_id", "benchmark", "database", "condition", "reference", "params_json"])
        for *r, p in rows:
            w.writerow([*r, json.dumps(p)])


def test_pages_of_a_test_run_read_the_recorded_neurokit2_variant(tmp_path, monkeypatch):
    """On a run that scored the locked PTB-XL test list, the NeuroKit2 variant of every figure and table is the
    one PROTOCOL.md records, and the build stops with a clear message while that line says pending; on a
    validation run the rule chooses it from the run's own scores (here none, so no variant), whatever PROTOCOL.md
    says. The PTB-XL fold of the 12-lead measurement pages is the run's (its scenario's list)."""
    from benchmarks.common import pagedata as D
    from benchmarks.common import pages
    proto = tmp_path / "PROTOCOL.md"
    monkeypatch.setattr(pages, "PROTOCOL_MD", proto)
    proto.write_text("- **Chosen variant**: to be recorded from the validation run of 2026-12-24 (pending).\n")
    test_run, val_run = tmp_path / "test_run", tmp_path / "val_run"
    _run_with_lists(test_run, "test", "test")
    _run_with_lists(val_run, "validation", "validation")
    with pytest.raises(pages.NK2VariantPending, match="PROTOCOL.md does not record the NeuroKit2 variant"):
        pages.build(test_run, tmp_path / "pages_pending", quiet=True)
    assert pages.build(val_run, tmp_path / "pages_val", quiet=True) == []
    assert isinstance(pages.NK, pages.Missing) and pages.FOLD["meas"] == D.PTBXL_FOLD["validation"]
    proto.write_text("- **Chosen variant**: `neurokit_cwt` (validation run of 2026-12-24, scores.csv sha256 0)\n")
    assert pages.build(val_run, tmp_path / "pages_val", quiet=True) == []
    assert isinstance(pages.NK, pages.Missing)          # the rule, on the run's (absent) scores
    out = tmp_path / "pages_test"
    assert pages.build(test_run, out, quiet=True) == []
    assert pages.NK == "neurokit_cwt" and pages.nk() == "neurokit_cwt"
    assert pages.FOLD == {"ptbxl": "fold 10 (test)", "unig": "fold 9", "meas": "fold 10 (test)"}
    readme = (out / "ecg-fiducial-points" / "README.md").read_text()
    assert f"**{pages.M['neurokit_cwt'].short}**, was chosen on the fold-9 scores of the validation run" in readme
    meas = lambda o: (o / "ecg-12lead-measurements" / "README.md").read_text()
    assert "on PTB-XL fold 10 (test), records not used for calibration" in meas(out)
    assert "the PTB-XL test list (fold 10) is locked" in meas(tmp_path / "pages_val")


def test_measurements_read_ecgdeli_global_intervals_as_the_delineation_section():
    """The measurement section's ECGDeli global intervals come from ECGDeli's global points (the delineation
    section's loader and scored definition), never from PTB-XL+'s Global feature columns; the per-lead entries from
    the feature file."""
    from benchmarks.common.external import ecgdeli
    from benchmarks.ecg_12lead_measurements import entries as EN
    row = {"PR_Int_Global": "999", "QT_Int_Global": "999", "R_Amp_V1": "1.2"}
    got = {"PR": 160.0, "Pdur": 100.0, "QRSdur": 100.0, "QT": 400.0}
    for key, k in (("PR_Int_Global", "PR"), ("P_Dur_Global", "Pdur"), ("QRS_Dur_Global", "QRSdur"),
                   ("QT_Int_Global", "QT")):
        e = EN.BY_KEY[key]
        assert e["deli_global"] == k and k in ecgdeli.INTERVALS and EN.deli_given(e)
        assert EN.deli_value(e, row, None, got) == got[k]
        assert EN.deli_value(e, row, None, None) is None
    assert EN.deli_value(EN.BY_KEY["R_Amp"], row, "V1") == pytest.approx(1200.0)
    assert not EN.deli_given(EN.BY_KEY["QT_IntFramingham_Global"])


def test_one_forest_and_latex_writer(tmp_path):
    """The forest plot with one series per row (method colours) and the LaTeX writer of every section."""
    from benchmarks.common import report, style
    fig = style.forest([("", style.forest_rows([1.0, 2.0], [(0.5, 1.5), None]), "x (ms)", None)], ["a", "b"],
                       row_styles=["bayes", "ecgdeli"], note="a note")
    pdf, png = style.save(fig, tmp_path, "g")
    assert (tmp_path / png).exists() and (tmp_path / pdf).exists()
    name = report.write_latex(tmp_path / "t" / "x.tex", ["A", "B"], [["**1 | 2**", "µV"]], "cap", "tab:x")
    tex = (tmp_path / "t" / name).read_text()
    assert r"\textbf{1 $|$ 2}" in tex and r"\label{tab:x}" in tex and r"\textmu{}V" in tex
    assert "PDF" not in "".join(report.figure_md("f", "cap"))


def test_external_peak_detectors_are_declared_external_and_cited():
    """NeuroKit2's R-peak detectors (config/methods.json, external_peak_detectors): external, not OSET, cited with a
    DOI, single-lead with the lead stated, benchmark-only (neurokit2 pinned, never an oset dependency), in the QRS
    detectors' table and the models catalog, each with its own figure style."""
    from benchmarks.common import config, models, style
    from benchmarks.ecg_r_peak_detection import detectors as D
    ent = config.methods()["external_peak_detectors"]
    assert [m["kwargs"]["method"] for m in ent] == ["neurokit", "hamilton2002", "engzeemod2012", "christov2004",
                                                    "elgendi2010", "kalidas2017"]
    for m in ent:
        assert m["external"] and "not OSET" in m["note"] and "(OSET)" not in m["label"]
        assert m["doi"].startswith("10.") and m["citation"] and m["lead_rule"].startswith("one lead")
        assert m["requires"] == ["neurokit2==0.3.0"] and m["kwargs"]["correct_artifacts"] is False
        assert m["key"] in D.DETECTORS and D.external(m["key"]) and m["key"] in style.METHOD_STYLES
        assert "neurokit2.ecg_peaks" in D.call(m["key"]) and "not OSET" in D.methods_table([m["key"]], NEW)
    cat = {r["key"]: r for r in models.catalogue("ecg-r-peak-detection")}
    assert all(cat[m["key"]]["external"] for m in ent)
    pyproject = (NEW / "python" / "pyproject.toml").read_text()
    assert "neurokit" not in pyproject.lower()


def test_external_peak_detectors_skipped_without_neurokit2(monkeypatch, capsys):
    """Without neurokit2 the external detectors are left out with a message, never a failure."""
    from benchmarks.common.external import neurokit_peaks
    from benchmarks.ecg_r_peak_detection import detectors as D
    monkeypatch.setattr(neurokit_peaks, "available", lambda: False)
    got = D.selected("pipeline,neurokit_peaks_hamilton2002", "mitdb")
    assert got == ["pipeline"] and "neurokit_peaks_hamilton2002" in capsys.readouterr().out


def test_external_peak_detectors_lead_and_call():
    """The single lead read (MLII or II, else the first signal) and each NeuroKit2 detector on a simulated ECG
    (uV, a non-integer fs): increasing peaks, about one per simulated beat."""
    from benchmarks.common.external import neurokit_peaks
    assert neurokit_peaks.lead(["V5", "II"]) == 1 and neurokit_peaks.lead(["V1", "MLII"]) == 1
    assert neurokit_peaks.lead(["i", "ii", "iii"]) == 1 and neurokit_peaks.lead(["V5", "V2"]) == 0
    nk = pytest.importorskip("neurokit2")
    fs = 360.5
    ecg_mv = nk.ecg_simulate(duration=10, sampling_rate=fs, heart_rate=70, random_state=0)
    x = np.vstack([np.zeros_like(ecg_mv), ecg_mv * neurokit_peaks.UV_PER_MV])
    from benchmarks.ecg_r_peak_detection import detectors as D
    for d in (k for k in D.DETECTORS if D.external(k)):
        r = D.detect(x, fs, ["V1", "II"], d)
        assert r.dtype.kind == "i" and np.all(np.diff(r) > 0), d
        assert 9 <= r.size <= 14, (d, r.size)


def test_unig_calibration_registered_only_when_fitted(monkeypatch, tmp_path):
    """bayes_unig (config/methods.json, unig_calibration_methods): registered by register_cross only once its
    calibration file exists, its relative bayes_calibration resolved under public/, its raw outputs keyed by the
    calibration's sha256."""
    from benchmarks.common import runner
    from benchmarks.ecg_fiducial_points import methods as M
    spec = M.CROSS["bayes_unig"]
    assert spec["databases"] == ["ptbxl", "ludb", "qtdb"] and spec["kwargs"]["bayes_reference"] == "unig"
    assert not Path(spec["calibration"]).is_absolute()
    assert M.resolved_kwargs(spec["kwargs"])["bayes_calibration"] == str(NEW / spec["calibration"])
    cal = tmp_path / "refit_unig.json"
    monkeypatch.setitem(M.CROSS, "bayes_unig", dict(spec, calibration=str(tmp_path / "absent.json")))
    try:
        assert "bayes_unig" not in M.register_cross("ludb")
        cal.write_text("{}")
        monkeypatch.setitem(M.CROSS, "bayes_unig", dict(spec, calibration=str(cal)))
        assert "bayes_unig" in M.register_cross("ludb") and "bayes_unig" not in M.register_cross("mitdb")
    finally:
        M.unregister_cross()
    assert "bayes_unig" not in M.METHODS
    assert runner.calibration_salt("bayes") is None
    assert runner.calibration_salt("bayes_unig") in ("missing",) or len(runner.calibration_salt("bayes_unig")) == 64


def test_unig_calibration_fit_from_errors():
    """The Uni-G calibration (bayes_calibrate, reference 'unig'): the 12SL procedure with the methods and third
    methods of the shipped 12SL calibration, written under the reference 'unig', with the median-beat alignment
    summarized; fitted from synthetic training errors."""
    import json

    from benchmarks.ecg_fiducial_points import bayes_calibrate as BC
    source = json.loads(BC.DEFAULT_CAL["12sl"].read_text())
    methods = list(source["references"]["12sl"]["methods"])
    rng = np.random.default_rng(0)
    n = 80
    te = {"fs_hz": 500.0, "provenance": {"oset_commit": "x"}, "records": [str(i) for i in range(n)],
          "errors": {m: {k: list(rng.normal(0, 5, n)) for k in BC.POINTS} for m in methods},
          "align_ms": [[480.0, 0.99]] * n}
    cal = BC.fit_calibration("unig", source, te, source_reference="12sl")
    ref = cal["references"]
    assert list(ref) == ["unig"] and cal["reference"] == "unig" and "Uni-G" in cal["description"]
    assert ref["unig"]["methods"] == source["references"]["12sl"]["methods"]
    assert ref["unig"]["alignment"]["n"] == n and "Uni-G" in ref["unig"]["training"]
    assert set(ref["unig"]["points"]) == set(BC.POINTS)
    with pytest.raises(ValueError, match="records"):
        BC.training_errors("unig", {}, 1, None)


def test_test_split_side_by_side(tmp_path):
    """The locked test beside validation: the scores of two runs (one per list) give one table per reference with a
    validation and an unseen-test column per measure, a figure whose title is computed from the numbers, and nothing
    when the test run holds no PTB-XL scores."""
    import csv

    from benchmarks.common import pagestyle as S
    from benchmarks.common import test_split as T

    def run(name, part, sd):
        for bench, ref in (("ptbxl_12sl", "bayes"), ("ptbxl_unig", "bayes_unig")):
            d = tmp_path / name / "results" / "ecg-fiducial-points" / bench
            d.mkdir(parents=True)
            with (d / "scores.csv").open("w", newline="") as f:
                w = csv.DictWriter(f, ["part", "point", "method", "err_mean", "err_sd", "ci_sd_low", "ci_sd_high",
                                       "se"])
                w.writeheader()
                for m, k in ((ref, 1.0), ("wavedet", 1.5)):
                    for p, _ in T.POINTS:
                        w.writerow({"part": part, "point": p, "method": m, "err_mean": 1.0, "err_sd": sd * k,
                                    "ci_sd_low": sd * k - 1, "ci_sd_high": sd * k + 1, "se": 0.99})
        return tmp_path / name

    val, tst = run("val", "validation", 10.0), run("tst", "test", 11.0)
    md = T.section(val, tst, tmp_path / "fig.png", "fig.png")
    assert md.count("| Method |") == 2 and "unseen test" in md
    assert "within 1.5 ms" in md and "same at 8 of 8" in md
    assert (tmp_path / "fig.png").is_file() and not [p for p in S.PROBLEMS if p.startswith("fig.png")]
    (tmp_path / "empty").mkdir()
    assert T.section(val, tmp_path / "empty", tmp_path / "f2.png", "f2.png") is None


# ---------------------------------------------------------------------------------------------------------------
# OSET 5.1.0: regressions of the audit of 2026-12-25 (benchmarks)


def test_order_statistics_and_their_resamples_follow_one_rule():
    """Audit 12-01. Every order statistic of error_stats is the value of its bootstrap replicate that draws each
    record once, and equals numpy's definition (midpoint median; percentile at q (n - 1); the trimmed SD of the
    values left after dropping int(0.05 n) at the low end and n - int(0.95 n) at the high end); a value counted
    twice equals the value written twice. Known answers: errors 0, 0, 10, 10 in four records have a robust SD of
    1.4826 x 5 = 7.413, inside its interval (the old replicates gave (0, 0)); for errors quantized to 4 ms
    (4 x round(N(0, 3) / 4), 100 records x 30 beats, seed 0) the interval of the trimmed SD contains it."""
    from benchmarks.common import stats
    rng = np.random.default_rng(0)
    samples = [[3.0], [1.0, 2.0], [0.0, 0.0, 10.0, 10.0], [1.0, 2.0, 3.0, 4.0, 5.0], [2.0] * 7,
               list(4 * np.round(rng.normal(0, 3, 57) / 4)), list(rng.normal(0, 3, 40)), list(rng.normal(0, 3, 101))]
    for vals in samples:
        v = np.asarray(vals, float)
        n = v.size
        o, w = stats.order_stats(v), stats.order_stats(v, np.ones((1, n)))
        s = np.sort(v)
        lo, hi = int(0.05 * n), int(0.95 * n)
        want = {"median": np.median(v), "p5": np.percentile(v, 5), "p95": np.percentile(v, 95),
                "sd_trim90": s[lo:hi].std() if hi > lo else np.nan}
        if n >= 20 and len(set(vals)) == n:                     # no ties on a cut: the plain slice
            assert np.isclose(o["sd_trim90"][0], want["sd_trim90"])
        for k in ("median", "p5", "p95"):
            assert np.isclose(o[k][0], want[k]), (k, n)
        for k in o:
            assert np.allclose(o[k], w[k], equal_nan=True), (k, n)
        # integer weights: a value drawn twice is the value written twice
        cnt = rng.integers(0, 3, n)
        if cnt.sum():
            rep = stats.order_stats(np.repeat(v, cnt))
            for k, x in stats.order_stats(v, cnt[None, :]).items():
                assert np.allclose(x, rep[k], equal_nan=True), (k, n)
        assert stats.median(v) == np.median(v)
        # the robust statistics of the records: the unit-weight replicate is the estimate
        if n >= 2:                                              # (the robust SD of one record is not defined)
            rb, rsd = stats.boot_robust(v, np.ones((1, n)))
            assert np.allclose([rb[0], rsd[0]], stats.robust(v), equal_nan=True)
    e = stats.error_stats([0.0, 0.0, 10.0, 10.0], [1, 2, 3, 4])
    c = stats.boot_error_ci([0.0, 0.0, 10.0, 10.0], [1, 2, 3, 4], 4000, 0)
    assert np.isclose(e["robust_sd"], 1.4826 * 5) and c["robust_sd"][0] <= e["robust_sd"] <= c["robust_sd"][1]
    assert c["robust_sd"][1] > 0                                # the old rule gave (0, 0)
    rng = np.random.default_rng(0)
    err = 4 * np.round(rng.normal(0, 3, 3000) / 4)
    rec = np.repeat(np.arange(100), 30)
    e, c = stats.error_stats(err, rec), stats.boot_error_ci(err, rec, 4000, 0)
    for k in ("sd_trim90", "median", "p5", "p95", "robust_bias", "robust_sd"):
        assert c[k][0] <= e[k] <= c[k][1], (k, e[k], c[k])


def test_bootstrap_p_counts_only_defined_resamples():
    """Audit 12-04. boot_p is 2 min(P*(d <= 0), P*(d >= 0)) over the resamples with a defined difference: 50 at -1
    and 50 at +1 give 1.0 whatever the count of undefined (NaN) resamples beside them (the old rule divided by all
    4000 and gave 0.025); no finite resample gives NaN. paired_ratio reports the count of defined resamples."""
    from benchmarks.common import stats
    d = np.r_[-np.ones(50), np.ones(50), np.full(3900, np.nan)]
    assert stats.boot_p(d, 4000) == 1.0 and stats.boot_p(d[:100]) == 1.0
    assert np.isnan(stats.boot_p(np.full(10, np.nan)))
    assert stats.boot_p(-np.ones(200)) == 1.0 / 200            # floored at 1 / (defined resamples)
    r = stats.paired_ratio([1, 0], [1, 0], [0, 1], [0, 1], 10000, 42)
    assert r["d"] == 0.0 and r["p"] == 1.0 and 0 < r["valid"] < 10000 and r["ci"] == (0.0, 0.0)


def test_external_tool_version_is_in_the_cache_key(monkeypatch):
    """Audit 12-03. The cache file of an external method changes with the version of its tool (an output computed
    with another neurokit2 is not reused); the key of an OSET method does not depend on it."""
    from benchmarks.common import runner
    monkeypatch.setattr(runner.data, "fingerprint", lambda db, rec: "fp")
    assert runner.external_tool("neurokit_dwt") == "neurokit2" and runner.external_tool("ecgkit_wavedet") == "ecgkit"
    assert runner.external_tool("per_beat_median") is None and runner.external_salt("per_beat_median") is None
    paths = {}
    for ver in ("neurokit2==0.3.0", "neurokit2==0.3.1"):
        monkeypatch.setattr(runner, "external_version", lambda tool, ver=ver: ver)
        runner.external_salt.cache_clear()                      # (the version is read once per process)
        paths[ver] = (runner.cache_path("delin", "ludb", "neurokit_dwt", "1"),
                      runner.cache_path("delin", "ludb", "per_beat_median", "1"))
    a, b = paths.values()
    assert a[0] != b[0] and a[1] == b[1]

    def missing(tool):
        raise RuntimeError("not installed")
    monkeypatch.setattr(runner, "external_version", missing)
    runner.external_salt.cache_clear()
    assert runner.external_salt("neurokit_dwt") == "unavailable"
    runner.external_salt.cache_clear()


def test_rebuilding_a_spent_split_keeps_its_use_state(tmp_path):
    """Audit 12-05. A rebuild of a split with a spent list keeps test_locked, spent, history and data_use of the
    stored file, and stops when the rebuilt lists differ; a split without a spent list is written as rebuilt."""
    import json

    from benchmarks.config import build_splits as B
    stored = {"lists": {"validation": [1, 2], "test": [3, 4]}, "test_locked": False, "spent": ["test"],
              "history": {"test": "scored once"}, "data_use": {"test": "test (scored once)"}}
    (tmp_path / "s.json").write_text(json.dumps(stored))
    rebuilt = {"lists": {"validation": [1, 2], "test": [3, 4]}, "test_locked": True,
               "history": {"test": "locked, never scored"}, "data_use": {"test": "test (locked)"}, "counts": 4}
    B.write("s", rebuilt, tmp_path)
    got = json.loads((tmp_path / "s.json").read_text())
    assert got["test_locked"] is False and got["spent"] == ["test"] and got["history"] == stored["history"]
    assert got["data_use"] == stored["data_use"] and got["counts"] == 4
    with pytest.raises(SystemExit, match="spent"):
        B.write("s", dict(rebuilt, lists={"validation": [1, 2], "test": [3, 5]}), tmp_path)
    assert json.loads((tmp_path / "s.json").read_text()) == got            # the stored file is untouched
    B.write("fresh", rebuilt, tmp_path)                                     # no stored file: as rebuilt
    assert json.loads((tmp_path / "fresh.json").read_text())["test_locked"] is True
    assert B.keep_use_state(rebuilt, {"lists": {}, "spent": []}) is rebuilt  # nothing spent: as rebuilt


def test_report_only_skips_and_counts(tmp_path):
    """Audit 12-08. The report of ecg-wavedet-variants is written from a run archive: --report-only skips it and
    says why (it used to fail with StopIteration); the count of changed lines aligns the two texts, so one inserted
    line counts once."""
    from benchmarks.common import report_only as R
    old = "\n".join(f"line {i}" for i in range(50))
    new = old.replace("line 3\n", "line 3\ninserted\n")
    assert R.lines_changed(old, new) == 1 and R.lines_changed(old, old) == 0
    assert R.lines_changed(old, new.replace("line 40", "LINE 40")) == 2
    folder = tmp_path / "ecg-wavedet-variants" / "implementations" / "results" / "LATEST"
    folder.mkdir(parents=True)
    with pytest.raises(R.Skipped, match="run archive"):
        R.rebuild(folder, write=False)


def test_diff_hash_leaves_out_the_generated_pages(monkeypatch):
    """Audit 12-12. The hash of the uncommitted diff leaves out the files the page build writes (the same files the
    dirty flag leaves out), so regenerating the pages does not change the run record of a later run."""
    from benchmarks.common import metadata
    calls = []
    monkeypatch.setattr(metadata, "_git", lambda *a: calls.append(a) or "")
    metadata.diff_hash.__wrapped_untaped__()
    assert len(calls) == 2
    for args in calls:
        for want in ("benchmarks/OVERVIEW.md", "benchmarks/HOW-TO-READ.md", "benchmarks/*/METHODS.md",
                     "benchmarks/*/APPENDIX-agreement.md", "benchmarks/ecg-*/figures-leaderboard",
                     "benchmarks/ecg-*/figures", "benchmarks/*/*/results"):
            assert f":(exclude){want}" in args, want
    for path in ("benchmarks/HOW-TO-READ.md", "benchmarks/ecg-st-level/METHODS.md",
                 "benchmarks/ecg-st-level/figures-leaderboard/a.png"):
        assert metadata._is_result(f" M {path}")


def test_agreement_values_are_the_scored_records(monkeypatch):
    """Audit 12-51. The values of an agreement figure are those of the scored records: a record whose only pair
    lies beyond the matching tolerance (n_matched = 0) is a miss and is left out, so the bias and SD of the lines
    are those of the tables. Ten matched records with differences of -2 and +2 ms and one unmatched record 300 ms
    off: n = 10, bias 0 and SD 2.1 ms (the sample SD of the ten), not the 90 ms the eleven would give."""
    from benchmarks.common import figures_fiducial as FF
    from benchmarks.common import pagedata as D
    sid = D.scenario_id("ptbxl")
    diffs = [-2.0, 2.0] * 5
    rows = [{"scenario_id": sid, "method": "bayes", "fiducial": "QT", "lead": "global", "record": str(i),
             "ref_median_ms": "400", "method_median_ms": str(400 + d), "n_matched": "1"} for i, d in enumerate(diffs)]
    rows.append({"scenario_id": sid, "method": "bayes", "fiducial": "QT", "lead": "global", "record": "99",
                 "ref_median_ms": "400", "method_median_ms": "700", "n_matched": "0"})
    monkeypatch.setattr(D, "table", lambda kind, app, bench: rows)
    monkeypatch.setattr(D, "_scored_records", lambda db: None)
    ref, val = D.record_values("ptbxl", "bayes", "QT")
    assert ref.size == 10 and np.allclose(sorted(val - ref), sorted(diffs))
    bias, sd = FF.record_columns("ptbxl", "QT", [("bayes", "")])[0][4]
    assert bias == pytest.approx(0.0) and sd == pytest.approx(np.std(diffs, ddof=1)) and sd < 2.2
    # a table without the n_matched column (an older run) keeps every record with a value
    for r in rows:
        del r["n_matched"]
    assert D.record_values("ptbxl", "bayes", "QT")[0].size == 11


def _qrs_row(detector, **kw):
    r = {"detector": detector, "data_use": "validation", "records": 100.0, "tp": 2240.0, "fp": 0.0, "fn": 0.0,
         "se": 1.0, "se_low": 1.0, "se_high": 1.0, "ppv": 1.0, "ppv_low": 1.0, "ppv_high": 1.0, "bold_se": "",
         "bold_ppv": "", "r_robust_bias": 4.0, "r_robust_bias_low": 4.0, "r_robust_bias_high": 5.0,
         "r_robust_sd": 2.9652, "r_mean": 6.39, "r_sd": 10.3}
    r.update(kw)
    return r


def test_rpeak_table_merges_only_identical_detections(monkeypatch):
    """Audit 12-52 and 12-02. Two detectors with the same tp, fp, fn, robust bias and robust SD but another mean
    error have different detections: two full rows, no "identical to". Rows equal in every stored number are
    merged. Se and PPV are bold by the one rule (the paired interval wholly above 0)."""
    from benchmarks.common import figures_other as FO
    a, b = _qrs_row("likelihood", r_mean=6.46), _qrs_row("pipeline", r_mean=6.39)
    assert not FO.same_detections(a, b) and FO.same_detections(a, dict(a, detector="x", bold_se="1"))
    rows = {"likelihood": a, "pipeline": b,
            "likelihood_eig": _qrs_row("likelihood_eig", r_mean=6.46),          # equal to likelihood in every number
            "modified_pan_tompkins": _qrs_row("modified_pan_tompkins", se=0.99, se_low=0.98, se_high=0.995,
                                              d_se=-0.01, d_se_low=-0.02, d_se_high=-0.005, d_ppv=0.01,
                                              d_ppv_low=0.002, d_ppv_high=0.02)}
    monkeypatch.setattr(FO, "_rows_or_none", lambda lst: rows if lst == "ludb" else None)
    md = FO.qrs_table()
    line = lambda name: next(ln for ln in md.split("\n") if ln.startswith(f"| {name}"))
    assert "identical to" not in line(FO.Q["pipeline"].short) and "identical to" not in line(FO.Q["likelihood"].short)
    assert f"identical to {FO.Q['likelihood'].short}" in line(FO.Q["likelihood_eig"].short)
    pt = line(FO.Q["modified_pan_tompkins"].short)
    assert "**100.00**" in pt and "**99.00**" not in pt       # PPV interval above 0: bold; Se interval below 0: not
    # the benchmark's own identical_to column wins when it is filled
    rows["pipeline"]["identical_to"] = "likelihood"
    assert FO.qrs_twin(rows, "pipeline", ["likelihood"]) == "likelihood"


def test_snr_figure_groups_hold_every_scored_detector():
    """Audit 12-53. The every-detector figure is built from the detectors the run scored, in panels of four: with
    the six NeuroKit2 detectors of the addition every one of them is in a group."""
    from benchmarks.common import figures_other as FO
    keys = list(FO.Q)
    rows = [{"detector": k, "snr": "0"} for k in keys] + [{"detector": "not_in_the_registry", "snr": "0"}]
    groups = FO.snr_groups(rows)
    assert [k for g in groups for k in g] == keys and all(1 <= len(g) <= FO.SNR_PER_PANEL for g in groups)
    assert any(k.startswith("neurokit_peaks") for k in keys)
    assert FO.snr_scored(rows[:3]) == keys[:3]


def test_dodged_rows_mark_a_value_beyond_the_axis():
    """Audit 12-54. A value beyond the axis is drawn as an arrow and returned, so that the caption names it; a
    value inside is not returned."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from benchmarks.common import figures_other as FO
    from benchmarks.common import pagestyle as S
    ms = list(S.QRS.values())[:2]
    fig, ax = plt.subplots()
    try:
        out = S.dodged_rows(ax, ["paced"], ms, {("paced", ms[0].key): (73.8, 70.0, 77.0, True),
                                                ("paced", ms[1].key): (2.0, 1.0, 3.0, False)}, FO.MISS_XLIM)
        assert out == [("paced", ms[0].key, 73.8)]
        assert any(ln.get_marker() == ">" for ln in ax.lines)
        note = FO.clipped_note([("missed beats", "MIT-BIH paced", ms[0].key, 73.8)])
        assert ms[0].short in note and "73.8 %" in note and FO.clipped_note([]) == ""
    finally:
        plt.close(fig)


def test_ladder_counts_use_one_rule_for_both_directions(monkeypatch):
    """Audit 12-55. The counts of the paired ΔRMS ladder judge "below 0" and "above 0" by the same test, the
    stored 95 % interval (pagedata.paired_side)."""
    from benchmarks.common import figures_fiducial as FF
    assert FF.rms_side({"d_rms_low": -3.0, "d_rms_high": -1.0}) == -1
    assert FF.rms_side({"d_rms_low": 0.5, "d_rms_high": 2.0}) == 1
    assert FF.rms_side({"d_rms_low": -0.5, "d_rms_high": 2.0}) == 0 and FF.rms_side({}) is None
    ps = FF.STORY_MEASURES
    iv = [(-3.0, -1.0), (-2.0, -0.5), (0.5, 2.0)] + [(-1.0, 1.0)] * (len(ps) - 3)
    row = lambda i: {"d_rms_vs_default": sum(iv[i]) / 2, "d_rms_low": iv[i][0], "d_rms_high": iv[i][1]}
    keep = dict(FF.SCORES)
    try:
        FF.SCORES.clear()
        FF.SCORES.update({"ludb": {(k, p): row(i) for k in ("ecgkit_wavedet", "wavedet") for i, p in enumerate(ps)},
                          "crossfit": {("bayes_cardiologists_crossfit", p): row(i) for i, p in enumerate(ps)},
                          "ptbxl": {}})
        c = FF.ladder_counts()["ludb"]
        assert c["wavedet"] == (2, 1, len(ps)) and c["bayes_cardiologists_crossfit"] == (2, 1, len(ps))
    finally:
        FF.SCORES.clear()
        FF.SCORES.update(keep)


def test_page_names_and_marks_of_the_registries(monkeypatch):
    """Audit 12-56, 12-57, 12-58, 12-61, 12-62. name_of needs the database block; the QTDB sentence about the
    fusion calibrated to human annotations says "not available" only when the run did not score it; a run of the
    PTB-XL test list selects its "test" rows and labels them; no two methods of a registry with one color and
    group share a marker shape ("h" and "H" are one shape); the plane limits come from the registry; the
    unreachable renderers are gone."""
    from benchmarks.common import figures_fiducial as FF
    from benchmarks.common import pagedata as D
    from benchmarks.common import pagestyle as S
    with pytest.raises(TypeError):
        FF.name_of("bayes")                                                  # db is required
    keep = dict(FF.SCORES)
    try:
        FF.SCORES.clear()
        FF.SCORES.update({"qtdb": {("bayes_cardiologists", "QT"): {}}, "crossfit": {}})
        assert FF.qtdb_fusion_scored() and "not available" not in FF.qtdb_fusion_note()
        FF.SCORES["qtdb"] = {(FF.REF, "QT"): {}}
        assert not FF.qtdb_fusion_scored() and "not available" in FF.qtdb_fusion_note()
    finally:
        FF.SCORES.clear()
        FF.SCORES.update(keep)
    # 12-58: the rows of the list the run scored
    part, use = D.FP_DB["ptbxl"]["part"], FF.USE["ptbxl"]
    try:
        monkeypatch.setattr(D, "scored_list_of", lambda db: "test")
        monkeypatch.setattr(D, "has", lambda app, bench: True)
        monkeypatch.setattr(D, "read", lambda app, bench, name="scores.csv": [
            {"part": "test", "method": "bayes", "point": "QT", "err_mean": "1.5"},
            {"part": "validation", "method": "bayes", "point": "QT", "err_mean": "9.0"}])
        monkeypatch.setattr(D, "qtdb_interobserver", lambda: D.Rows(what="x"))
        monkeypatch.setattr(D, "shipped_hashes", lambda: (D.Rows(what="x"), ""))
        monkeypatch.setattr(D, "unig_vs_12sl", lambda: {})
        FF.bind()
        assert D.FP_DB["ptbxl"]["part"] == "test" and FF.USE["ptbxl"].startswith("test")
        assert FF.SCORES["ptbxl"][("bayes", "QT")]["err_mean"] == 1.5
    finally:
        monkeypatch.undo()
        for db in ("ptbxl", "unig"):
            D.FP_DB[db]["part"] = part
            FF.USE[db] = use
        FF.SCORES.clear()
        FF.SCORES.update(keep)
    # 12-61
    assert S.marker_shape("h") == S.marker_shape("H") and S.marker_shape("d") == S.marker_shape("D")
    for reg in (S.DELIN, S.QRS, S.MEAS, S.ST):
        seen = {}
        for k, m in reg.items():
            key = (m.color, S.marker_shape(m.marker), m.group)
            assert key not in seen, f"{k} and {seen[key]} share colour, marker shape and group"
            seen[key] = k
    bulk = FF.bulk_keys()
    assert {k for k, m in FF.M.items() if m.group in ("comp", "fusion")} <= set(bulk)
    assert {"ecgkit_wavedet", "pbm200", "per_beat_median", "bayes"} <= set(bulk)
    # 12-62
    for mod, names in ((FF, ("fdb", "table_mean_sd", "table_detail", "crossfit_sd_pairs", "plane_keys",
                             "fig_measure", "fig_se_stored")), (S, ("group_legend", "_edge", "_edge_marks"))):
        assert not [n for n in names if hasattr(mod, n)]


def test_published_pages_state_the_rule_of_the_marks():
    """The published benchmark pages and documents: no adjusted p value and no step-down adjustment is named, and
    HOW-TO-READ.md says that the intervals are not adjusted for the number of comparisons and that a few marked
    differences are then expected by chance."""
    bench = NEW / "benchmarks"
    how = (bench / "HOW-TO-READ.md").read_text(encoding="utf-8")
    assert "not adjusted for the number of comparisons" in how and "expected by chance" in how
    assert "seed" in how
    # (the names of the two dropped procedures, written in halves so that this file does not hold them)
    banned = ("ho" + "lm", "benja" + "mini", "p_adj")
    bad = []
    for p in sorted(bench.rglob("*")):
        if p.suffix in (".md", ".py", ".json", ".tex", ".csv") and "__pycache__" not in p.parts:
            text = p.read_text(encoding="utf-8", errors="ignore").lower()
            if any(w in text for w in banned):
                bad.append(str(p.relative_to(bench)))
    assert not bad, bad
    from benchmarks.common import config
    assert config.protocol()["protocol_version"] == 3


def test_pages_read_the_rescored_tables_entirely(tmp_path, monkeypatch):
    """Audit 12-01 and its follow-up (5.1.0). For a run archived before protocol version 3 the pages read the
    scores of the same run scored again (pagedata.rescored) entirely: every estimate, interval, paired difference
    and reference row of a page is the one its report prints, nothing of the run's stored table is merged in.
    Known answer: the stored rows compare with per_beat_median, the re-scored rows with bayes; the page reads
    bayes, its paired interval and the row the stored table does not hold. A benchmark without a re-scored table
    is read from the run and counted as such; a benchmark the run does not hold stays unavailable."""
    import csv
    import json

    from benchmarks.common import figures_fiducial as FF
    from benchmarks.common import pagedata as D
    cols = ["part", "method", "point", "reference_row", "err_robust_sd", "ci_robust_sd_low", "ci_robust_sd_high",
            "d_rbias", "d_rbias_low", "d_rbias_high"]
    stored = [dict(zip(cols, ("validation", "per_beat_median", "QT", "per_beat_median", "5.9", "0.0", "0.0", "", "",
                              ""))),
              dict(zip(cols, ("validation", "bayes", "QT", "per_beat_median", "7.4", "0.0", "0.0", "4.0", "1.0",
                              "6.0")))]
    again = [dict(zip(cols, ("validation", "per_beat_median", "QT", "bayes", "5.9", "2.9", "8.9", "-3.0", "-5.0",
                             "-2.0"))),
             dict(zip(cols, ("validation", "bayes", "QT", "bayes", "7.4", "4.4", "10.4", "", "", ""))),
             dict(zip(cols, ("validation", "bayes_unig", "QT", "bayes", "7.0", "4.0", "10.0", "0.0", "0.0", "2.0")))]

    def table(path, rows, comment=None):
        path.parent.mkdir(parents=True)
        with open(path, "w", newline="") as fh:
            if comment:
                fh.write(comment)
            w = csv.DictWriter(fh, cols)
            w.writeheader()
            w.writerows(rows)

    run = tmp_path / "run"
    for b in ("b", "only_run"):
        table(run / "results" / "ecg-x" / b / "scores.csv", stored)
    (run / "manifest.json").write_text(json.dumps({"benchmarks": {}}))
    table(tmp_path / "bench" / "ecg-x" / "b" / "results" / "LATEST" / "scores.csv", again,
          "# archive=$OSET_BENCH_ARCHIVE/run\n")
    table(tmp_path / "bench" / "ecg-x" / "not_in_run" / "results" / "LATEST" / "scores.csv", again)
    monkeypatch.setitem(D.RUN, "dir", run)
    keep = dict(D.RESCORED)
    try:
        D.rescored(tmp_path / "bench")
        rows = D.read("ecg-x", "b")
        assert rows == again                                               # the report's table, row for row
        assert {FF.row_ref(r) for r in rows} == {"bayes"}                  # the report's reference row
        pbm = rows[0]
        assert (pbm["d_rbias"], pbm["d_rbias_low"], pbm["d_rbias_high"]) == ("-3.0", "-5.0", "-2.0")
        assert D.RESCORED["rows"]["ecg-x", "b"] == [3, True]
        assert D.read("ecg-x", "only_run") == stored                       # no re-scored table: the run's, counted
        assert D.RESCORED["rows"]["ecg-x", "only_run"] == [2, False]
        with pytest.raises(D.NotAvailable):
            D.read("ecg-x", "not_in_run")                                  # a table of a benchmark the run lacks
        D.rescored(None)
        assert D.read("ecg-x", "b") == stored                              # without --rescored: the run's table
    finally:
        D.RESCORED.update(keep)
        D._read_result.cache_clear()
        D.analyses_table.cache_clear()


def test_published_ptbxl_pages_use_the_reference_row_of_the_reports():
    """The published PTB-XL tables of the pages name the reference row of the reports (config/protocol.json
    reference_method_by_scenario: the fusion calibrated to the scenario's reference), and the re-scored scores hold
    no other reference row."""
    import csv

    from benchmarks.common import config
    by = config.protocol()["reference_method_by_scenario"]
    bench = NEW / "benchmarks" / "ecg-fiducial-points"
    for name, key in (("ptbxl_12sl", "ptbxl_12sl"), ("ptbxl_unig", "ptbxl_unig")):
        want = by[key] if key in by else by[{"ptbxl_12sl": "12sl", "ptbxl_unig": "unig"}[key]]
        for folder in ("LATEST", "TEST"):
            f = bench / name / "results" / folder / "scores.csv"
            if not f.is_file():
                continue
            with open(f, newline="", encoding="utf-8") as fh:
                rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
            assert {r["reference_row"] for r in rows if r.get("reference_row")} == {want}, (name, folder)
    readme = (bench / "README.md").read_text(encoding="utf-8")
    assert "reference row, OSET fusion (Uni-G)" in readme or "OSET fusion (Uni-G) (ref.)" in readme
    assert "OSET fusion (12SL) (ref.)" in readme


def test_ludb_diagnosis_strata_match_whole_words():
    """Audit 13-01. A LUDB stratum is found from whole words of a diagnosis line: "Incomplete right bundle branch
    block." is not a complete block (the substring test put it in the wide-QRS stratum), the database's spelling
    of the conduction delay and a qualified rhythm are still found, and the stored strata table of the validation
    half counts 6 records in the stratum (23 before the fix)."""
    import re

    from benchmarks.ecg_fiducial_points import extras
    has = extras.ludb_has
    assert not has(["Incomplete right bundle branch block."], extras.LUDB_WIDE)
    assert not has(["Incomplete left bundle branch block."], extras.LUDB_WIDE)
    assert has(["Complete right bundle branch block."], extras.LUDB_WIDE)
    assert has(["Rhythm: Sinus rhythm.", "Complete left bundle branch block."], extras.LUDB_WIDE)
    assert has(["Non-specific intravintricular conduction delay."], extras.LUDB_WIDE)
    assert has(["Rhythm: Atrial flutter, typical."], extras.LUDB_NO_P)
    assert not has(["Rhythm: Sinus rhythm."], extras.LUDB_NO_P)
    assert has(["Cardiac pacing: Biventricular pacing."], extras.LUDB_PACED)
    assert not has([], extras.LUDB_WIDE)
    strata = NEW / "benchmarks" / "ecg-fiducial-points" / "ludb_across" / "results" / "LATEST" / "strata.md"
    if strata.is_file():
        text = strata.read_text(encoding="utf-8")
        got = re.search(r"conduction delay \((\d+) records\)", text)
        assert got and int(got.group(1)) == 6, got


def test_negative_zero_is_printed_unsigned():
    """No table prints "-0.0": stats.unsigned_zero rewrites a rounded negative zero (with either minus sign) to
    the unsigned zero and leaves every other number alone; no published page or stored table text holds one."""
    import re

    from benchmarks.common import stats
    u = stats.unsigned_zero
    assert u("[-0.0, +0.4]") == "[0.0, +0.4]" and u("[-0.0,-0.0]") == "[0.0,0.0]"
    assert u("−0.00 ms") == "0.00 ms" and u("-0 ms") == "0 ms"
    assert u("-0.04 and -10.0 and 1-0.0 and -0.0.1") == "-0.04 and -10.0 and 1-0.0 and -0.0.1"
    assert u(["-0.0", "x"]) == ["0.0", "x"] and u(None) is None and u(-0.0) == 0.0
    bench = NEW / "benchmarks"
    pat = re.compile(r"(?<![\w.])[-−]0(?:\.0+)?(?![\d.])")
    bad = []
    for p in sorted(bench.rglob("*")):
        if p.suffix in (".md", ".tex") and "__pycache__" not in p.parts and p.name != "PROTOCOL.md":
            n = len(pat.findall(p.read_text(encoding="utf-8", errors="ignore")))
            if n:
                bad.append((str(p.relative_to(bench)), n))
    assert not bad, bad
    how = (bench / "HOW-TO-READ.md").read_text(encoding="utf-8")
    assert "quantized to the sampling grid" in how and "single value" in how


def test_options_report_states_the_data_use_of_the_split_files():
    """Audit 13-03. The options report takes the data use of each list from its split file: a list seen during
    development is named so, never called locked."""
    from benchmarks.common import config
    from benchmarks.ecg_fiducial_points.options import benchmark as opt
    use = opt.data_uses()
    assert set(use) == {"ludb", "qtdb", "ptbxl"}
    assert use["ludb"] == config.data_use("ludb", "validation")
    text = opt.limits_data_use(["ludb", "qtdb", "ptbxl"], use)
    assert "locked" not in text.lower() and text[0].isupper() and text.endswith(".")
    for d in use:
        seen = opt.SEEN in use[d] and "not seen" not in use[d]
        head = text.split(";")[0]
        assert (opt.DATASET_NAMES[d] in head) == seen or not seen
    made = opt.limits_data_use(["ludb", "ptbxl"], {"ludb": opt.SEEN, "ptbxl": "validation, not seen"})
    assert made.startswith(f"The {opt.DATASET_NAMES['ludb']} list was seen during development")
    assert f"the {opt.DATASET_NAMES['ptbxl']} validation list was not" in made


def test_metrics_text_states_the_matching_of_the_benchmark():
    """Audit 13-07. The Metrics paragraph of a report states the matching its benchmark uses: the beat matching by
    default, the P-wave benchmark's own tolerance (config pwave_match_ms) with no beat matching."""
    from benchmarks.common import config
    from benchmarks.ecg_fiducial_points import framework
    from benchmarks.ecg_fiducial_points.pwave import benchmark as pw
    proto = config.protocol()
    default = framework.metrics_text()
    assert "**Reference beats and matching.**" in default and f"within ±{proto['beat_match_ms']:g} ms" in default
    own = pw.MATCHING.format(tol=proto["pwave_match_ms"], tmin=1, tmax=2)
    text = framework.metrics_text(own)
    assert own in text and "**Reference beats and matching.**" not in text
    assert "no beat matching" in text and f"±{proto['pwave_match_ms']:g} ms" in text
    assert f"±{proto['beat_match_ms']:g} ms" not in text


def test_every_page_and_leaderboard_opens_with_the_split_table():
    """Audit 13-09. Every generated page of an application (README, LEADERBOARD, METHODS, appendix) holds the
    train / validation / test split table before its first result section."""
    bench = NEW / "benchmarks"
    bad = []
    for app in sorted(p for p in bench.iterdir() if p.is_dir() and p.name.startswith("ecg-")
                      and (p / "__init__.py").exists()):
        for name in ("README.md", "LEADERBOARD.md", "METHODS.md", "APPENDIX-agreement.md"):
            f = app / name
            if not f.is_file():
                continue
            text = f.read_text(encoding="utf-8")
            at = text.find("Unseen test set |")
            if at < 0 or at > len(text) // 2 and len(text) > 4000 and name != "LEADERBOARD.md":
                bad.append(f"{app.name}/{name}")
    assert not bad, bad


def test_share_is_computed_from_the_counts():
    """Audit 13-11. A share is computed from its counts (1415 of 1420 is 99.6 %, not the 99.7 % of a ratio that
    was rounded when stored)."""
    import math

    from benchmarks.common import pagedata as D
    assert f"{D.share_pct(1415, 1420):.1f}" == "99.6"
    assert D.share_pct("7", "8") == 87.5 and math.isnan(D.share_pct(1, 0)) and math.isnan(D.share_pct(1, "x"))


def test_qtdb_pages_state_one_thing_about_the_fusion():
    """The QTDB pages never say both that OSET fusion (human annotations) is scored on QTDB and that it is not
    available there. The run scores it (the calibration distributed with OSET, fitted on 12-lead 500 Hz records,
    applied to 2-lead 250 Hz records), so the published pages and the report say that and nothing else."""
    import csv

    from benchmarks.common import figures_fiducial as FF
    bench = NEW / "benchmarks" / "ecg-fiducial-points"
    f = bench / "qtdb" / "results" / "LATEST" / "scores.csv"
    with open(f, newline="", encoding="utf-8") as fh:
        scored = any(r["method"] == "bayes_cardiologists"
                     for r in csv.DictReader(line for line in fh if not line.startswith("#")))
    assert scored
    assert "not available" in FF.QTDB_NO_CAL and "applied to these 2-lead" in FF.QTDB_CAL_APPLIED
    for name in ("README.md", "LEADERBOARD.md", "METHODS.md", "APPENDIX-agreement.md", "qtdb/results/LATEST/report.md",
                 "qtdb/README.md"):
        p = bench / name
        if not p.is_file():
            continue
        text = p.read_text(encoding="utf-8")
        assert "no human-annotation calibration" not in text, name
        assert "no cardiologist calibration" not in text, name
    assert "applied to" in (bench / "README.md").read_text(encoding="utf-8")
    report = (bench / "qtdb" / "results" / "LATEST" / "report.md").read_text(encoding="utf-8")
    assert "2-lead" in report and "12-lead" in report


def test_ludb_across_reference_convention_is_stated_and_its_guard_known(monkeypatch):
    """The LUDB across-lead reference: the convention is one text (scoring.LUDB_ACROSS_RULE) that the report and
    the page print, and the effect of an outlier rule on the reference T end is computed from the marks alone.
    Known answer: three leads end the T wave at 400, 404 and 450 with peaks at 300, 302 and 360 (500 Hz): the
    80 ms rule drops the third lead (peak 120 ms after the earliest), so the guarded end is 404, 92 ms before the
    latest; the median lead end (404) lies the same 92 ms before it."""
    from benchmarks.ecg_fiducial_points import scoring
    rule = scoring.LUDB_ACROSS_RULE
    for words in ("earliest", "latest", "no outlier rule", "leads that mark the beat's QRS"):
        assert words in rule
    beat = {"lead": {"i": {"t_offset": 400, "t_peak": 300}, "ii": {"t_offset": 404, "t_peak": 302},
                     "v2": {"t_offset": 450, "t_peak": 360}, "v6": {"qrs_onset": 10}}}
    plain = {"lead": {"i": {"t_offset": 400, "t_peak": 300}}}
    monkeypatch.setattr(scoring, "ludb_reference", lambda rec, fs: {"1": [beat, plain], "2": [{"lead": {}}]}[rec])
    g = scoring.ludb_t_end_guard(["1", "2"], 500.0)
    assert (g["beats"], g["moved"]) == (2, 1)
    assert g["guard_ms"] == pytest.approx(-46.0) and g["median_ms"] == pytest.approx(-46.0)
    assert scoring.ludb_t_end_guard(["2"], 500.0)["beats"] == 0
    page = (NEW / "benchmarks" / "ecg-fiducial-points" / "README.md").read_text(encoding="utf-8")
    report = (NEW / "benchmarks" / "ecg-fiducial-points" / "ludb_across" / "results" / "LATEST" / "report.md")
    assert "no outlier rule" in page and "no outlier rule" in report.read_text(encoding="utf-8")


def test_implementations_report_wording():
    """Audit 13-04. The implementations report says how its marks are made (within each reference, over its
    measures) and its Protocol line reads as a sentence."""
    f = NEW / "benchmarks" / "ecg-wavedet-variants" / "implementations" / "results" / "LATEST" / "report.md"
    text = f.read_text(encoding="utf-8")
    assert "Statistics,per" not in text and "Statistics, " in text


def test_patient_bootstrap_reads_the_rescored_reference_row(tmp_path):
    """The patient-clustered analysis takes the reference row of a benchmark from the table of the run scored again
    when one is given (archive_analyses --rescored), else from the run's stored table: the record and the patient
    intervals of a page then share the row."""
    from benchmarks.ecg_fiducial_points import archive_analyses as A
    head = "part,method,point,reference_row\n"
    run = tmp_path / "run" / "results" / A.APP / "b"
    run.mkdir(parents=True)
    (run / "scores.csv").write_text(head + "validation,wavedet,QT,per_beat_median\n")
    new = tmp_path / "bench" / A.APP / "b" / "results" / "LATEST"
    new.mkdir(parents=True)
    (new / "scores.csv").write_text("# archive=x\n" + head + "validation,wavedet,QT,bayes\ntuning,wavedet,PR,x\n")
    assert A.suite_reference_rows(tmp_path / "run", "b", "validation") == {"QT": "per_beat_median"}
    assert A.suite_reference_rows(tmp_path / "run", "b", "validation", tmp_path / "bench") == {"QT": "bayes"}
    assert A.suite_reference_rows(tmp_path / "run", "b", "validation", tmp_path / "none") == {"QT": "per_beat_median"}
    assert A.suite_reference_rows(tmp_path / "run", "missing", "validation") is None


def test_pages_define_the_robust_statistics_at_first_use():
    """A page that uses "robust SD" or "robust bias" carries their definition (1.4826 × MAD of the record medians)
    before the block of the first use; a page that already defines them, or does not use them, is unchanged."""
    from benchmarks.common import report
    page = "# T\n\nIntro.\n\n| A | R robust SD (ms) |\n|---|---|\n| x | 1.0 |\n"
    out = report.define_robust(page).split("\n")
    assert out[4] == report.ROBUST_DEFINITION and out[5] == "" and out[6].startswith("| A |")
    assert "1.4826" in report.ROBUST_DEFINITION
    assert report.define_robust(report.define_robust(page)) == report.define_robust(page)
    assert report.define_robust("# T\n\nNo such term.\n") == "# T\n\nNo such term.\n"
    for p in sorted((NEW / "benchmarks").glob("ecg-*/*.md")) + [NEW / "benchmarks" / "HOW-TO-READ.md"]:
        if "detailed-report" in str(p):
            continue
        text = p.read_text(encoding="utf-8")
        if "robust sd" in text.lower():
            assert "1.4826" in text, p.name


def test_unig_written_out_at_first_use():
    """Every benchmark page that names Uni-G gives its full name at the first use (report.define_unig): in place of
    the name in a sentence or cell, as a note before the block when the first use is a label."""
    from benchmarks.common import report
    d = report.define_unig
    assert d("# Against Uni-G\n\n12SL and Uni-G agree.") == f"# Against Uni-G\n\n12SL and {report.UNIG_NAME} agree."
    assert d("| GE 12SL and Uni-G (PTB-XL+) |") == \
        "| GE 12SL and the University of Glasgow Program (Uni-G; PTB-XL+) |"
    assert d("a\n\nb\nthe Uni-G-trained fusion") == f"a\n\n{report.UNIG_DEFINITION}\n\nb\nthe Uni-G-trained fusion"
    assert d("no such name") == "no such name"
    for f in sorted(report.BENCH.rglob("*.md")):
        t = f.read_text(encoding="utf-8")
        assert d(t) == t, f"{f.relative_to(report.BENCH)}: Uni-G is not written out"
