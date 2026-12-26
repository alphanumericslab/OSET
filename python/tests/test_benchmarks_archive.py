"""Tests of the benchmarks' run archive (benchmarks/common/archive.py; benchmarks/PROTOCOL.md, "Stored results").

Without data: the typed JSON of the tape, the WFDB annotation round trip with wfdbx at 10 kHz (times within 0.1 ms,
every field kept) and its field limits, the method ids, the beat association of the per_beat table (a missing
point stays missing with its reason, the beat indices are kept), the sealed path of a locked test list (a fake
benchmark: the run under sealed/, only sealed_run.json left in the results folder, the bootstrap index arrays),
the resample indices, and the patient-clustered bootstrap of archive_analyses from a run folder alone (its table read
back by the pages; a sealed run's patient index arrays). With the databases (marked slow): a small run of several benchmarks recorded, then replayed
from its archive alone (no data root, no cache, no method call), with identical scores and reports.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import csv
import gzip
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

NEW = Path(__file__).resolve().parents[2]
if not (NEW / "benchmarks" / "__init__.py").exists():     # e.g. the tests of an sdist (benchmarks/ not shipped)
    pytest.skip("benchmarks/ is not in this tree", allow_module_level=True)
if str(NEW) not in sys.path:
    sys.path.insert(0, str(NEW))

from benchmarks.common import archive, config, stats


@pytest.fixture
def run(monkeypatch, tmp_path):
    """A recording run folder in tmp_path (the archive root there too); the archive state reset around the test."""
    monkeypatch.setenv(archive.ARCHIVE_ENV, str(tmp_path / "archive"))
    monkeypatch.setenv(archive.MODE_ENV, archive.RECORD)
    rd = tmp_path / "archive" / "20260101T000000Z_test"
    rd.mkdir(parents=True)
    monkeypatch.setenv(archive.RUN_ENV, str(rd))
    archive.reset()
    yield rd
    archive.reset()


def test_recorded_calibrations_match_their_files():
    """Every file a committed report records with a sha256 (the shipped calibrations, the benchmark-only refits)
    still has that checksum: the archived raw outputs of a fusion are keyed by its calibration's checksum, so an
    edit of the file, even of its descriptive text, would stop the replay of the run (--from-archive)."""
    import hashlib

    def entries(o):
        if isinstance(o, dict):
            if isinstance(o.get("sha256"), str) and isinstance(o.get("path"), str):
                yield o["path"], o["sha256"]
            for v in o.values():
                yield from entries(v)
        elif isinstance(o, list):
            for v in o:
                yield from entries(v)

    bad = []
    for meta in sorted((NEW / "benchmarks").glob("*/*/results/LATEST/metadata.json")):
        for rel, sha in entries(json.loads(meta.read_text())):
            f = NEW / rel
            if f.suffix == ".json" and f.is_file() and "config" not in f.parts:
                now = hashlib.sha256(f.read_bytes()).hexdigest()
                if now != sha:
                    bad.append(f"{meta.relative_to(NEW)}: {rel} is {now[:12]}, recorded {sha[:12]}")
    assert not bad, "\n".join(bad)


def test_replay_reads_the_runs_own_keyed_folder(tmp_path, monkeypatch):
    """A replay with later code reads the run's single <method>_<key> folder of a stage, notes it, and refuses
    when two keyed folders of the same method could be meant."""
    rd = tmp_path / "run"
    base = rd / "raw" / "features" / "ludb"
    archive.write_gz_json(base / "cardiologists_aaaaaaaaaaaaaaaa" / ("1" + archive.RAW_EXT), {"v": 1})
    monkeypatch.setenv(archive.MODE_ENV, archive.REPLAY)
    monkeypatch.setenv(archive.RUN_ENV, str(rd))
    notes = tmp_path / "notes.tsv"
    monkeypatch.setenv(archive.REPLAY_NOTES_ENV, str(notes))
    monkeypatch.delenv(archive.ADD_ENV, raising=False)
    assert archive.raw_get("features", "ludb", "cardiologists_bbbbbbbbbbbbbbbb", "1") == {"v": 1}
    assert "aaaaaaaaaaaaaaaa" in notes.read_text()
    archive.write_gz_json(base / "cardiologists_cccccccccccccccc" / ("1" + archive.RAW_EXT), {"v": 2})
    with pytest.raises(archive.ArchiveMissing):
        archive.raw_get("features", "ludb", "cardiologists_bbbbbbbbbbbbbbbb", "1")


def test_typed_json_round_trip():
    obj = {"a": np.arange(6, dtype=float).reshape(2, 3), "t": (1, 2), "s": {3, 1}, "nan": float("nan"),
           "inf": -np.inf, "i": np.int64(7), "nested": [{"x": np.array([1, 2], np.int32)}]}
    back = archive.loads(archive.dumps(obj))
    assert isinstance(back["a"], np.ndarray) and back["a"].shape == (2, 3) and np.array_equal(back["a"], obj["a"])
    assert back["t"] == (1, 2) and back["s"] == {1, 3}
    assert np.isnan(back["nan"]) and back["inf"] == -np.inf and back["i"] == 7
    assert back["nested"][0]["x"].dtype == np.int32


def test_no_absolute_paths_in_messages():
    from benchmarks.common.data import NEW, data_root
    msg = archive.scrub(f"can't read {data_root()}/ludb/1 nor {NEW}/x nor {Path.home()}/y")
    assert str(Path.home()) not in msg and "$DATA/ludb/1" in msg and "$NEW/x" in msg and "~/y" in msg
    assert archive.canonical(Path(data_root()) / "a" / "b") == "$DATA/a/b"


def test_resample_indices_are_the_bootstrap_draws():
    """stats.resample_indices is the draw of every record bootstrap (PCG64 seeded by the protocol's seed)."""
    a = stats.resample_indices(5, 3, 11)
    b = np.random.default_rng(11).integers(0, 5, (3, 5))
    assert np.array_equal(a, b)


def test_wfdb_round_trip(tmp_path):
    pytest.importorskip("wfdbx")
    fs = 360.0
    rng = np.random.default_rng(0)
    t = np.sort(rng.uniform(10, 3000, 50))
    events = [(float(x), "(" if i % 3 == 0 else ("N" if i % 3 == 1 else ")"), 2 + i % 5, i % 12, i % 3,
               f"b={i}") for i, x in enumerate(t)]
    events.append((float(t[0]), "N", archive.METHOD_ID_REFERENCE, archive.GLOBAL_CHAN, 1, "b=0"))
    path = tmp_path / "ann" / "100"
    n = archive.write_wfdb(path, events, fs)
    assert n == len(events)
    assert path.with_name("100." + archive.WFDB_EXT).exists()
    back = archive.read_wfdb(path, fs)
    want = sorted(events, key=lambda e: (e[0], e[2], e[3], e[4]))
    assert len(back) == len(want)
    for a, b in zip(back, want):
        assert abs(a[0] - b[0]) * 1000.0 / fs <= 0.1          # ms: 10 kHz ticks
        assert a[1:5] == b[1:5] and a[5] == b[5]
    assert not list(path.parent.glob(".*"))                   # the temporary file was renamed


def test_wfdb_field_limits():
    archive.check_wfdb_fields([0, 127], [0, 255], [-128, 2], ["x" * 255])
    for args in (([128], [0], [0], [""]), ([0], [256], [0], [""]), ([0], [-1], [0], [""]),
                 ([0], [0], [200], [""]), ([0], [0], [0], ["x" * 256])):
        with pytest.raises(OverflowError):
            archive.check_wfdb_fields(*args)


def test_method_ids():
    tab = archive.method_table()
    assert tab[archive.METHOD_ID_REFERENCE]["short"] == "reference" and tab[archive.METHOD_ID_RPEAKS]["short"]
    assert max(tab) <= 127 and len({v["short"] for v in tab.values()}) == len(tab)
    ids = archive.method_ids()
    k = next(m["key"] for m in config.methods()["delineators"])
    assert archive.method_id(k) == ids[k] and archive.method_id(k + "_abc123") == ids[k]
    with pytest.raises(KeyError):
        archive.method_id("no_such_method")


def test_median_alignment_and_point_rows():
    """The median-beat alignment finds a known shift (OSET's R on the reference beat's axis, ms), and the point rows
    put the reference's points on the method's R-relative axis; a missing method point is a miss, a missing
    alignment gives no rows."""
    from benchmarks.ecg_fiducial_points import export
    from benchmarks.ecg_fiducial_points.scoring import ptbxl_point_rows
    fs, n = 500.0, 600
    t = np.arange(n)
    beat = np.vstack([np.exp(-0.5 * ((t - 300) / 6.0) ** 2) * 1000.0, -np.exp(-0.5 * ((t - 380) / 20.0) ** 2) * 300.0])
    avg, center = beat[:, 40:540], 260          # OSET's R (sample 300 of the reference beat) at sample 260 of avg
    off, corr = export.median_alignment((beat, fs, ["I", "II"]), avg, center, ["I", "II"], fs)
    assert off == pytest.approx(300 * 2.0) and corr > 0.99
    assert export.median_alignment(None, avg, center, ["I"], fs) == (None, None)
    raw = {"fs": fs, "windows": [{"global": {"qrs_onset": 240, "qrs_offset": 290, "t_offset": None},
                                  "avg_center": 250, "codes": {}}]}
    ref = {"qrs_onset": 560.0, "qrs_offset": 700.0, "t_offset": 900.0, "p_onset": None}
    a = ptbxl_point_rows(raw, "7", ref, 580.0).arrays()
    got = {k: (r, v) for k, r, v in zip(a["point"], a["ref"], a["val"])}
    assert got["qrs_onset"] == (-20.0, -20.0) and got["qrs_offset"] == (120.0, 80.0)
    assert got["t_offset"][0] == 320.0 and np.isnan(got["t_offset"][1]) and "p_onset" not in got
    assert ptbxl_point_rows(raw, "7", ref, None).arrays()["rec"].size == 0


def _table(rd, kind, tag):
    with gzip.open(rd / kind / f"{tag}{archive.TABLE_EXT}", "rt", newline="") as f:
        return list(csv.DictReader(f))


def test_beat_association(run):
    """A detected beat keeps its points and its method beat index, a point the method missed stays missing with its
    reason, an undetected beat is a miss of every point (beat_missed), and the reference beat indices are kept."""
    from benchmarks.ecg_fiducial_points import export
    from benchmarks.ecg_fiducial_points.scoring import Rows, score_beat
    archive.begin("ecg-fiducial-points", "fake")
    fs = 500.0
    r = Rows()
    ref = {"qrs_onset": 1000 - 40, "qrs_offset": 1000 + 45, "t_offset": 1000 + 200}
    score_beat(r, "1", 1000, "global", "", ref, {"qrs_onset": 1000 - 38, "qrs_offset": 1000 + 47}, 1000, 1001, fs,
               True, mbeat=4, why={"t_offset": "not_found"})
    score_beat(r, "1", 1400, "global", "", {"qrs_onset": 1400 - 40}, {}, 1400, np.nan, fs, False)
    sid = export.delineation("fake", "ludb", {"bayes": r.arrays()}, fs, annotate=False)
    tag = archive.bench_tag()
    latest = run.parent.parent / "LATEST"
    out = archive.finish(latest, [])
    with gzip.open(latest / "per_record.csv.gz", "rt") as f:
        head = [f.readline() for _ in range(2)]
    assert head == [f"# run_id={run.name}\n", f"# manifest_section_sha256={out['section_sha256']}\n"]
    rows = {(x["ref_beat"], x["fiducial"]): x for x in _table(run, "per_beat", tag)}
    assert all(x["scenario_id"] == sid for x in rows.values())
    a = rows[("1000", "qrs_onset")]
    assert a["method_beat"] == "4" and a["matched"] == "1" and float(a["error_ms"]) == pytest.approx(4.0)
    assert float(a["ref_time_ms"]) == pytest.approx((1000 - 40) * 2.0)
    miss = rows[("1000", "t_offset")]
    assert miss["method_ms"] == "" and miss["error_ms"] == "" and miss["missing_reason"] == "not_found"
    assert miss["matched"] == "0" and miss["method_beat"] == "4"
    gone = rows[("1400", "qrs_onset")]
    assert gone["detected"] == "0" and gone["missing_reason"] == "beat_missed" and gone["method_beat"] == "-1"
    per = _table(run, "per_record", tag)
    q = next(x for x in per if x["fiducial"] == "qrs_onset")
    assert (q["n_ref"], q["n_found"], q["n_matched"]) == ("2", "1", "1")


def test_sealed_run(monkeypatch, tmp_path):
    """A locked test list: the run goes under sealed/, its results folder keeps only sealed_run.json (the manifest
    checksum), the archive keeps the results and the bootstrap index arrays."""
    monkeypatch.setenv(archive.ARCHIVE_ENV, str(tmp_path / "archive"))
    monkeypatch.setenv(archive.MODE_ENV, archive.RECORD)
    monkeypatch.delenv(archive.RUN_ENV, raising=False)
    prot = dict(config.protocol(), test_set="locked")
    monkeypatch.setattr(config, "protocol", lambda: prot)
    archive.reset()
    try:
        rd = archive.start_run(commit="abc1234")
        assert rd.parent == tmp_path / "archive" / archive.SEALED
        archive.begin("ecg-fiducial-points", "fake")
        archive.note_bootstrap(3)
        archive.table("per_record").add(scenario_id="s", record="1", lead="global", method="bayes",
                                        fiducial="QT", n_ref=1)
        folder = tmp_path / "LATEST"
        (folder / "figures").mkdir(parents=True)
        (folder / "figures" / "f.png").write_bytes(b"png")
        (folder / "scores.csv").write_text("method,mae_ms\nbayes,1.0\n")
        (folder / "report.md").write_text("# fake\n")
        out = archive.finish(folder, [])
        assert sorted(p.name for p in folder.iterdir()) == [archive.SEALED_FILE]
        seal = json.loads((folder / archive.SEALED_FILE).read_text())
        assert seal["run_id"] == rd.name and seal["manifest_section_sha256"] == out["section_sha256"]
        assert seal["manifest_sha256"] == archive.sha256_file(rd / "manifest.json")
        assert "$OSET_BENCH_ARCHIVE/sealed/" in seal["archive"] and str(tmp_path) not in json.dumps(seal)
        dst = rd / "results" / "ecg-fiducial-points" / "fake"
        assert (dst / "scores.csv").exists() and (dst / "figures" / "f.png").exists()
        man = archive.manifest(rd)
        assert man["sealed"] and man["test_set"] == "locked"
        idx = np.load(rd / "bootstrap_indices.npz")
        b = prot["bootstrap"]
        assert np.array_equal(idx["n3"], stats.resample_indices(3, b["resamples"], b["seed"]))
        assert man["benchmarks"]["ecg-fiducial-points/fake"]["bootstrap_indices"]["sha256"] == archive.sha256_file(
            rd / "bootstrap_indices.npz")
    finally:
        archive.reset()


def _fake_benchmark(rd, folder, value):
    archive.begin("ecg-fiducial-points", "fake")
    archive.table("per_record").add(scenario_id=archive.bench_tag() + "/x/y", record="1", lead="global",
                                    method="bayes", fiducial="QT", n_ref=value)
    (folder / "figures").mkdir(parents=True, exist_ok=True)
    (folder / "scores.csv").write_text(f"method,v\nbayes,{value}\n")
    (folder / "report.md").write_text("# fake\n")
    return archive.finish(folder, [])


def test_addition_never_overwrites_the_run(monkeypatch, run, tmp_path):
    """An addition (run_all --add NAME) writes its tables, manifest section and results beside the run's own, with
    '+NAME', and the manifest records its commit, times and command; a benchmark completed by another commit is
    refused without --add."""
    monkeypatch.delenv(archive.ADD_ENV, raising=False)
    _fake_benchmark(run, tmp_path / "a" / "LATEST", 1)
    archive.raw_put("s", "db", "m", "1", None, {"v": 1}, {"wall_s": 1.0})
    archive.raw_put("s", "db", "m", "2", None, {"v": 2}, {"wall_s": 1.0})
    raw_own = {p: p.read_bytes() for p in (run / "raw").rglob("*") if p.is_file()}
    own = (run / "per_record" / "ecg-fiducial-points.fake.csv.gz").read_bytes()
    sec = archive.manifest(run)["benchmarks"]["ecg-fiducial-points/fake"]
    ids = archive.method_ids()
    archive.reset()
    monkeypatch.setenv(archive.ADD_ENV, "extra")
    assert archive.section_key("ecg-fiducial-points", "fake") == "ecg-fiducial-points/fake+extra"
    # A method appended to config/methods.json after the run started takes the next free id; the run's ids stay.
    new_cfg = {**{k: v for k, v in ids.items() if k != "bayes"}, "new_method": ids["bayes"]}
    monkeypatch.setattr(archive, "_config_method_ids", lambda: new_cfg)
    monkeypatch.setattr(archive, "method_table", lambda: {ids["bayes"]: {"short": "new_method"}})
    ids2 = archive.method_ids()
    assert all(ids2[k] == v for k, v in ids.items()) and ids2["new_method"] == max(ids.values()) + 1
    assert archive.manifest(run)["methods"][str(ids2["new_method"])]["added_by"] == "extra"
    # The run's raw outputs are never rewritten: an identical one is kept, a different one goes to raw+extra/.
    archive.raw_put("s", "db", "m", "1", None, {"v": 1}, {"wall_s": 9.0})
    archive.raw_put("s", "db", "m", "2", None, {"v": 3}, {"wall_s": 9.0})
    assert {p: p.read_bytes() for p in (run / "raw").rglob("*") if p.is_file()} == raw_own
    assert archive.raw_get("s", "db", "m", "2") == {"v": 3} and archive.raw_get("s", "db", "m", "1") == {"v": 1}
    # An addition scores the run's raw outputs without recomputing them.
    from benchmarks.common import runner
    assert runner.is_cached("s", "db", "m", "1")
    assert runner.cached("s", "db", "m", "1", lambda: 1 / 0) == {"v": 1}
    _fake_benchmark(run, tmp_path / "b" / "LATEST", 2)
    assert (run / "per_record" / "ecg-fiducial-points.fake.csv.gz").read_bytes() == own
    assert (run / "per_record" / "ecg-fiducial-points.fake+extra.csv.gz").exists()
    assert (run / "results" / "ecg-fiducial-points" / "fake+extra" / "scores.csv").read_text().endswith("bayes,2\n")
    assert (run / "results" / "ecg-fiducial-points" / "fake" / "scores.csv").read_text().endswith("bayes,1\n")
    man = archive.manifest(run)
    assert man["benchmarks"]["ecg-fiducial-points/fake"] == sec
    a = man["additions"]["extra"]
    assert a["commit"] and a["end_utc"] and a["benchmarks"][0]["section"] == "ecg-fiducial-points/fake+extra"
    assert a["benchmarks"][0]["command"].startswith("python -m benchmarks.ecg_fiducial_points.fake")
    assert man["benchmarks"]["ecg-fiducial-points/fake+extra"]["addition"] == "extra"
    assert [p[2] for p in archive.replay_plan(run)] == [None, "extra"]
    # The report folder of an addition defaults to the run folder, never the repository.
    from benchmarks.common import report
    d = report.run_dir("ecg-fiducial-points", "fake")
    assert d == run / archive.ADDITIONS / "extra" / "ecg-fiducial-points" / "fake+extra" / "results" / "LATEST"
    monkeypatch.setenv(archive.ADD_ENV, "bad name")
    with pytest.raises(SystemExit):
        archive.addition()
    # Without --add, a completed benchmark of another commit is refused.
    monkeypatch.delenv(archive.ADD_ENV)
    archive.reset()
    archive._update_manifest(run, lambda m: m.__setitem__("commit", "0" * 40))
    with pytest.raises(SystemExit, match="addition"):
        archive.begin("ecg-fiducial-points", "fake")


def test_renamed_applications_in_an_old_archive(monkeypatch, run, tmp_path):
    """A run archived under the old application names (benchmarks.RENAMED: ecg-delineation, ecg-measurements,
    ecg-qrs-detection) replays into the renamed code: the replay plan names the new modules, a section, table and
    per-benchmark tape are found under their old names, and the compact table writes the new scenario ids."""
    import benchmarks
    from benchmarks import current_name, legacy_name
    assert benchmarks.RENAMED == {"ecg-delineation": "ecg-fiducial-points",
                                  "ecg-measurements": "ecg-12lead-measurements",
                                  "ecg-qrs-detection": "ecg-r-peak-detection"}
    for old, new in benchmarks.RENAMED.items():
        u_old, u_new = old.replace("-", "_"), new.replace("-", "_")
        for o, n in ((f"{old}/qtdb", f"{new}/qtdb"), (f"{old}.qtdb/qtdb/validation", f"{new}.qtdb/qtdb/validation"),
                     (f"benchmarks.{u_old}.qtdb", f"benchmarks.{u_new}.qtdb"), (f"{u_old}.qtdb", f"{u_new}.qtdb"),
                     (f"per_beat/{old}.qtdb+extra.csv.gz", f"per_beat/{new}.qtdb+extra.csv.gz")):
            assert current_name(o) == n and legacy_name(n) == o and current_name(n) == n
    # Names that merely contain an old one are left alone.
    for s in ("example_ecg_delineation_12lead", "tutorial_ecg_delineation_lsim", "oset.ecg.delineation", "ecg-st-level"):
        assert current_name(s) == s
    # Record a fake benchmark under the old name (as the code before the renaming did).
    monkeypatch.delenv(archive.ADD_ENV, raising=False)
    archive.begin("ecg-delineation", "fake")
    assert archive.bench_tag() == "ecg-delineation.fake"
    archive.table("per_record").add(scenario_id=archive.bench_tag() + "/x/y", record="1", lead="global",
                                    method="bayes", fiducial="QT", n_ref=3)
    calls = []

    @archive.taped("fake_read", per_benchmark=True)
    def fake_read(x):
        calls.append(x)
        return {"x": x}
    assert fake_read(1) == {"x": 1}
    folder = tmp_path / "old" / "LATEST"
    folder.mkdir(parents=True)
    (folder / "scores.csv").write_text("method,v\nbayes,3\n")
    archive.finish(folder, [])
    man = archive.manifest(run)
    assert "ecg-delineation/fake" in man["benchmarks"]
    assert man["benchmarks"]["ecg-delineation/fake"]["module"] == "benchmarks.ecg_delineation.fake"
    # Replay it with the renamed code.
    archive.reset()
    monkeypatch.setenv(archive.MODE_ENV, archive.REPLAY)
    assert [p[0] for p in archive.replay_plan(run)] == ["ecg_fiducial_points.fake"]
    sec = archive.archived_section(man, "ecg-fiducial-points/fake")
    assert sec is man["benchmarks"]["ecg-delineation/fake"] or sec == man["benchmarks"]["ecg-delineation/fake"]
    archive.begin("ecg-fiducial-points", "fake")
    assert archive.bench_tag() == "ecg-fiducial-points.fake"
    assert fake_read(1) == {"x": 1} and calls == [1]            # from the old tape, not recomputed
    replayed = tmp_path / "new" / "LATEST"
    replayed.mkdir(parents=True)
    archive.finish(replayed, [])
    rows = archive.read_table(replayed / "per_record.csv.gz")
    assert [r["scenario_id"] for r in rows] == ["ecg-fiducial-points.fake/x/y"]
    # run_all reads an old name of --only as the new one.
    from benchmarks import run_all
    assert run_all.parse_only("ecg_delineation.qtdb, ecg_qrs_detection.mitdb,ecg_st_level.edb") == {
        "ecg_fiducial_points.qtdb", "ecg_r_peak_detection.mitdb", "ecg_st_level.edb"}


# ---------------------------------------------------------------------------------------------------------------
# Record, then replay from the archive alone (the databases needed)

#: (module, arguments) of the subset: 3 LUDB records per list (lead by lead and across leads), one per cross-fit fold,
#: 2 QTDB and 2 PTB-XL validation records (against 12SL and Uni-G, the cardiologist-trained fusion among them), one
#: window of every NSTDB record (every SNR), the beats of two MIT-BIH records (100 of DS2, whose rows a locked test list keeps out of the
#: tables, and 101 of DS1)
SUBSET = (("ecg_fiducial_points.ludb_lead", ["--limit", "3", "--methods", "per_beat_median,bayes"]),
          ("ecg_fiducial_points.ludb_across", ["--limit", "3", "--methods", "per_beat_median,bayes"]),
          ("ecg_fiducial_points.ludb_crossfit", ["--limit", "1", "--methods", "per_beat_median,bayes"]),
          ("ecg_fiducial_points.qtdb", ["--limit", "2", "--methods", "per_beat_median,bayes"]),
          ("ecg_fiducial_points.ptbxl_12sl", ["--limit", "2", "--methods", "per_beat_median,bayes,bayes_cardiologists"]),
          ("ecg_fiducial_points.ptbxl_unig", ["--limit", "2", "--methods", "per_beat_median,bayes,bayes_cardiologists"]),
          ("ecg_fiducial_points.nstdb", ["--limit", "1", "--methods", "per_beat_median,bayes"]),
          ("ecg_r_peak_detection.mitdb", ["--limit", "2", "--detectors", "pipeline,likelihood"]))


def _has_data():
    from benchmarks.common import data
    return not data.require("ludb", "qtdb", "ptbxl", "ptbxl_plus", "nstdb", "mitdb")


@pytest.mark.slow
def test_replay_from_archive_alone(tmp_path):
    if not _has_data():
        pytest.skip("the databases of the subset are not under the data root ($OSET_DATA_ROOT)")
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(NEW), *sys.path]))
    env[archive.ARCHIVE_ENV] = str(tmp_path / "archive")
    env.setdefault(archive.CACHE_ENV, str(tmp_path / "cache"))
    env.pop(archive.RUN_ENV, None)
    env.pop(archive.MODE_ENV, None)
    rec, rep = tmp_path / "recorded", tmp_path / "replayed"
    for i, (mod, args) in enumerate(SUBSET):
        r = subprocess.run([sys.executable, "-m", f"benchmarks.{mod}.benchmark", *args, "--workers", "1",
                            "--allow-dirty", "--out", str(rec)], cwd=NEW, env=env, capture_output=True, text=True,
                           timeout=3600, check=False)
        assert r.returncode == 0, r.stderr[-3000:]
        if i == 0:
            env[archive.RUN_ENV] = str(next((tmp_path / "archive").iterdir()))
    rd = Path(env.pop(archive.RUN_ENV))
    env[archive.CACHE_ENV] = str(tmp_path / "no-cache")
    env["OSET_DATA_ROOT"] = str(tmp_path / "no-data")
    r = subprocess.run([sys.executable, "-m", "benchmarks.run_all", "--from-archive", str(rd), "--out", str(rep)],
                       cwd=NEW, env=env, capture_output=True, text=True, timeout=3600, check=False)
    assert r.returncode == 0, r.stderr[-3000:]
    done = 0
    for f in sorted(rec.glob("*/*/results/LATEST/scores.csv")):
        g = rep / f.relative_to(rec)
        assert g.read_bytes() == f.read_bytes(), f"scores differ: {f.relative_to(rec)}"
        assert (g.parent / "report.md").read_bytes() == (f.parent / "report.md").read_bytes(), f"report: {g}"
        assert (f.parent / "per_record.csv.gz").exists(), f"no compact table: {f.parent}"
        assert (g.parent / "per_record.csv.gz").read_bytes() == (f.parent / "per_record.csv.gz").read_bytes()
        done += 1
    assert done == len(SUBSET)
    # The pages of the run, from the archive alone, their build checks passed (run_all fails otherwise).
    assert (rep / "OVERVIEW.md").is_file() and (rep / "ecg-fiducial-points" / "METHODS.md").is_file()
    assert "## 8. The locked test (pre-registered)" in (rep / "ecg-fiducial-points" / "README.md").read_text()
    assert (rep / "ecg-fiducial-points" / "figures" / "forest_human.png").is_file()
    man = archive.manifest(rd)
    assert all(man["benchmarks"][k]["status"] == "done" for k in man["benchmarks"])
    # An addition into the completed run (run_all --add): new methods beside the run's tables, replayed identically.
    own = {p.name: p.read_bytes() for p in (rd / "per_beat").iterdir()}
    env2 = dict(env, OSET_DATA_ROOT=os.environ.get("OSET_DATA_ROOT", ""))
    env2[archive.CACHE_ENV] = os.environ.get(archive.CACHE_ENV) or str(tmp_path / "cache")
    env2.pop(archive.MODE_ENV, None)
    added = tmp_path / "added"
    r = subprocess.run([sys.executable, "-m", "benchmarks.run_all", "--archive-run", str(rd), "--add", "extra",
                        "--only", "ecg_fiducial_points.ludb_lead", "--limit", "3", "--workers", "1", "--allow-dirty",
                        "--out", str(added), "--bench-args", "--methods per_beat_median,average"],
                       cwd=NEW, env=env2, capture_output=True, text=True, timeout=3600, check=False)
    assert r.returncode == 0, r.stderr[-3000:]
    assert all((rd / "per_beat" / n).read_bytes() == b for n, b in own.items())
    assert (rd / "per_beat" / "ecg-fiducial-points.ludb_lead+extra.csv.gz").exists()
    assert "extra" in archive.manifest(rd)["additions"]
    rep2 = tmp_path / "replayed2"
    r = subprocess.run([sys.executable, "-m", "benchmarks.run_all", "--from-archive", str(rd), "--out", str(rep2),
                        "--only", "ecg_fiducial_points.ludb_lead"], cwd=NEW, env=env, capture_output=True, text=True,
                       timeout=3600, check=False)
    assert r.returncode == 0, r.stderr[-3000:]
    for f in ("scores.csv", "report.md"):
        g = "ecg-fiducial-points/ludb_lead+extra/results/LATEST/" + f
        assert (rep2 / g).read_bytes() == (added / g).read_bytes(), g
    # The post-hoc analyses run from the archive alone too (no data root, no cache).
    r = subprocess.run([sys.executable, "-m", "benchmarks.ecg_fiducial_points.archive_analyses", "--run", str(rd)],
                       cwd=NEW, env=env, capture_output=True, text=True, timeout=3600, check=False)
    assert r.returncode == 0, r.stderr[-3000:]
    an = rd / "analyses"
    cal = archive.read_table(an / "calibrated.csv.gz")
    assert {c["scenario_id"].split("/")[-1] for c in cal} >= {"across_crossfit", "12sl", "unig"}
    assert any(c.get("cal_vs_bayes_cardiologists_crossfit_d_rms_low") for c in cal)
    assert not [k for c in cal for k in c if "adj" in k]      # unadjusted intervals only
    assert any(c.get("cal_vs_bayes_cardiologists_d_rms") for c in cal)
    assert archive.read_table(an / "spread.csv.gz") and archive.read_table(an / "best_vs_second.csv.gz")
    assert "Best against second" in (an / "report.md").read_text()
    # The per-scenario reference rows (config/protocol.json reference_method_by_scenario): 12SL against the 12SL
    # fusion, which the subset scores; Uni-G without the Uni-G fusion falls back to reference_method, said so; the
    # patient-clustered table takes the suite's rows.
    sc = {}
    for b in ("ptbxl_12sl", "ptbxl_unig"):
        with open(rec / "ecg-fiducial-points" / b / "results" / "LATEST" / "scores.csv", newline="") as f:
            sc[b] = {r["reference_row"] for r in csv.DictReader(f) if r.get("reference_row")}
    default = config.protocol()["reference_method"]
    assert sc == {"ptbxl_12sl": {"bayes"}, "ptbxl_unig": {default}}
    assert "is not in this run" in (rec / "ecg-fiducial-points" / "ptbxl_unig" / "results" / "LATEST"
                                    / "report.md").read_text()
    with open(an / "patient_bootstrap.csv", newline="") as f:
        pb = list(csv.DictReader(f))
    assert {r["reference_row"] for r in pb if "ptbxl_12sl" in r["scenario_id"]} == {"bayes"}
    assert {r["reference_row"] for r in pb if "ptbxl_unig" in r["scenario_id"]} == {default}
    assert not (tmp_path / "no-data").exists() and not (tmp_path / "no-cache").exists()


def test_archive_analyses_known_answers():
    """The repeated-measures limits of agreement (Bland and Altman 2007) and the cross-fitted offsets: two records of
    constant errors 1 and 3 have no within-record spread, a between-record variance of 2 and wider limits than the
    naive ones; each record is corrected with the offset of the other fold."""
    from benchmarks.ecg_fiducial_points import archive_analyses as A
    d = A.rm_loa([1.0, 1.0, 3.0, 3.0], ["a", "a", "b", "b"], 200, 0)
    assert np.isclose(d["mean"], 2.0) and np.isclose(d["within_sd"], 0.0) and np.isclose(d["sigma_w"], 0.0)
    assert np.isclose(d["sigma_b"], np.sqrt(2.0)) and np.isclose(d["sd_rm"], np.sqrt(2.0))
    assert np.isclose(d["between_sd"], np.sqrt(2.0))
    assert np.isclose(d["loa_hi"], 2.0 + stats.LOA_Z * np.sqrt(2.0))
    assert d["loa_naive_hi"] < d["loa_hi"]                      # beats treated as independent: too narrow
    # One error per record: the usual limits (the within-record part undefined).
    one = A.rm_loa([1.0, 2.0, 4.0], ["a", "b", "c"], 200, 0)
    assert np.isclose(one["sd_rm"], np.std([1.0, 2.0, 4.0], ddof=1)) and not np.isfinite(one["sigma_w"])
    errs = {("a", 0, "global", "QT"): ("a", 1.0), ("b", 0, "global", "QT"): ("b", 3.0)}
    cal, _used, offs = A.calibrate(errs, {"a": 1, "b": 2})
    assert offs == {1: 3.0, 2: 1.0}
    assert cal[("a", 0, "global", "QT")] == ("a", -2.0) and cal[("b", 0, "global", "QT")] == ("b", 2.0)
    # Patient-grouped folds: the records of one patient share a fold.
    f = A.folds_patient(["1", "2", "3"], {"1": {"patient_id": "p"}, "2": {"patient_id": "p"}, "3": {}})
    assert f["1"] == f["2"]


def _ptbxl_run(rd, n_pat=12, per=3):
    """A run folder of one PTB-XL 12SL scenario (manifest, scenarios.csv, records.csv, per_beat table): n_pat patients
    of `per` records each, the records of a patient sharing its offset; two methods (the reference row and one
    other) and two intervals."""
    rd.mkdir(parents=True)
    sid = "ecg-fiducial-points.ptbxl_12sl/ptbxl/12sl"
    (rd / "manifest.json").write_text(json.dumps({"run_id": rd.name, "sealed": rd.parent.name == archive.SEALED,
                                                  "test_set": "validation_disclosed", "benchmarks": {}}))
    with open(rd / "scenarios.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["scenario_id", "benchmark", "database", "condition", "reference", "params_json"])
        w.writerow([sid, "ecg-fiducial-points/ptbxl_12sl", "ptbxl", "12sl", "GE 12SL (PTB-XL+)",
                    json.dumps({"list": "validation", "split": "ptbxl_patient_v2"})])
    rng = np.random.default_rng(1)
    recs = [(f"x{p:02d}{j}", f"{900 + p}") for p in range(n_pat) for j in range(per)]
    with open(rd / "records.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["database", "record", "lists", "patient_id"])
        for r, pid in recs:
            w.writerow(["ptbxl", r, "ptbxl_patient_v2/validation", pid])
    ref = config.protocol()["reference_method"]
    off = {pid: rng.normal(0.0, 8.0) for _, pid in recs}
    (rd / "per_beat").mkdir()
    with gzip.open(rd / "per_beat" / f"ecg-fiducial-points.ptbxl_12sl{archive.TABLE_EXT}", "wt", newline="") as f:
        w = csv.writer(f)
        w.writerow(["scenario_id", "record", "lead", "ref_beat", "method", "fiducial", "error_ms", "matched"])
        for r, pid in recs:
            for p in ("QT", "QRSdur"):
                e = off[pid] + rng.normal(0.0, 1.0)
                w.writerow([sid, r, "global", 0, ref, p, f"{e:.6f}", 1])
                w.writerow([sid, r, "global", 0, "bayes", p, f"{0.5 * e + rng.normal(0.0, 1.0):.6f}", 1])
    return sid, ref, {r: pid for r, pid in recs}


def test_patient_bootstrap_archive_round_trip(tmp_path):
    """archive_analyses writes patient_bootstrap.csv from a run folder alone (the unit stated in every row; the
    patients counted; the intervals those of stats with the patients as clusters; the paired ΔRMS against the
    reference row with its unadjusted 95 % interval and the count of comparisons), the pages read it back unchanged, and a sealed run also stores the patient
    resample index arrays (the draws of stats.resample_indices) and refuses an output folder outside the run."""
    from benchmarks.common import pagedata as D
    from benchmarks.ecg_fiducial_points import archive_analyses as A
    rd = tmp_path / "archive" / "20260101T000000Z_pboot"
    sid, ref, pat = _ptbxl_run(rd)
    A.main(["--run", str(rd)])
    out = rd / "analyses" / A.PATIENT_TABLE
    with open(out, newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 4 and {r["unit"] for r in rows} == {"patient"}
    assert {(r["method"], r["fiducial"]) for r in rows} == {(m, p) for m in (ref, "bayes") for p in ("QT", "QRSdur")}
    assert all(int(r["patients"]) == 12 and int(r["records"]) == 36 for r in rows)
    # no scores.csv in this run: the pre-registered row of ptbxl_12sl (config/protocol.json), the 12SL fusion
    assert {r["reference_row"] for r in rows} == {"bayes"}
    other = next(r for r in rows if r["method"] == ref and r["fiducial"] == "QT")
    assert int(other["vs_ref_common_patients"]) == 12 and int(other["comparisons"]) == 1
    assert other["vs_ref_d_rms_low"] != "" and float(other["vs_ref_d_rms"]) > 0
    assert float(other["vs_ref_d_rms_low"]) <= float(other["vs_ref_d_rms"]) <= float(other["vs_ref_d_rms_high"])
    nb, seed = config.protocol()["bootstrap"]["resamples"], config.protocol()["bootstrap"]["seed"]
    errs = A.load_errors(rd, "ptbxl_12sl", {sid})[sid][ref]
    qt = [v for k, v in errs.items() if k[3] == "QT"]
    c = stats.boot_error_ci([v[1] for v in qt], [v[0] for v in qt], nb, seed, clusters=pat)
    assert np.isclose(float(other["mean_low"]), c["mean"][0]) and np.isclose(float(other["sd_high"]), c["sd"][1])
    assert "## Patient-clustered bootstrap (PTB-XL)" in (rd / "analyses" / "report.md").read_text()
    D.bind(rd)
    back = {(r["method"], r["fiducial"]): r for r in D.analyses_table("patient_bootstrap")}
    assert np.isclose(back[(ref, "QT")]["mean_low"], float(other["mean_low"]))
    assert back[(ref, "QT")]["unit"] == "patient" and back[(ref, "QT")]["reference_row"] == "bayes"
    # With the suite's scores.csv, its reference_row is the patient table's too (here: reference_method).
    sc = rd / "results" / "ecg-fiducial-points" / "ptbxl_12sl"
    sc.mkdir(parents=True)
    with open(sc / "scores.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["part", "method", "point", "reference_row"])
        for m in (ref, "bayes"):
            for p in ("QT", "QRSdur"):
                w.writerow(["validation", m, p, ref])
    A.main(["--run", str(rd)])
    with open(out, newline="") as f:
        assert {r["reference_row"] for r in csv.DictReader(f)} == {ref}
    # A sealed run: the patient resample indices beside the table; its analyses stay inside its folder.
    sd = tmp_path / "archive" / archive.SEALED / "20260101T000000Z_pboot"
    _ptbxl_run(sd)
    with pytest.raises(SystemExit):
        A.main(["--run", str(sd), "--out", str(tmp_path / "outside")])
    A.main(["--run", str(sd)])
    z = np.load(sd / "analyses" / A.PATIENT_INDICES)
    assert np.array_equal(z["n12"], stats.resample_indices(12, nb, seed))
    assert "patient_bootstrap_indices.npz" in (sd / "analyses" / "report.md").read_text()


def test_pages_read_legacy_names_and_additions(tmp_path):
    """The pages read a run filed under the old application names and add its additions' methods; an addition's
    rerun of a method of the run leaves the run's own row, which takes the addition's paired comparison with a new
    method when it holds none (the run's reference row)."""
    from benchmarks.common import pagedata as D
    rd = tmp_path / "run"
    (rd / "per_beat").mkdir(parents=True)
    old = rd / "results" / "ecg-delineation" / "ptbxl_12sl"
    add = rd / "results" / "ecg-fiducial-points" / "ptbxl_12sl+extra"
    for d, rows in ((old, [("per_beat_median", "1.0", "", ""), ("bayes", "2.0", "-0.5", "per_beat_median")]),
                    (add, [("per_beat_median", "9.0", "+2.3", "bayes_unig"), ("bayes_unig", "3.0", "", "bayes_unig")])):
        d.mkdir(parents=True)
        with open(d / "scores.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["part", "method", "point", "err_rms", "d_rms_vs_default", "reference_row"])
            w.writerows([("validation", m, "QT", v, dr, ref) for m, v, dr, ref in rows])
    for tag, rows in (("ecg-delineation.ptbxl_12sl", [("per_beat_median", "1")]),
                      ("ecg-fiducial-points.ptbxl_12sl+extra", [("per_beat_median", "9"), ("bayes_unig", "3")])):
        with gzip.open(rd / "per_beat" / f"{tag}.csv.gz", "wt", newline="") as f:
            w = csv.writer(f)
            w.writerow(["scenario_id", "method", "error_ms"])
            w.writerows([(f"{tag.replace('.', '/', 0)}/ptbxl/12sl", m, v) for m, v in rows])
    (rd / "manifest.json").write_text(json.dumps({"additions": {"extra": {"benchmarks": [
        {"section": "ecg-fiducial-points/ptbxl_12sl+extra"}]}}}))
    D.bind(rd)
    got = {r["method"]: (r["err_rms"], r["d_rms_vs_default"], r["reference_row"])
           for r in D.read("ecg-fiducial-points", "ptbxl_12sl")}
    # the run's reference row keeps its values and takes the addition's paired comparison with the new method
    assert got == {"per_beat_median": ("1.0", "+2.3", "bayes_unig"), "bayes": ("2.0", "-0.5", "per_beat_median"),
                   "bayes_unig": ("3.0", "", "bayes_unig")}
    got = {r["method"]: (r["error_ms"], r["scenario_id"])
           for r in D.table("per_beat", "ecg-fiducial-points", "ptbxl_12sl")}
    sid = "ecg-fiducial-points.ptbxl_12sl/ptbxl/12sl"   # the run's own scenario id, under the current name
    assert got == {"per_beat_median": ("1", sid), "bayes_unig": ("3", sid)}
    # the R-peak tables name the method `detector`
    from benchmarks.common.pagedata import _merge_additions
    rows = _merge_additions([{"detector": "pipeline", "se": "0.99"}],
                            [[{"detector": "pipeline", "se": "0.5"}, {"detector": "neurokit_peaks_neurokit", "se": "0.98"}]])
    assert [(r["detector"], r["se"]) for r in rows] == [("pipeline", "0.99"), ("neurokit_peaks_neurokit", "0.98")]


def test_from_run_benchmarks_are_not_replayed(monkeypatch):
    """At the end of ``run_all --from-archive`` the benchmarks computed from the run's tables (report.FROM_RUN) run
    outside the replay: they are computed now, so their run record is this checkout's and the run holds no tape of
    it (in replay mode metadata.oset_commit raised ArchiveMissing and the leaderboards were never written). The
    mode is "off" inside the block and the replay's mode again after it."""
    monkeypatch.setenv(archive.MODE_ENV, archive.REPLAY)
    with archive.outside_replay():
        assert archive.mode() == archive.OFF
    assert archive.mode() == archive.REPLAY
    monkeypatch.delenv(archive.MODE_ENV)
    with archive.outside_replay():
        assert archive.mode() == archive.OFF
    assert archive.mode() == archive.RECORD
