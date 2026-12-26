"""Tests of the sensitivity analysis of the per-beat median (benchmarks/ecg-fiducial-points/per_beat_merge): the merge
rules, the records it may read, and the agreement of its report and leaderboard section with its stored scores.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys
from pathlib import Path

import numpy as np
import pytest

NEW = Path(__file__).resolve().parents[2]
if not (NEW / "benchmarks" / "run_all.py").is_file():
    pytest.skip("benchmarks/ is not in this tree", allow_module_level=True)
sys.path.insert(0, str(NEW))

from benchmarks.common import config, pagedata, pages, report  # noqa: E402
from benchmarks.ecg_fiducial_points.per_beat_merge import benchmark as B  # noqa: E402

NAMES = ["p_onset", "p_peak", "p_offset", "qrs_onset", "qrs_offset", "t_onset", "t_peak", "t_offset"]
AVERAGE = dict(zip(NAMES, (10, 20, 30, 50, 90, 150, 200, 250)))


@pytest.mark.parametrize("n, removed", [(1, 0), (4, 0), (5, 1), (9, 1), (10, 2), (14, 2), (15, 3)])
def test_trimmed_mean_removes_floor_of_a_fifth_per_tail(n, removed):
    v = np.random.default_rng(n).permutation(np.arange(n) ** 2.0)
    want = np.sort(v)[removed:n - removed].mean()
    assert B.trimmed_mean(v) == pytest.approx(want, rel=1e-14)


def test_merges_differ_by_the_statistic_only():
    pts = np.tile([AVERAGE[k] for k in NAMES], (5, 1)).astype(float)
    pts[:, 7] = [240, 250, 251, 252, 300]
    got = {m: B.merge(AVERAGE, pts, NAMES, 0, f)["t_offset"] for m, f in B.STATISTICS.items()}
    assert got == {"median": 251, "mean": 259, "trimmed_mean": 251}
    pts[:, 7] = [240, 250, 251, 258, 300]
    assert B.merge(AVERAGE, pts, NAMES, 0, B.trimmed_mean)["t_offset"] == 253


@pytest.mark.parametrize("name", B.MERGES)
def test_majority_and_order_rules_hold_for_every_merge(name):
    f = B.STATISTICS[name]
    pts = np.tile([AVERAGE[k] + 4 for k in NAMES], (4, 1)).astype(float)
    pts[:2, 0] = np.nan                                 # P onset missing in 2 of 4 beats: exactly half have the wave
    assert B.merge(AVERAGE, pts, NAMES, 0, f)["p_onset"] == 14
    out = B.merge(AVERAGE, pts, NAMES, 1, f)            # a failed beat counts: 2 of 5
    assert [out[k] for k in NAMES[:3]] == [10, 20, 30] and out["qrs_onset"] == 54
    pts[:, 5:] -= 100                                   # a T wave before the QRS end: the average beat's wave stands
    out = B.merge(AVERAGE, pts, NAMES, 0, f)
    assert [out[k] for k in NAMES[5:]] == [150, 200, 250]
    assert B.merge(AVERAGE, np.empty((0, len(NAMES))), NAMES, 0, f) == AVERAGE
    no_p = {k: v for k, v in AVERAGE.items() if not k.startswith("p_")}
    assert not any(k.startswith("p_") for k in B.merge(no_p, pts, NAMES, 0, f))


def test_ptbxl_test_list_is_never_read():
    lists = config.split(config.ptbxl_split_name())["lists"]
    used = set(B.every_record("ptbxl"))
    assert len(used) == 1420 and not used & {str(r) for r in lists["test"]}


def _stored():
    rows, meta = B.read_results()
    return rows, meta


def test_report_is_that_of_the_stored_scores():
    rows, meta = _stored()
    folder = report.results_dir(B.APP, B.BENCH) / report.LATEST
    assert (folder / "report.md").read_text(encoding="utf-8") == B.report_md(rows, meta)
    assert meta["records"] == meta["verified_records"] == {"qtdb": 53, "ludb": 200, "ptbxl": 1420}
    assert meta["settings"] == {"cluster_exclude_incomplete": False} and B.SETTING_TEXT in B.report_md(rows, meta)


@pytest.mark.parametrize("bench", [s for s, _, _ in B.SUMMARY])
def test_the_median_has_the_scores_of_the_stored_report(bench):
    rows, _ = _stored()
    keys = ("robust_bias", "robust_sd", "mean", "sd", "rms", "n", "records")
    mine = [{**r, **{k: float(r[k]) for k in keys}} for r in rows if r["part"] == "scores" and r["scope"] == bench]
    assert B.check_median(mine, bench) >= 28


def test_leaderboard_section_states_the_setting_and_one_run(monkeypatch):
    rows, meta = _stored()
    d = NEW / "benchmarks" / B.APP
    monkeypatch.setattr(pagedata, "run_dir", lambda: Path(meta["run_id"]))
    text = pages.merge_sensitivity(d)
    assert B.SETTING_TEXT in text and B.summary_md(rows) in text and not pages.table_errors(text)
    monkeypatch.setattr(pagedata, "run_dir", lambda: Path("another_run"))
    with pytest.raises(pagedata.NotAvailable):
        pages.merge_sensitivity(d)
