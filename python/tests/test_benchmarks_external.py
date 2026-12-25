"""Tests of the external comparison delineators of the benchmarks (benchmarks/common/external, not part of oset).

The beat assignment, the mapping of NeuroKit2's keys, the multilead rule and the raw-output layout are tested on
synthetic marks everywhere. NeuroKit2 itself is run on a 12-lead sample ECG (datasets/sample-data/ecg_0006, PTB-XL,
500 Hz) only when neurokit2 is installed (a benchmark-only package); the original ecg-kit wavedet (MATLAB) only when
ECGKIT_ROOT names an ecg-kit 1.0 release and MATLAB is found, where it must agree with OSET's reimplementation in
faithful mode.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

NEW = Path(__file__).resolve().parents[2]
if not (NEW / "benchmarks" / "common" / "external" / "__init__.py").exists():   # e.g. an sdist
    pytest.skip("benchmarks/ is not in this tree", allow_module_level=True)
if str(NEW) not in sys.path:
    sys.path.insert(0, str(NEW))

from benchmarks.common.external import ecgkit, marks, neurokit
from benchmarks.common.external.marks import Unavailable

SAMPLE = NEW / "datasets" / "sample-data" / "ecg_0006.mat"
HAS_NK = importlib.util.find_spec("neurokit2") is not None


def sample_ecg():
    """(x in uV, leads x samples; fs; lead names) of ecg_0006 (int16 ADC samples, 1000 per mV, zero 0)."""
    from scipy.io import loadmat
    m = loadmat(SAMPLE)
    x = (m["data"].astype(float) - m["adc_zero"].T) / m["adc_gain"].T * 1000.0
    return x, float(m["fs"].ravel()[0]), str(m["channel_names"][0]).split(",")


@pytest.fixture(scope="module")
def sample_r():
    """The sample's R peaks (ecg_delineate_12lead's, fiducial_source 'average')."""
    from oset.ecg.delineation import ecg_delineate_12lead
    x, fs, names = sample_ecg()
    return np.asarray(ecg_delineate_12lead(x, fs, names, fiducial_source="average")["r_peaks"], int)


def test_assign_by_side_of_r():
    r = [100, 300, 500]
    # P points go to the next R peak, T points to the previous one, QRS points to the nearest one
    best, c = neurokit.assign([80, 280, 480], r, "before")
    assert {j: v for j, (v, _) in best.items()} == {0: 80, 1: 280, 2: 480} and c == 0
    best, _ = neurokit.assign([150, 350, 550], r, "after")
    assert {j: v for j, (v, _) in best.items()} == {0: 150, 1: 350, 2: 550}
    best, _ = neurokit.assign([95, 310, 498], r, "nearest")
    assert {j: v for j, (v, _) in best.items()} == {0: 95, 1: 310, 2: 498}
    # a P point after the last R peak and a T point before the first are dropped; NaN and None skipped
    assert neurokit.assign([520, np.nan, None], r, "before")[0] == {}
    assert neurokit.assign([50], r, "after")[0] == {}
    # two marks on one beat: the nearer to its R peak is kept, one conflict counted
    best, c = neurokit.assign([150, 120], r, "after")
    assert best[0][0] == 120 and c == 1


def test_map_waves_realigns_shifted_lists():
    r = [100, 300, 500, 700]
    # cwt-like: n - 1 P peaks, the i-th before R peak i + 1; T peaks with one value dropped (ecg_delineate drops
    # values <= 0, which shifts the rest); "peak" gives no QRS onset or end
    waves = {"ECG_P_Peaks": [270, 470, 670], "ECG_T_Peaks": [160, 560, 760], "ECG_Q_Peaks": [90, 290, 490, 690],
             "ECG_P_Onsets": [255, np.nan, 655]}
    pts, c = neurokit.map_waves(waves, r)
    assert c == 0
    assert pts["p_peak"] == [None, 270, 470, 670]
    assert pts["t_peak"] == [160, None, 560, 760]
    assert pts["q_peak"] == [90, 290, 490, 690]
    assert pts["p_onset"] == [None, 255, None, 655]
    assert pts["qrs_onset"] == [None] * 4 and pts["qrs_offset"] == [None] * 4
    assert set(pts) == set(neurokit.POINTS)


def test_mapping_of_keys():
    k = neurokit.KEYS
    assert k["ECG_R_Onsets"][0] == "qrs_onset" and k["ECG_R_Offsets"][0] == "qrs_offset"
    assert k["ECG_P_Onsets"][0] == "p_onset" and k["ECG_P_Offsets"][0] == "p_offset"
    assert k["ECG_T_Offsets"][0] == "t_offset" and k["ECG_T_Peaks"][0] == "t_peak"
    assert set(marks.FIDS) <= set(neurokit.POINTS)


def test_median_over_leads():
    leads = [{"p_peak": [10, None, 30]}, {"p_peak": [12, None, None]}, None, {"p_peak": [17, None, 33]}]
    out = marks.median_over_leads(leads, 3, ("p_peak",))
    assert out["p_peak"] == [12, None, 32]


def test_raw_output_layout_matches_the_benchmarks():
    r = [100, 400, 700]
    lead = {k: [None] * 3 for k in marks.FIDS}
    for j, rr in enumerate(r):
        lead["qrs_onset"][j], lead["qrs_offset"][j], lead["t_peak"][j] = rr - 20, rr + 40, rr + 150
        lead["t_offset"][j] = rr + 200
    m = {"r": r, "leads": [lead, None], "multilead": None}
    out = marks.raw_output(m, "db", "rec", "neurokit_dwt", 500.0, ["ii", "v1"], 1000, [0, 1000], None, [0.1],
                           protocol={"window_s": 10.0, "window_overlap_s": 1.0})
    assert set(out) >= {"db", "rec", "method", "fs", "names", "n", "span", "windows", "seconds"}
    w = out["windows"][0]
    assert set(w) >= {"start", "core", "r", "beats", "dominant", "global", "lead_points", "avg_center"}
    assert out["names"] == ["II", "V1"] and w["r"] == r and w["dominant"] == [True] * 3
    assert w["beats"][1]["qrs_onset"] == 380 and w["beats"][1]["p_onset"] is None
    # template points: R at avg_center, the medians of (point - R)
    assert w["global"]["qrs_onset"] == w["avg_center"] - 20 and w["global"]["t_offset"] == w["avg_center"] + 200
    assert set(w["lead_points"]) == {"II"} and w["beat_leads"][2]["II"]["qrs_offset"] == 740
    try:
        from benchmarks.delineation.raw import FIDS
        assert tuple(FIDS) == marks.FIDS
    except ImportError:         # the delineation package renamed: the points are checked by the layout above
        pass


def test_ecgkit_unavailable_without_root(monkeypatch):
    monkeypatch.delenv("ECGKIT_ROOT", raising=False)
    with pytest.raises(Unavailable, match="ECGKIT_ROOT"):
        ecgkit.root()
    ok, why = ecgkit.available()
    assert not ok and "ECGKIT_ROOT" in why


def test_neurokit_missing_is_named(monkeypatch):
    monkeypatch.setitem(sys.modules, "neurokit2", None)       # import neurokit2 -> ImportError
    with pytest.raises(Unavailable, match="neurokit2"):
        neurokit.nk()


@pytest.mark.skipif(not HAS_NK, reason="neurokit2 is not installed (benchmark-only package)")
@pytest.mark.parametrize("method", neurokit.METHODS)
def test_neurokit_on_sample(method, sample_r):
    x, fs, _ = sample_ecg()
    r = sample_r
    m = neurokit.run(x, fs, r, method)
    assert len(m["leads"]) == x.shape[0] and all(e is None for e in m["errors"])
    assert m["version"] == neurokit.TESTED_VERSION
    n = len(r)
    for ld in m["leads"]:
        assert all(len(ld[p]) == n for p in neurokit.POINTS)
        # every mark on its own beat: P before its R peak, T after it, within the RR intervals
        for j, rr in enumerate(r):
            for p in ("p_onset", "p_peak", "p_offset"):
                v = ld[p][j]
                assert v is None or (v < rr and (j == 0 or v > r[j - 1]))
            for p in ("t_onset", "t_peak", "t_offset"):
                v = ld[p][j]
                assert v is None or (v >= rr and (j == n - 1 or v < r[j + 1]))
    # plausible counts: T peaks in most lead-beats; QRS bounds only for dwt and cwt
    tp = np.mean([v is not None for ld in m["leads"] for v in ld["t_peak"]])
    assert tp > 0.5
    qon = np.mean([v is not None for ld in m["leads"] for v in ld["qrs_onset"]])
    assert (qon == 0) if method == "peak" else (qon > 0.3)
    # the multilead points are the medians over the leads
    j = int(np.argmax([sum(ld["t_peak"][i] is not None for ld in m["leads"]) for i in range(n)]))
    v = [ld["t_peak"][j] for ld in m["leads"] if ld["t_peak"][j] is not None]
    assert m["multilead"]["t_peak"][j] == round(float(np.median(v)))


@pytest.mark.skipif(not HAS_NK, reason="neurokit2 is not installed (benchmark-only package)")
def test_neurokit_cwt_edge_beat(sample_r):
    """An R peak within 0.1 s of the start makes cwt fail on the whole lead; it is not passed (EDGE_S)."""
    x, fs, _ = sample_ecg()
    r = np.r_[10, sample_r[sample_r > 0.3 * fs]]
    m = neurokit.run(x[:2], fs, r, "cwt")
    assert all(e is None for e in m["errors"])
    assert all(ld[p][0] is None for ld in m["leads"] for p in neurokit.POINTS)


DITHER_UV = 1e-3                # uV: far below the sample's 1 uV quantisation step (module text of the test below)
WAVEDET_FIELDS = ("Pon", "P", "Poff", "QRSon", "R", "QRSoff", "Ton", "T", "Toff")


def _agreement(m, o):
    """(identical, compared) marks of ecg-kit's output `m` and OSET's `o`, per lead and multilead (NaN = NaN)."""
    same = tot = 0
    pairs = [(ld[marks.POINT_OF[f]], o["per_lead"][i][f]) for i, ld in enumerate(m["leads"]) for f in WAVEDET_FIELDS]
    pairs += [(m["multilead"][marks.POINT_OF[f]], o[f]) for f in WAVEDET_FIELDS if f not in ("R", "Ton")]
    for a, b in pairs:
        a = np.asarray([np.nan if v is None else v for v in a], float)
        b = np.asarray(b, float)
        same += int(np.sum((a == b) | (np.isnan(a) & np.isnan(b))))
        tot += a.size
    return same, tot


@pytest.mark.skipif(not ecgkit.available()[0], reason="ecg-kit (ECGKIT_ROOT) or MATLAB not available")
def test_ecgkit_matches_oset_faithful(sample_r, tmp_path):
    """ecg-kit 1.0 wavedet (MATLAB) and OSET's reimplementation in faithful mode give the same marks.

    The sample is quantised to 1 uV: on an exactly flat stretch the wavelet transform is 0 +/- 1e-15 and a decision
    taken there (a zero crossing, a threshold tie) depends on the rounding of MATLAB's and numpy's filters, so a few
    marks may differ (ecg-kit's own marks change there when the signal is only rescaled). A dither of 1e-3 uV breaks
    the flat stretches; then every mark must be identical."""
    from oset.ecg.delineation.ecg_delineate_wavedet import ecg_delineate_wavedet
    x, fs, names = sample_ecg()
    xd = x + np.random.default_rng(0).normal(0.0, DITHER_UV, x.shape)
    r = sample_r
    jobs = [{"id": k, "x": v, "fs": fs, "r": r, "names": names, "digest": None} for k, v in (("raw", x), ("dith", xd))]
    res = ecgkit.run(jobs, use_cache=False, cache_dir=tmp_path)
    for k, v in (("raw", x), ("dith", xd)):
        m = res[k]
        assert m["error"] is None and m["multilead_mode"] == "SLR"
        same, tot = _agreement(m, ecg_delineate_wavedet(v, fs, r, params={"faithful": True}))
        if k == "dith":
            assert same == tot
        else:
            assert same >= 0.97 * tot


def test_missing_dependency_skips_the_method(monkeypatch, capsys):
    """A benchmark skips an external method whose program or package is missing, with a stated message (kept for
    the report), and keeps every OSET method: no failure."""
    import argparse

    from benchmarks.ecg_fiducial_points import framework
    from benchmarks.ecg_fiducial_points import methods as M
    monkeypatch.delenv("ECGKIT_ROOT", raising=False)
    monkeypatch.setitem(sys.modules, "neurokit2", None)
    got = framework.select_methods(argparse.Namespace(methods="all"))
    assert got == M.selected("oset")
    assert set(framework.SKIPPED) == set(M.EXTERNAL)
    assert "ECGKIT_ROOT" in framework.SKIPPED["ecgkit_wavedet"] and "neurokit2" in framework.SKIPPED["neurokit_dwt"]
    assert "skipped" in capsys.readouterr().err
    note = framework.skipped_note()
    assert "Skipped here" in note and all(M.label(m) in note for m in M.EXTERNAL)
    # a benchmark may limit the external methods it scores
    framework.select_methods(argparse.Namespace(methods="all"), allowed_external=("ecgkit_wavedet",))
    assert set(framework.SKIPPED) == {"ecgkit_wavedet"}
    framework.SKIPPED.clear()


def test_external_entry_points():
    """The entry points of the external methods for every delineation benchmark exist with the signature
    fn(item, method, *extra), and the noise-stress-test items map to their databases."""
    import inspect

    from benchmarks.common.external import records
    for fn in (records.ludb_record, records.qtdb_record, records.whole_record, records.ptbxl_record,
               records.nstdb_record, records.qtdb_wavedet):
        assert list(inspect.signature(fn).parameters)[:2] in (["rec", "method"], ["eid", "method"])
    assert records.nstdb_db("118e06") == "nstdb" and records.nstdb_db("118") == "mitdb"
    # prefetch is a no-op for NeuroKit2 (it needs no MATLAB)
    assert records.prefetch("ludb", ["1"], "neurokit_dwt") is None
    assert records.prefetch_nstdb(["118"], "neurokit_dwt", [0]) is None
