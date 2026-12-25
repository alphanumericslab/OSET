"""ecg_delineate_12lead, ecg_delineate_per_beat_median and ecg_delineate_fusion_bayes (from ecg-diagnosis, 2026).

ecg_delineate_12lead is compared, exactly, with the outputs of the original ecg-diagnosis code
(ecg_diagnosis.delineate.core.build_context) stored in tests/reference/ecg_diagnosis_data/ecg_delineate_12lead/
(see PROVENANCE.txt there) for the sample records ecg_0006 and ecg_0007 (10 s), ecg_0006 with added pace spikes and
a synthetic 12-lead ECG at a non-integer fs, ecg_0006 and the synthetic ECG with bayes_reference="cardiologists",
ecg_0006 with other options (LSIM, a median baseline, extremes, the lead T end) and ecg_0006's lead II alone. The points, R peaks and beat groups are compared exactly; the average
beats within 1e-6 uV (the filters' rounding differs by about 1e-10 uV between NumPy/SciPy versions).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import json
import sys
import warnings
from importlib.resources import files

import numpy as np
import pytest
import stored_reference
from _ecg_12lead_inputs import LEADS, LSIM_SEED, SYNTH_GAINS, SYNTH_WAVES, add_pace_spikes, inputs

import oset._compat as compat
from oset.ecg.delineation import (
    ecg_delineate_12lead,
    ecg_delineate_avg_beat,
    ecg_delineate_fusion_bayes,
    ecg_delineate_fusion_bayes_fit,
    ecg_delineate_per_beat_median,
)
from oset.ecg.delineation.ecg_delineate_12lead import ParamError
from oset.ecg.delineation.ecg_delineate_fusion_bayes import _load_calibration

REF = stored_reference.REF_DATA.parent / "ecg_diagnosis_data" / "ecg_delineate_12lead"
CASES = sorted(p.stem for p in REF.glob("*.mat"))
KEYS = ("r_peaks", "beat_labels", "avg_center", "avg_beats_used", "global_points", "own_points", "lead_points",
        "beat_points")         # compared exactly
AVG_RTOL = 1e-9     # unitless: relative tolerance of the average beats (rounding of NumPy/SciPy versions)
AVG_ATOL = 1e-6     # uV: absolute tolerance of the average beats
WEIGHT_SUM_TOL = 1e-9   # unitless: the fusion weights sum to 1
FIELDS = ("Pon", "P", "Poff", "QRSon", "R", "QRSoff", "Ton", "T", "Toff")


def _run(case, ref):
    name = next(n for n in ("ecg_0006", "ecg_0007_10s", "synthetic") if case.startswith(n))
    x, fs = inputs(name)
    if case == "ecg_0006_paced":
        x = add_pace_spikes(x, fs, ref["paced_r_peaks"])
    leads = LEADS
    if case.endswith("_lead_ii"):      # one lead: a component of the fusion fails on it
        x, leads = x[[LEADS.index("II")]], ("II",)
    compat.rng(LSIM_SEED)              # LSIM draws from OSET's random stream: the generator's start
    np.random.seed(LSIM_SEED)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ecg_delineate_12lead(x, fs, leads, **ref["params"])


@pytest.fixture(scope="module")
def runs():
    out = {}
    for case in CASES:
        ref = stored_reference.load(REF / f"{case}.mat")
        out[case] = (ref, _run(case, ref))
    return out


def test_cases_present():
    assert {"ecg_0006", "ecg_0007_10s", "synthetic", "ecg_0006_paced", "ecg_0006_cardiologists",
            "synthetic_cardiologists", "ecg_0006_lsim", "ecg_0006_baseline_median", "ecg_0006_extremes",
            "ecg_0006_t_end_leads", "ecg_0006_lead_ii"} <= set(CASES)


def test_reference_choice(runs):
    _, sl = runs["ecg_0006"]
    _, card = runs["ecg_0006_cardiologists"]
    assert sl["info"]["fusion"]["reference"] == "12sl" and card["info"]["fusion"]["reference"] == "cardiologists"
    assert card["own_points"] == sl["own_points"]          # the same delineator, a different calibration
    assert card["global_points"] != sl["global_points"]
    x, fs = inputs("ecg_0006")
    with pytest.raises(ValueError):
        ecg_delineate_12lead(x, fs, LEADS, bayes_reference="nurses")


@pytest.mark.parametrize("case", CASES)
def test_equals_ecg_diagnosis(runs, case):
    ref, out = runs[case]
    for k in KEYS:
        stored_reference.compare(out[k], ref[k], where=f"{case}/{k}")
    stored_reference.compare(out["avg_beat"], ref["avg_beat"], rtol=AVG_RTOL, atol=AVG_ATOL, where=f"{case}/avg_beat")


def test_layout(runs):
    _, out = runs["ecg_0006"]
    nl, nb = len(out["leads"]), out["r_peaks"].size
    assert out["leads"] == LEADS
    assert set(out["global_points"]) == set(FIELDS)
    assert out["global_points"]["R"] == out["avg_center"]
    for k in FIELDS + ("Uon", "U", "Uoff"):
        assert out["lead_points"][k].shape == (nl,)
    for k in FIELDS:
        assert out["beat_points"][k].shape == (nb,)
    np.testing.assert_array_equal(out["beat_points"]["R"], out["r_peaks"])
    assert out["dominant"].dtype == bool and out["dominant"].shape == (nb,)
    assert out["avg_beat"].shape[0] == nl
    info = out["info"]
    assert info["method"] == "bayes" and info["fallback"] is None
    assert set(info["fusion"]["weights"]) <= {"p_onset", "p_offset", "qrs_onset", "qrs_offset", "t_offset"}
    for w in info["fusion"]["weights"].values():
        assert abs(sum(w.values()) - 1.0) < 1e-9


def test_fallback_when_a_calibrated_param_changes():
    x, fs = inputs("ecg_0006")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = ecg_delineate_12lead(x, fs, LEADS, avg_kind="mean")
        assert out["info"]["method"] == "per_beat_median" and out["info"]["fallback"] == ["avg_kind"]
        with pytest.raises(ValueError):
            ecg_delineate_12lead(x, fs, LEADS, fiducial_source="bayes", avg_kind="mean")


def test_lead_names_and_dropped_leads():
    x, fs = inputs("ecg_0006")
    x = x.copy()
    x[2] = 0.0                                 # a flat lead is left out
    names = ["i", "II", "III", "AVR", "AVL", "AVF", "V1", "V2", "V3", "V4", "V5", "V6"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = ecg_delineate_12lead(x, fs, names, fiducial_source="average")
    assert out["leads"] == tuple(lead for lead in LEADS if lead != "III")
    assert out["info"]["dropped_leads"] == ("III",)
    with pytest.raises(ValueError):
        ecg_delineate_12lead(x[:3], fs, names)


def test_inverted_lead_names_are_rejected():
    # a leading minus (ASCII or Unicode) is a polarity, not punctuation: rejected, never dropped; internal hyphens,
    # case and unknown channels as before
    from oset.ecg._lead_names import lead_name
    assert [lead_name(n) for n in ("a-VR", "AVR", "aVR", " D-III", "RESP", "-RESP")] == \
        ["aVR", "aVR", "aVR", "III", "RESP", "-RESP"]
    for name in ("-aVR", "\u2212aVR", " -V1", "-mlii"):
        with pytest.raises(ValueError, match="inverted leads are not supported; negate the samples and pass"):
            lead_name(name)
    x, fs = inputs("ecg_0006")
    names = list(LEADS)
    names[3] = "-aVR"
    with pytest.raises(ValueError, match="inverted leads are not supported"):
        ecg_delineate_12lead(x, fs, names, fiducial_source="average")
    names[3] = "a-VR"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert ecg_delineate_12lead(x[:, :2500], fs, names, fiducial_source="average")["leads"] == tuple(LEADS)
    names[3] = "aVF"                           # duplicate canonical names stay an error
    with pytest.raises(ValueError):
        ecg_delineate_12lead(x, fs, names, fiducial_source="average")


def test_per_beat_median_matches_the_chain(runs):
    _, out = runs["ecg_0006_per_beat_median"]
    x = out["ecg_filtered"]
    fs = 500.0
    pos = (out["r_peaks"] + out["beat_lags"])[out["dominant"]]
    sv = [out["leads"].index(lead) for lead in ("I", "II", "V1", "V2", "V3", "V4", "V5", "V6")]
    rr, nxt = out["info"]["rr_ms"], out["info"]["rr_next_ms"]
    c = out["avg_center"]
    dl = ecg_delineate_avg_beat(out["avg_beat"], fs, c, rr, None, sv, nxt)
    pb = ecg_delineate_per_beat_median(out["avg_beat"], fs, c, ecg=x, positions=pos, rr_ms=rr, sv_leads=sv,
                                       next_ms=nxt, avg_delineation=dl)
    pb2 = ecg_delineate_per_beat_median(out["avg_beat"], fs, c, ecg=x, positions=pos, rr_ms=rr, sv_leads=sv,
                                        next_ms=nxt)
    assert pb2["global"] == pb["global"]
    assert 0 < pb["n_beats"] <= pos.size                       # the beats whose window lies in the record
    assert pb["global"] == out["named_points"]["global"]
    assert "n_beats" not in dl                                   # the input is not modified
    # positions as a row or a column vector give the same points as a 1-D array
    for shaped in (pos[None, :], pos[:, None]):
        pb3 = ecg_delineate_per_beat_median(out["avg_beat"], fs, c, ecg=x, positions=shaped, rr_ms=rr, sv_leads=sv,
                                            next_ms=nxt, avg_delineation=dl)
        assert pb3["global"] == pb["global"] and pb3["n_beats"] == pb["n_beats"]


def test_samples_by_leads_is_transposed():
    x, fs = inputs("ecg_0006")
    one = x[[LEADS.index("II")]]                                 # 1 x samples
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = ecg_delineate_12lead(one, fs, ["II"], fiducial_source="per_beat_median")
        b = ecg_delineate_12lead(one.T, fs, ["II"], fiducial_source="per_beat_median")   # samples x 1
    for k in FIELDS:                                             # NaN equals NaN here
        np.testing.assert_array_equal(a["global_points"][k], b["global_points"][k])
    np.testing.assert_array_equal(a["r_peaks"], b["r_peaks"])


def test_preceding_t_end_rounds_half_away_from_zero():
    from oset.ecg.delineation import _delineate_12lead as core
    center, t_end_rel = 250, 150                                 # samples
    # median preceding RR 400.5 samples: 250 - 400.5 + 150 = -0.5, rounded half away from zero to -1 (NumPy: 0)
    assert core.preceding_t_end(center, [400, 401], t_end_rel) == -1
    assert core.preceding_t_end(center, [100, 101], t_end_rel) == 300    # 299.5 away from zero (NumPy: 300)
    assert core.preceding_t_end(center, [399, 401], t_end_rel) == 0      # an integer median stays as it is


def test_calibration_needs_fs_and_records_its_source():
    for ref in ("12sl", "cardiologists"):
        cal = _load_calibration(reference=ref)
        p = cal["provenance"]
        assert cal["source"].startswith("OSET benchmarks/delineation/bayes_calibrate.py")
        assert p["oset_commit"] == cal["oset_commit"] and p["dataset"] and p["split"]
    del cal["fs_hz"]
    with pytest.raises(ValueError, match="fs_hz"):
        _load_calibration(cal)


@pytest.mark.parametrize("ref", ["12sl", "cardiologists"])
def test_shipped_calibration_is_refitted_from_its_training_errors(ref):
    # The training errors stored next to each calibration (oset/data) reproduce its points exactly through the fit,
    # with the methods and third methods stored in the calibration (benchmarks/ecg-fiducial-points/bayes_calibrate.py).
    cal = _load_calibration(reference=ref)
    te = json.loads(files("oset.data").joinpath(f"ecg_delineate_fusion_bayes_{ref}_training_errors.json").read_text())
    c = cal["references"][ref]
    assert te["reference"] == ref and te["provenance"] == cal["provenance"] and te["fs_hz"] == cal["fs_hz"]
    assert len(te["records"]) == c["n_records"]
    for k, pt in c["points"].items():
        E = {m: [np.nan if e is None else e for e in te["errors"][m][k]] for m in pt["methods"]}
        assert ecg_delineate_fusion_bayes_fit(E, pt["methods"]) == pt


def test_fusion_bayes():
    cal = _load_calibration()
    c = cal["references"]["12sl"]["points"]["qrs_onset"]
    est = {m: {"qrs_onset": -40.0} for m in c["methods"]}
    fused, w = ecg_delineate_fusion_bayes(est)
    exp = -40.0 - sum(w["qrs_onset"][m] * c["bias_ms"][m] for m in c["methods"])
    assert fused["qrs_onset"] == pytest.approx(exp)
    assert np.isnan(fused["t_offset"]) and w["t_offset"] == {}
    # the outlier gate: a method 100 ms off is left out
    est["wavedet"]["qrs_onset"] = 60.0
    _, w = ecg_delineate_fusion_bayes(est)
    assert "wavedet" not in w["qrs_onset"]
    with pytest.raises(ValueError):
        ecg_delineate_fusion_bayes(est, reference="none")
    card = _load_calibration(reference="cardiologists")
    assert set(card["references"]) == {"cardiologists"}
    fused_c, _ = ecg_delineate_fusion_bayes({m: {"qrs_onset": -40.0} for m in
                                             card["references"]["cardiologists"]["points"]["qrs_onset"]["methods"]},
                                            reference="cardiologists")
    assert np.isfinite(fused_c["qrs_onset"])
    # a custom calibration (dict) with its own reference name
    custom = {"schema_version": 1, "fs_hz": 500.0, "references": {"mine": cal["references"]["12sl"]}}
    f2, _ = ecg_delineate_fusion_bayes(est, reference="mine", calibration=custom)
    assert f2["qrs_onset"] == pytest.approx(ecg_delineate_fusion_bayes(est)[0]["qrs_onset"])


def test_fusion_bayes_fit():
    rng = np.random.default_rng(3)
    n = 200
    e = {"a": 2.0 + 3.0 * rng.standard_normal(n), "b": -1.0 + 6.0 * rng.standard_normal(n)}
    cal = ecg_delineate_fusion_bayes_fit(e, ["a", "b"])
    assert cal["mode"] == "covariance" and cal["n_all_methods"] == n
    assert cal["bias_ms"]["a"] == pytest.approx(2.0, abs=1.0)
    assert cal["weights"]["a"] > cal["weights"]["b"] >= 0
    assert sum(cal["weights"].values()) == pytest.approx(1.0, abs=1e-3)
    few = ecg_delineate_fusion_bayes_fit({"a": e["a"][:5], "b": e["b"][:5]}, ["a", "b"])
    assert few["mode"] == "univariate"


def test_calibration_is_copied_and_checked():
    a = _load_calibration()
    a["references"]["12sl"]["points"]["qrs_onset"]["bias_ms"]["ours"] = 1000.0     # mutating a copy
    assert _load_calibration()["references"]["12sl"]["points"]["qrs_onset"]["bias_ms"]["ours"] != 1000.0
    assert a is not _load_calibration()
    for meta in ("schema_version", "fs_hz", "reference", "oset_commit", "bayes_calibrate_version"):
        assert meta in _load_calibration(reference="cardiologists")
    with pytest.raises(ValueError):
        _load_calibration({"references": {}})                   # no schema_version
    with pytest.raises(ValueError):
        _load_calibration({"schema_version": 99, "references": {}})


def test_fit_flattens_and_checks_lengths():
    rng = np.random.default_rng(5)
    a, b = rng.standard_normal(50), rng.standard_normal(50)
    flat = ecg_delineate_fusion_bayes_fit({"a": a, "b": b}, ["a", "b"])
    col = ecg_delineate_fusion_bayes_fit({"a": a[:, None], "b": b[:, None]}, ["a", "b"])     # column vectors
    assert flat == col
    with pytest.raises(ValueError):
        ecg_delineate_fusion_bayes_fit({"a": a, "b": b[:40]}, ["a", "b"])


def test_fs_mismatch_warns_and_flags(runs):
    x, fs = inputs("ecg_0006")
    from scipy.signal import resample_poly
    y = resample_poly(x, 2, 1, axis=1)                         # 1000 Hz, the calibration is at 500 Hz
    with pytest.warns(UserWarning, match="calibration"):
        out = ecg_delineate_12lead(y, 2 * fs, LEADS)
    assert out["info"]["calibration_fs_mismatch"] is True
    assert runs["ecg_0006"][1]["info"]["calibration_fs_mismatch"] is False


@pytest.mark.parametrize("bad", [{"fiducial_source": "bayes"}, {"delineator": {"no_such_setting": 1}}])
def test_component_param_errors_are_raised(bad):
    # a component that would be the fusion itself (no recursion), or has unknown settings: ParamError
    x, fs = inputs("ecg_0006")
    cal = _load_calibration()
    m = cal["references"]["12sl"]["methods"]
    m["wavedet"] = {**m["wavedet"], **bad}
    with pytest.raises(ParamError):
        ecg_delineate_12lead(x, fs, LEADS, fiducial_source="bayes", bayes_calibration=cal)
    assert issubclass(ParamError, ValueError)


def _one_lead():
    x, fs = inputs("ecg_0006")
    return x[[LEADS.index("II")]], fs, ["II"]


def test_failed_component_is_recorded():
    # the T-end third method of 12SL (an SD curve over several leads) cannot run on one lead: the fusion weights
    # the methods left
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fu = ecg_delineate_12lead(*_one_lead())["info"]["fusion"]
    third = next(m for m in fu["failed"])
    assert third.startswith("third:") and "fallback" not in fu
    w = fu["weights"]["t_offset"]
    assert w and third not in w and abs(sum(w.values()) - 1) < WEIGHT_SUM_TOL


def test_no_calibrated_method_left_keeps_ours():
    cal = _load_calibration()
    t = cal["references"]["12sl"]["points"]["t_offset"]
    third = next(m for m in t["methods"] if m.startswith("third:"))
    for m in t["methods"]:
        if m != third:
            t["bias_ms"][m] = float("nan")             # only the method that fails on one lead is calibrated
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = ecg_delineate_12lead(*_one_lead(), bayes_calibration=cal)
    fu = out["info"]["fusion"]
    assert "t_offset" in fu["fallback"] and fu["weights"] == {} and third in fu["failed"]
    assert out["info"]["fallback"] == fu["fallback"]
    assert out["global_points"] == out["own_points"]


def test_wavedet_params_do_not_reach_the_fusion():
    from oset.ecg.delineation import _delineate_12lead as core
    cal = _load_calibration()["references"]["12sl"]["methods"]["ours"]
    for params in ({"wavedet_params": {}}, {"wavedet_params": {"slr_leads": [0, 1]}},
                   {"wavedet_slr_leads": "independent"}):
        assert core.bayes_diff({**core.DEFAULTS, **params}, cal) == []
    x, fs = inputs("ecg_0006")
    out = ecg_delineate_12lead(x, fs, LEADS, fiducial_source="per_beat_median", wavedet_params={})
    assert out["info"]["params"]["wavedet_params"] is None


def test_all_methods_gated_out_is_not_delineated():
    from oset.ecg.delineation.ecg_delineate_fusion_bayes import _fuse_point
    pts = {"a": 0.0, "b": 1.0, "c": 100.0, "d": 101.0}    # ms: two pairs 100 ms apart, all > 40 ms from the median
    c = {"methods": list(pts), "bias_ms": dict.fromkeys(pts, 0.0), "cov_ms2": np.eye(len(pts)).tolist()}
    ev = []
    assert _fuse_point(pts, c, gate_ms=40.0, events=ev) == (None, {}) and ev == ["all methods gated out"]
    fused, w = ecg_delineate_fusion_bayes({m: {"t_offset": v} for m, v in pts.items()},
                                          calibration={"schema_version": 1, "fs_hz": 500.0, "references": {"x": {"points": {
                                              "t_offset": c}}}}, reference="x")
    assert np.isnan(fused["t_offset"]) and w["t_offset"] == {}


def test_zero_variance_method_is_left_out():
    # a custom calibration with a zero variance: that method has no finite inverse-variance weight and is left
    # out by both the method selection and the weights (it raised KeyError when only the weights dropped it)
    from oset.ecg.delineation.ecg_delineate_fusion_bayes import _fuse_point
    pts = dict.fromkeys(("a", "b", "c"), 100.0)                     # ms
    c = {"methods": list(pts), "bias_ms": dict.fromkeys(pts, 0.0), "cov_ms2": np.diag([25.0, 25.0, 0.0]).tolist()}
    fused, used = _fuse_point(pts, c)
    assert fused == 100.0 and set(used) == {"a", "b"}


def test_gated_out_point_leaves_its_wave_out(monkeypatch):
    # the chain with the outlier gate leaving out every method at the P onset: the whole P wave is not delineated
    # (its keys left out, never None) and the other waves are fused as before
    fusion = sys.modules["oset.ecg.delineation.ecg_delineate_fusion_bayes"]
    fuse = fusion._fuse_point
    p_onset = _load_calibration()["references"]["12sl"]["points"]["p_onset"]

    def gate_p_onset(values, c, gate_ms=40.0, gate_min_methods=3, events=None):
        if c == p_onset:
            if events is not None:
                events.append("all methods gated out")
            return None, {}
        return fuse(values, c, gate_ms, gate_min_methods, events)
    monkeypatch.setattr(fusion, "_fuse_point", gate_p_onset)
    x, fs = inputs("ecg_0006")
    out = ecg_delineate_12lead(x, fs, LEADS)
    assert out["info"]["fusion"]["gated_out"] == ["p_onset"]
    from oset.ecg.delineation import _delineate_12lead as core
    g = out["named_points"]["global"]
    assert all(k not in g for k in core.WAVE_POINTS["p"])
    assert all(np.isnan(out["global_points"][f]) for f in ("Pon", "P", "Poff"))
    assert g.get("qrs_onset") is not None and "qrs_onset" in out["info"]["fusion"]["weights"]


def test_unknown_global_points_is_refused():
    x, fs = inputs("ecg_0006")
    with pytest.raises(ParamError, match="global_points"):
        ecg_delineate_12lead(x, fs, LEADS, global_points="nonsense")


def test_paced_spike_position_rounds_half_away_from_zero():
    from oset.ecg.delineation import _delineate_12lead as core
    center, fs, lim, extra = 250, 500.0, 20.0, 100.0    # samples, Hz, samples, ms
    r = [1000, 2000]                                    # samples: R peaks (= the alignment samples)
    ends = np.array([997, 1998])                        # samples: spikes 3 and 2 samples before them
    assert core.paced_avg_spike(ends, r, r, center, lim, fs, extra) == 248  # 247.5 rounded half away from zero


def test_partial_window_and_per_beat_failures_are_recorded(monkeypatch):
    from oset.ecg.delineation import _delineate_12lead as core
    fs, n = 500.0, 1000                                 # Hz, samples (2 s: shorter than the 1.2 s window)
    info = {}
    core.average(np.zeros((1, n)), fs, [100, 900], core.DEFAULTS, n, info)
    assert info["partial_window"] is True
    short = {**core.DEFAULTS, "avg_pre_ms": 100.0, "avg_post_ms": 100.0}  # ms: fits around the middle beat
    core.average(np.zeros((1, n)), fs, [500], short, n, info)
    assert info["partial_window"] is False
    mod = sys.modules["oset.ecg.delineation.ecg_delineate_avg_beat"]    # the package exports the function by name

    def boom(*a, **k):
        raise RuntimeError("cannot delineate")
    monkeypatch.setattr(mod, "ecg_delineate_avg_beat", boom)
    fails = []
    outs = core.per_beat_outs(np.zeros((1, n)), fs, [200, 400], 100, 50, None, None, {}, None, fails)
    assert outs == {} and fails == ["RuntimeError('cannot delineate')"] * 2


FAST_FS = 500.0         # Hz
FAST_RR_S = 0.46        # s: about 130 bpm, where a 700 ms window holds the next beat
FAST_S = 8.0            # s: length of the fast synthetic ECG
QRS_BEFORE_R_S = 0.04   # s: the Q wave's centre (20 ms) plus two of its widths: the QRS onset before the R peak


def _fast_synthetic():
    """A 12-lead ECG of the synthetic beat (Gaussian waves) at FAST_RR_S, without noise."""
    n = int(FAST_S * FAST_FS)
    t = np.arange(n) / FAST_FS
    beat = np.zeros(n)
    for k in np.arange(0.5, FAST_S - 0.4, FAST_RR_S):
        for c, w, a in SYNTH_WAVES:
            beat += a * np.exp(-0.5 * ((t - k - c) / w) ** 2)
    return np.asarray(SYNTH_GAINS)[:, None] * beat[None]


def test_fast_rhythm_window_ends_before_the_next_qrs():
    from oset.ecg.delineation import _delineate_12lead as core
    x = _fast_synthetic()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        old = ecg_delineate_12lead(x, FAST_FS, LEADS, fiducial_source="per_beat_median", avg_post_rr_margin_ms=None)
        new = ecg_delineate_12lead(x, FAST_FS, LEADS, fiducial_source="per_beat_median")
    rr = FAST_RR_S * FAST_FS                            # samples
    next_onset = rr - QRS_BEFORE_R_S * FAST_FS          # samples after the R peak: the next beat's QRS onset
    post = {k: o["avg_beat"].shape[1] - 1 - o["avg_center"] for k, o in (("old", old), ("new", new))}
    # Before: 700 ms after the R peak, past the next R peak, whose QRS is in the average beat (lead I: R 1200 uV).
    assert post["old"] > rr
    assert np.max(np.abs(old["avg_beat"][0, old["avg_center"] + int(next_onset):])) > SYNTH_WAVES[2][2] / 2
    # Now: the RR that follows the beats minus the margin, before the next QRS onset.
    want = compat.mround((new["info"]["rr_next_ms"] - core.DEFAULTS["avg_post_rr_margin_ms"]) * FAST_FS / 1000.0)
    assert post["new"] == want < next_onset


def test_single_beat_window_is_not_capped():
    from oset.ecg.delineation import _delineate_12lead as core
    fs, n = 500.0, 3000                                 # Hz, samples (6 s)
    pre, post = core.window(fs, core.DEFAULTS, None)    # one beat: no RR
    assert (pre, post) == (round(core.DEFAULTS["avg_pre_ms"] * fs / 1000.0),
                           round(core.DEFAULTS["avg_post_ms"] * fs / 1000.0))
    assert core.rr_ms(np.array([1000]), np.array([True]), fs) == (None, None)
    avg, center, used = core.average(np.zeros((1, n)), fs, [1000], core.DEFAULTS, n, rr_next=None)
    assert avg.shape[1] - 1 - center == post and used == [1000]
    # None turns the cap off.
    assert core.window(fs, {**core.DEFAULTS, "avg_post_rr_margin_ms": None}, FAST_RR_S * 1000.0) == (pre, post)


SHORT_MARGIN_MS = 460.0     # ms: a margin equal to the fast record's RR (the window after the R peak would be 0)
LONG_MARGIN_MS = 600.0      # ms: a margin above it (negative window; the delineator raised on an empty QRS search)


def test_window_floor_is_the_r_peak_search_half_width():
    # A margin at or above the RR would leave no window after the R peak: it is then the average-beat delineator's
    # R-peak search half-width (qrs_peak_search_ms), so the average beat still holds the QRS.
    from oset.ecg.delineation import _delineate_12lead as core
    from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS as AVG
    x = _fast_synthetic()
    floor = compat.mround(AVG["qrs_peak_search_ms"] * FAST_FS / 1000.0)
    for margin in (SHORT_MARGIN_MS, LONG_MARGIN_MS):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out = ecg_delineate_12lead(x, FAST_FS, LEADS, fiducial_source="per_beat_median",
                                       avg_post_rr_margin_ms=margin)
        assert out["avg_beat"].shape[1] - 1 - out["avg_center"] == floor
    # The floor follows the delineator's parameter.
    wide = 2 * AVG["qrs_peak_search_ms"]                # ms
    _, post = core.window(FAST_FS, {**core.DEFAULTS, "avg_post_rr_margin_ms": LONG_MARGIN_MS,
                                    "delineator": {"qrs_peak_search_ms": wide}}, FAST_RR_S * 1000.0)
    assert post == compat.mround(wide * FAST_FS / 1000.0)


def test_fallback_fields_reported(runs):
    info = runs["ecg_0006"][1]["info"]
    assert info["partial_window"] is False and info["per_beat_failed"]["n"] == 0
    assert info["fusion"]["gated_out"] == []


def test_output_names(runs):
    _, out = runs["ecg_0006"]
    nb = out["r_peaks"].size
    assert out["cluster_corr"].shape == (nb,) and "beat_corr" not in out
    assert out["template_corr"] and all(v.shape == (nb,) for v in out["template_corr"].values())
    assert not any(k.startswith("_") for k in out["info"]["params"])
    _, fb = runs["ecg_0006_extremes"]
    assert fb["info"]["fallback"] and "_bayes_fallback" not in fb["info"]["params"]


def test_fusion_bayes_runs_on_the_generic_fusion():
    # every point of the shipped calibrations reads as a valid calibration of the generic schema, and the wrapper's
    # fused value and weights are those of fusion_blue on the columns of the point's methods
    from oset.ecg.delineation.ecg_delineate_fusion_bayes import _fuse_point, _point_calibration
    from oset.generic.statistics import fusion_blue, fusion_blue_load
    for ref in ("12sl", "cardiologists"):
        for k, c in _load_calibration(reference=ref)["references"][ref]["points"].items():
            pc = fusion_blue_load(_point_calibration(c, k, ref))
            assert pc["method_names"] == c["methods"] and pc["n_needed"] == c["n_needed_for_covariance"]
            x = np.array([-40.0 + 2.0 * j for j in range(len(c["methods"]))])      # ms
            est, w, _ = fusion_blue(x, pc, gate=40.0)
            v, used = _fuse_point(dict(zip(c["methods"], x)), c)
            assert v == est and list(used.values()) == list(w)


def test_fit_weights_have_every_method():
    # a method without training errors (no usable variance) keeps its key in the stored weights, with weight 0
    rng = np.random.default_rng(5)
    e = {"a": rng.standard_normal(80), "b": rng.standard_normal(80), "c": np.full(80, np.nan)}   # ms
    cal = ecg_delineate_fusion_bayes_fit(e, ["a", "b", "c"])
    assert list(cal["weights"]) == ["a", "b", "c"] and cal["weights"]["c"] == 0.0
    assert sum(cal["weights"].values()) == pytest.approx(1.0, abs=1e-3)


def test_fit_weights_without_any_usable_variance():
    # no method has training errors: the stored information weights give 1 to the first method, as before
    e = {m: np.full(40, np.nan) for m in ("a", "b")}       # ms
    cal = ecg_delineate_fusion_bayes_fit(e, ["a", "b"])
    assert cal["weights"] == {"a": 1.0, "b": 0.0} and np.isnan(cal["fused_sd_ms"])


# ------------------------------------------------------------------ the fusion without wavedet (wavedet="exclude")
#: the global points (0-based samples, average-beat axis) of ecg_0006 with wavedet="exclude", per reference; the
#: MATLAB test (test_ecg_delineate_12lead.m, test_fusion_without_wavedet) checks the same points, 1-based
EXCLUDE_POINTS = {"12sl": [157, 187, 211, 226, 250, 273, 344, 382, 429],
                  "cardiologists": [148, 187, 212, 220, 250, 277, 344, 382, 431]}
#: the wavedet-based methods of the shipped calibrations
EXCLUDE_METHODS = {"12sl": ["wavedet"], "cardiologists": ["third:E_wd_Kron", "wavedet"]}


def _exclude(x, fs, ref):
    from oset.ecg.delineation.ecg_delineate_12lead import WavedetExcludedWarning
    with pytest.warns(WavedetExcludedWarning, match="results differ from those of the full fusion"):
        return ecg_delineate_12lead(x, fs, LEADS, bayes_reference=ref, wavedet="exclude")


def test_default_fusion_without_wavedet_raises(monkeypatch):
    # the default stays the missing-dependency error, which names the extra and the option
    monkeypatch.setitem(sys.modules, "oset_wavedet", None)   # as if oset[wavedet] were not installed
    x, fs = inputs("ecg_0006")
    with pytest.raises(ModuleNotFoundError, match=r'pip install \./third_party/wavedet/python.*wavedet="exclude"') as err:
        ecg_delineate_12lead(x, fs, LEADS)
    assert err.value.name == "oset_wavedet"


@pytest.mark.parametrize("ref", ["12sl", "cardiologists"])
def test_fusion_without_wavedet(monkeypatch, ref):
    x, fs = inputs("ecg_0006")
    # with wavedet="exclude" the result does not depend on the install: the same with the extra hidden
    installed = _exclude(x, fs, ref)
    monkeypatch.setitem(sys.modules, "oset_wavedet", None)
    out = _exclude(x, fs, ref)
    for k in ("global_points", "own_points", "lead_points", "beat_points"):
        a, b = installed[k], out[k]
        assert a.keys() == b.keys() and all(np.array_equal(a[q], b[q], equal_nan=True) for q in a)
    assert installed["info"]["fusion"] == out["info"]["fusion"]
    # finite points, equal to the MATLAB port's (parity values above)
    g = out["global_points"]
    assert [g[k] for k in FIELDS] == EXCLUDE_POINTS[ref]
    fu = out["info"]["fusion"]
    assert fu["excluded"] == EXCLUDE_METHODS[ref] and fu["failed"] == {} and "fallback" not in fu
    # the weights are recomputed over the methods left: they sum to 1 and give no weight to an excluded method
    for k, w in fu["weights"].items():
        assert not set(w) & set(EXCLUDE_METHODS[ref])
        assert sum(w.values()) == pytest.approx(1.0, abs=WEIGHT_SUM_TOL) and min(w.values()) >= 0.0
    assert out["info"]["params"]["wavedet"] == "exclude"


def test_wavedet_option_checks():
    x, fs = inputs("ecg_0006")
    with pytest.raises(ParamError, match="wavedet"):
        ecg_delineate_12lead(x, fs, LEADS, wavedet="no")
    with pytest.raises(ParamError, match="cannot be excluded"):
        ecg_delineate_12lead(x, fs, LEADS, fiducial_source="wavedet", wavedet="exclude")
    # without the fusion the option changes nothing (and warns not)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        a = ecg_delineate_12lead(x, fs, LEADS, fiducial_source="per_beat_median", wavedet="exclude")
    b = ecg_delineate_12lead(x, fs, LEADS, fiducial_source="per_beat_median")
    assert a["global_points"] == b["global_points"] and a["info"]["fusion"] is None
