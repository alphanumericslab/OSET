"""Regression tests of the v5.1.0 fixes in oset.ecg.delineation: LSIM delineators on strips with too few beats and
on constant records, the argument order and input layouts of the average-beat delineator and its building blocks,
its parameter checks and next_ms, the per-beat median's majority over all beats and the per-beat points it returns,
parameter comparison of the Bayesian fusion, compute_qt_rr_prior on short records, the Gaussian-fit QT functions on records of one or no beat,
ecg_waves_soi_k with one R-peak, keep of ecg_wave_components_nsca, and the bayes_gate_ms check and the mains_hz and
curves info fields of ecg_delineate_12lead. Mirrored by matlab/tests/unit/test_v510_ecg_delineation.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import importlib
import warnings

import numpy as np
import pytest
import scipy.io as sio

from _ecg_12lead_inputs import LEADS, NEW
from oset.ecg.delineation import (
    compute_qt_rr_prior,
    ecg_beat_points_template,
    ecg_delineate_12lead,
    ecg_delineate_avg_beat,
    ecg_delineate_lsim,
    ecg_delineate_lsim_long,
    ecg_delineate_per_beat_median,
    ecg_wave_components_nsca,
    ecg_waves_soi_k,
    envelope_poly_peak,
    half_gaussian_bounds,
    model_curve,
    qt_analysis_gaussian_fit,
    qt_estimator_sum_of_gaussians,
    qt_int_gaus_fit,
    segment_line,
    tangent_baseline_bound,
)
from oset.ecg.delineation import _delineate_12lead as core
from oset.ecg.peak_detection.peak_det_amp_threshold import peak_det_amp_threshold
from oset.generic.random import rng

pytestmark = pytest.mark.unit

FS = 500.0              # Hz: sampling frequency of ecg_0006 and of the synthetic signals
HR_HZ = 70.0 / 60.0     # Hz: expected heart rate given to the R-peak detector
NEXT_MS = 300.0         # ms: time to the next beat in the next_ms test (shorter than the default T search)
ONE_BEAT_N = 600        # samples: length of the one-beat record
ONE_BEAT_R_S = 0.5      # s: time of its R peak
LSIM_POINTS = ("Pon", "P", "Poff", "QRSon", "QRSoff", "Ton", "T", "Toff")   # the LSIM points other than R


@pytest.fixture(scope="module")
def rec():
    """ecg_0006 (12 leads x 5000 samples, uV, 500 Hz), its lead II and the R-peaks of lead II (0-based)."""
    x = np.asarray(sio.loadmat(NEW / "datasets" / "sample-data" / "ecg_0006.mat")["data"], dtype=float)
    _, r = peak_det_amp_threshold(x[1], HR_HZ / FS, 0.6, 2, "MEDIAN")
    return {"x": x, "ii": x[1], "r": np.asarray(r, dtype=int)}


@pytest.fixture(scope="module")
def avg_run(rec):
    """The 12-lead chain on ecg_0006 with the average beat's own points (no fusion, no wavedet)."""
    return ecg_delineate_12lead(rec["x"], FS, LEADS, fiducial_source="average")


def one_beat():
    """A record with one beat of Gaussian P, R and T waves (unit amplitude R)."""
    t = np.arange(ONE_BEAT_N) / FS
    return (np.exp(-((t - ONE_BEAT_R_S) / 0.012) ** 2) + 0.25 * np.exp(-((t - 0.8) / 0.05) ** 2)
            + 0.1 * np.exp(-((t - 0.35) / 0.03) ** 2))


def bump(n=600, peak=300, width=40.0, amp=100.0):
    """A Gaussian bump of `amp` (uV) at sample `peak`."""
    return amp * np.exp(-0.5 * ((np.arange(n) - peak) / width) ** 2)


def same(a, b):
    """True when two result dicts have the same keys and values (NaN equal to NaN)."""
    return a.keys() == b.keys() and all(a[k] == b[k] or (a[k] != a[k] and b[k] != b[k]) for k in a)


# 01-01: LSIM delineators on a strip with too few beats for the clustering, and on a constant record

@pytest.mark.parametrize("fun", [ecg_delineate_lsim, ecg_delineate_lsim_long])
def test_lsim_too_few_beats_is_a_failed_status(fun, rec):
    rng(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pos, flag = fun(rec["ii"], FS, rec["r"][:4])        # it raised "More clusters than observations."
    assert flag["status"] == "failed" and isinstance(flag["message"], Exception)
    assert np.array_equal(pos["R"], rec["r"][:4])
    for k in LSIM_POINTS:
        assert np.size(pos[k]) == 4 and np.all(np.isnan(pos[k])), k


@pytest.mark.parametrize("fun", [ecg_delineate_lsim, ecg_delineate_lsim_long])
def test_lsim_constant_record_is_a_failed_status(fun):
    for x in (np.zeros(5000), np.ones(5000)):
        with pytest.warns(UserWarning):
            pos, flag = fun(x, FS)                           # it raised ZeroDivisionError
        assert flag["status"] == "failed" and "constant" in str(flag["message"])
        assert all(np.size(pos[k]) == 0 for k in LSIM_POINTS + ("R",))


# 01-56, 01-54, 01-57: half_gaussian_bounds and the other building blocks

def test_half_gaussian_bounds_argument_order_and_layouts():
    x = bump()
    prm = {"shape": "sigmoid"}
    new = half_gaussian_bounds(-x, FS, 300, 150, 550, prm, -1, 2.5)             # params, pol, k: the MATLAB order
    assert same(new, half_gaussian_bounds(-x, FS, 300, 150, 550, params=prm, pol=-1, k=2.5))
    assert same(new, half_gaussian_bounds(-x, FS, 300, 150, 550, -1, 2.5, prm))     # the 5.0.0 order: pol, k, params
    assert half_gaussian_bounds(-x, FS, 300, 150, 550, -1)["shape"] == "gauss"  # 5.0.0: pol alone
    assert np.isfinite(half_gaussian_bounds(-x, FS, 300, 150, 550, -1)["offset"])
    assert same(half_gaussian_bounds(-x, FS, 300, 150, 550, -1, "noise"),
                half_gaussian_bounds(-x, FS, 300, 150, 550, pol=-1, k="noise"))
    # A column vector is one curve (it raised or fitted nothing)
    assert same(half_gaussian_bounds(x.reshape(-1, 1), FS, 300, 150, 550), half_gaussian_bounds(x, FS, 300, 150, 550))
    # A non-integer sigmoid_steps uses its integer part (it raised TypeError)
    assert same(half_gaussian_bounds(x, FS, 300, 150, 550, {"shape": "sigmoid", "sigmoid_steps": 12.7}),
                half_gaussian_bounds(x, FS, 300, 150, 550, {"shape": "sigmoid", "sigmoid_steps": 12}))


def test_building_blocks_accept_a_row_or_a_column_vector():
    x = bump()
    hg = half_gaussian_bounds(x, FS, 300, 150, 550)
    assert envelope_poly_peak(x, 250, 350) is not None and segment_line(x, 100, 200) is not None
    for v in (x.reshape(1, -1), x.reshape(-1, 1)):      # a 1 x n row gave None ("not found") or raised
        assert str(envelope_poly_peak(v, 250, 350)) == str(envelope_poly_peak(x, 250, 350))
        assert str(segment_line(v, 100, 200)) == str(segment_line(x, 100, 200))
        assert str(tangent_baseline_bound(v, FS, 300, 300, 550)) == str(tangent_baseline_bound(x, FS, 300, 300, 550))
        assert np.array_equal(model_curve(v, 600, hg=hg), model_curve(x, 600, hg=hg), equal_nan=True)
        assert same(half_gaussian_bounds(v, FS, 300, 150, 550), hg)


# 01-03, 01-06, 01-07: ecg_delineate_avg_beat

def test_avg_beat_one_lead_as_a_column(avg_run):
    lead = avg_run["avg_beat"][1]
    c = avg_run["avg_center"]
    row = ecg_delineate_avg_beat(lead, FS, c, 900.0)
    col = ecg_delineate_avg_beat(lead.reshape(-1, 1), FS, c, 900.0)     # it was read as 601 leads of one sample
    assert col["global"] == row["global"] and len(col["leads"]) == 1
    tpl = ecg_beat_points_template(avg_run["ecg_filtered"][1], FS, avg_run["r_peaks"], lead, c, row["global"])
    tpl_col = ecg_beat_points_template(avg_run["ecg_filtered"][1].reshape(-1, 1), FS, avg_run["r_peaks"],
                                       lead.reshape(-1, 1), c, row["global"])
    assert str(tpl) == str(tpl_col)


def test_avg_beat_unknown_parameter_and_rule_value(avg_run):
    avg, c = avg_run["avg_beat"], avg_run["avg_center"]
    with pytest.raises(ValueError, match="unknown parameter.*t_end_rul"):
        ecg_delineate_avg_beat(avg, FS, c, 900.0, {"t_end_rul": "zhang"})      # a misspelt name ran the defaults
    for name in ("t_end_rule", "qrs_off_floor", "tan_slope", "tan_baseline", "hg_peak_rule", "p_reference",
                 "p_bound_rule", "p_slope_sides", "t_off_lead_rule", "p_end_edge_rule", "curve_stat"):
        with pytest.raises(ValueError, match=f"param {name}: 'bogus' is not one of"):
            ecg_delineate_avg_beat(avg, FS, c, 900.0, {name: "bogus"})         # most ran another rule silently
    for name in ("t_off_lead_rule", "p_end_edge_rule", "p_onset_edge_rule"):   # rules that None switches off
        ecg_delineate_avg_beat(avg, FS, c, 900.0, {name: None})


def test_avg_beat_next_ms_without_rr_ms(avg_run):
    avg, c = avg_run["avg_beat"], avg_run["avg_center"]
    free = ecg_delineate_avg_beat(avg, FS, c)
    bound = ecg_delineate_avg_beat(avg, FS, c, next_ms=NEXT_MS)                # next_ms was ignored without rr_ms
    limit = bound["global"]["qrs_onset"] + int(round(NEXT_MS * FS / 1000.0))
    assert bound["curves"]["t_search_end"] < free["curves"]["t_search_end"]
    assert bound["curves"]["t_search_end"] <= limit and bound["global"]["t_offset"] <= limit


# 01-54, 01-56, 01-08: ecg_delineate_per_beat_median and the majority rule

def test_per_beat_median_argument_order_and_layouts(avg_run):
    lead, c = avg_run["avg_beat"][1], avg_run["avg_center"]
    x, pos = avg_run["ecg_filtered"][1], np.asarray(avg_run["r_peaks"])
    by_name = ecg_delineate_per_beat_median(lead, FS, c, ecg=x, positions=pos, rr_ms=900.0)
    by_place = ecg_delineate_per_beat_median(lead, FS, c, x, pos, None, rr_ms=900.0)   # the MATLAB order
    col = ecg_delineate_per_beat_median(lead.reshape(-1, 1), FS, c, x.reshape(-1, 1), pos, rr_ms=900.0)
    assert by_place["global"] == by_name["global"] and col["global"] == by_name["global"]
    with pytest.raises(TypeError, match="ecg and positions"):
        ecg_delineate_per_beat_median(lead, FS, c)


def test_merge_beat_points_counts_the_failed_beats():
    def beat(q_on, q_off):
        return {"global": {"qrs_onset": q_on, "qrs_offset": q_off}, "leads": []}

    def start():
        return {"global": {"qrs_onset": 100, "qrs_offset": 150}, "leads": [], "global_extremes": {}}
    outs = [beat(110, 160), beat(112, 162)]
    dl = start()
    core.merge_beat_points(dl, outs)                    # two beats, both with the wave: their median
    assert dl["global"] == {"qrs_onset": 111, "qrs_offset": 161}
    dl = start()
    core.merge_beat_points(dl, outs, 3)                 # two of five beats: a minority, the average beat's points
    assert dl["global"] == start()["global"]
    dl = start()
    core.merge_beat_points(dl, outs, 2)                 # two of four: half is enough
    assert dl["global"] == {"qrs_onset": 111, "qrs_offset": 161}


# per_beat_points: the points of every beat before the merge

WAVES = (("p_onset", "p_peak", "p_offset"), ("qrs_onset", "qrs_offset"), ("t_onset", "t_peak", "t_offset"),
         ("u_onset", "u_peak", "u_offset"))
WAVE_ORDER = (("p_onset", "p_peak", "p_offset", "qrs_onset"), ("qrs_onset", "qrs_offset"),
              ("qrs_offset", "t_onset", "t_peak", "t_offset"), ("t_offset", "u_onset", "u_peak", "u_offset"))
NOISE_UV = 120.0        # uV: SD of the noise that makes single beats lose waves


def merged_from_arrays(points, names, average, n_failed):
    """The documented merge, written from the help: `points` beats x points (NaN: missing), `average` the average
    beat's points. (merged points, waves merged, waves kept by the majority rule, waves reverted by the order)."""
    out, n = dict(average), {"merged": 0, "kept": 0, "reverted": 0}
    if not len(points):
        return out, n
    for wave in WAVES:
        wave = [k for k in wave if k in average]             # a point left out stays left out
        if not wave:
            continue
        v = points[:, [names.index(k) for k in wave]]
        whole = v[np.isfinite(v).all(axis=1)]
        if 2 * len(whole) < len(points) + n_failed:
            n["kept"] += 1
            continue
        new = {**out, **{k: int(q) for k, q in zip(wave, np.rint(np.median(whole, axis=0)))}}   # half to even
        seqs = [[new.get(k) for k in seq] for seq in WAVE_ORDER]
        if any(None not in q and np.any(np.diff(q) < 0) for q in seqs):
            n["reverted"] += 1
            continue
        n["merged"] += 1
        out = new
    return out, n


def check_merge(pb, merged_global, merged_leads):
    """The merge of the returned per-beat points `pb` is the merged output, exactly; the counts of the rules met."""
    names = list(pb["names"])
    assert pb["global"].shape == (len(pb["beats"]), len(names))
    assert pb["leads"].shape == (len(pb["beats"]), len(merged_leads), len(names))
    got, n = merged_from_arrays(pb["global"], names, pb["average"]["global"], pb["n_failed"])
    assert got == merged_global
    for i, lead in enumerate(merged_leads):
        got, m = merged_from_arrays(pb["leads"][:, i], names, pb["average"]["leads"][i], pb["n_failed"])
        assert got == lead, i
        n = {k: n[k] + m[k] for k in n}
    return n


def test_per_beat_points_reproduce_the_merge(rec):
    noisy = rec["x"] + NOISE_UV * np.random.default_rng(0).standard_normal(rec["x"].shape)
    counts = []
    for x in (rec["x"], noisy):
        # the P-synchrony check and the paced-onset clamp follow the merge: off, so that the output is the merge itself
        out = ecg_delineate_12lead(x, FS, LEADS, fiducial_source="per_beat_median", p_sync_min=None,
                                   paced_onset_at_spike=False)
        pb = out["info"]["per_beat_points"]
        assert np.all(out["dominant"][pb["beats"]]) and pb["n_failed"] == out["info"]["per_beat_failed"]["n"]
        assert np.all(np.isnan(pb["global"][:, -3:]))        # no global U wave
        counts.append(check_merge(pb, out["named_points"]["multilead"], out["named_points"]["leads"]))
    assert counts[0]["merged"] > 0 and counts[1]["kept"] > 0
    # the function on its own, with beats outside the record: their rows are left out
    out = ecg_delineate_12lead(rec["x"], FS, LEADS, fiducial_source="average")
    pos = np.r_[1, out["r_peaks"][out["dominant"]]]
    dl = ecg_delineate_per_beat_median(out["avg_beat"], FS, out["avg_center"], out["ecg_filtered"], pos)
    pb = dl["per_beat_points"]
    assert len(pb["beats"]) == dl["n_beats"] and pb["beats"][0] > 0
    check_merge(pb, dl["global"], dl["leads"])
    none = ecg_delineate_per_beat_median(out["avg_beat"], FS, out["avg_center"], out["ecg_filtered"], [1])
    assert none["per_beat_points"]["global"].shape[0] == 0   # no beat: the average beat's points
    check_merge(none["per_beat_points"], none["global"], none["leads"])


def test_per_beat_points_count_the_failed_beats(rec, monkeypatch):
    # the module (the package exports the function of the same name)
    module = importlib.import_module("oset.ecg.delineation.ecg_delineate_avg_beat")
    out = ecg_delineate_12lead(rec["x"], FS, LEADS, fiducial_source="average")
    pos = out["r_peaks"][out["dominant"]]
    own, calls = module.ecg_delineate_avg_beat, []

    def failing(*args, **kwargs):                            # the first call is the average beat
        calls.append(1)
        if 2 <= len(calls) <= 7:
            raise ValueError("no points")
        return own(*args, **kwargs)
    monkeypatch.setattr(module, "ecg_delineate_avg_beat", failing)
    dl = ecg_delineate_per_beat_median(out["avg_beat"], FS, out["avg_center"], out["ecg_filtered"], pos)
    pb = dl["per_beat_points"]
    assert pb["n_failed"] == 6 and 0 < len(pb["beats"]) < 6
    n = check_merge(pb, dl["global"], dl["leads"])
    assert n["merged"] == 0 and dl["global"] == pb["average"]["global"]   # fewer than half of the beats


def test_per_beat_points_only_from_the_per_beat_median(avg_run):
    assert avg_run["info"]["per_beat_points"] is None


# 01-05: the fusion compares a list, a tuple and an array of the same values as one setting

def test_params_equal_and_bayes_diff():
    eq = core._params_equal
    assert eq([1, 2], (1, 2)) and eq(np.array([1.0, 2.0]), [1, 2]) and eq(np.array([[1], [2]]), (1, 2))
    assert eq(3, [3]) and eq(None, None) and eq({"a": [1, 2]}, {"a": np.array([1, 2])}) and eq(["I", "II"], ("I", "II"))
    assert not eq([1, 2], [1, 3]) and not eq([1, 2], [1, 2, 3]) and not eq(None, 0) and not eq("a", ["a", "b"])
    assert not eq({"a": 1}, {"b": 1}) and not eq("I", "II")
    p = dict(core.DEFAULTS)
    assert core.bayes_diff(p, {}) == []
    seq = [k for k, v in p.items() if isinstance(v, (list, tuple)) and len(v) and k not in core._BAYES_KEYS
           and k not in core._WAVEDET_ONLY_KEYS and not k.startswith("_")]
    for k in seq:                                       # an array for a list: it was reported as a difference
        assert core.bayes_diff({**p, k: np.array(p[k])}, {}) == [], k
        assert core.bayes_diff({**p, k: tuple(p[k])}, {}) == [], k


# 01-04: compute_qt_rr_prior on records of fewer than three beats, without clusters, with an empty cluster

def test_compute_qt_rr_prior_degenerate_inputs(rec):
    x, r = rec["ii"], rec["r"]
    n = len(r)
    on, off, q = r - 20, r + 20, np.ones(n)
    rr = np.r_[np.diff(r), r[-1] - r[-2]].astype(float)
    clus = np.c_[np.arange(n - 2), np.ones(n - 2)]
    full = compute_qt_rr_prior(x, r, on, off, q, rr, rr, clus, [1], FS, 10)
    assert len(full) == 1 and full[0]["num_beats"] > 0
    for m in (1, 2, 3):                                 # 1 and 2 beats raised
        c = np.zeros((0, 2)) if m < 3 else np.array([[0, 1]])
        pr = compute_qt_rr_prior(x, r[:m], on[:m], off[:m], q[:m], rr[:m], rr[:m], c, [1], FS, 10)
        assert len(pr) == 1 and pr[0]["num_beats"] == 0 and np.isnan(pr[0]["median_QT"])
    assert len(compute_qt_rr_prior(x, r, on, off, q, rr, rr, clus, [], FS, 10)) == 0     # it raised
    two = compute_qt_rr_prior(x, r, on, off, q, rr, rr, clus, [1, 2], FS, 10)             # cluster 2 is empty: raised
    assert [p["cluster_id"] for p in two] == [1, 2]
    assert two[1]["num_beats"] == full[0]["num_beats"] and two[1]["median_QT"] == full[0]["median_QT"]


# 01-51: the Gaussian-fit QT functions on a record with one detected beat, and with none

def test_qt_functions_one_beat():
    x = one_beat()
    r0 = int(round(ONE_BEAT_R_S * FS))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fid = qt_estimator_sum_of_gaussians(x, FS)
        qt_ml, qt_bys = qt_analysis_gaussian_fit(x, FS)
        qt_rr = qt_int_gaus_fit(x, FS, "rr")
        qt_k = qt_int_gaus_fit(x, FS, "knots")
    assert np.array_equal(fid["R_peaks"][0], [r0])
    for k, v in fid.items():                            # one value per beat (the R-peak was read as a heart rate)
        assert np.size(v[0]) == 1, k
    assert 0.3 < fid["QT_ML"][0][0] < 0.5               # s
    assert np.isnan(fid["QT_BYS"][0][0])                # no prior from one beat
    assert np.size(qt_ml[0]) == 1 and np.size(qt_bys[0]) == 1
    assert np.isclose(np.ravel(qt_ml[0])[0], fid["QT_ML"][0][0]) and np.isnan(np.ravel(qt_bys[0])[0])
    assert np.size(qt_rr) == 1 and np.size(qt_k) == 1   # no RR interval: no segment, NaN
    assert np.isnan(qt_rr[0]) and np.isnan(qt_k[0])


def test_qt_functions_no_beat():
    z = np.zeros(3000)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fid = qt_estimator_sum_of_gaussians(z, FS)      # it raised ValueError
        qt_ml, qt_bys = qt_analysis_gaussian_fit(z, FS)
        qt = qt_int_gaus_fit(z, FS, "rr")
    assert all(np.size(v[0]) == 0 for v in fid.values())
    assert np.size(qt_ml[0]) == 0 and np.size(qt_bys[0]) == 0 and np.size(qt) == 0


# 01-52: ecg_waves_soi_k with one R-peak

def test_waves_soi_k_single_rpeak(rec):
    r = int(rec["r"][3])
    for referenced in (True, False):
        out = ecg_waves_soi_k(rec["ii"], [r], referenced)
        vals = np.concatenate([np.ravel(np.asarray(v, dtype=float)) for v in out])
        finite = vals[np.isfinite(vals)]                # the Q, S and T points were knots of the whole record
        assert np.all(np.isin(finite, [0, r]))


# 01-55: keep of ecg_wave_components_nsca

def test_nsca_keep_is_a_count_of_the_leads(rec):
    x, r = rec["x"][[0, 1, 7]], rec["r"]
    for bad in (4, -1, 2.5):                            # 4 raised IndexError-like, -1 and 2.5 ran
        with pytest.raises(ValueError, match="keep must be an integer from 0 to the number of leads"):
            ecg_wave_components_nsca(x, r, {}, keep=bad)
    assert ecg_wave_components_nsca(x, r, {}, keep=3) is not None
    assert ecg_wave_components_nsca(x, r, {}, keep=0) is not None


# 01-59: the attributes of the wavedet wrapper

def test_wavedet_defaults_are_imported_from_the_module():
    pytest.importorskip("oset_wavedet")
    from oset.ecg.delineation.ecg_delineate_wavedet import DEFAULTS, FIX_FLAGS, OUT_KEYS
    assert DEFAULTS and FIX_FLAGS is not None and OUT_KEYS


# E-F11: an invalid bayes_gate_ms is named as the caller passed it

@pytest.mark.parametrize("gate", [0, -5.0, float("nan"), float("inf"), "a", True, [10, 20]])
def test_12lead_bayes_gate_ms_is_checked_by_name(gate, rec):
    with pytest.raises(core.ParamError, match="bayes_gate_ms"):         # fusion_blue raised about its "gate"
        ecg_delineate_12lead(rec["x"], FS, LEADS, wavedet="exclude", bayes_gate_ms=gate)


# E-F8: the notched mains frequency and the average beat's curves in info

def test_12lead_info_mains_hz_and_curves(rec, avg_run):
    info = avg_run["info"]
    assert "mains_hz" in info and info["mains_hz"] is None              # no mains line in ecg_0006: no notch
    assert set(info["curves"]) >= {"sv", "t_rms", "p_rms", "t_search_end"}
    assert np.shape(info["curves"]["sv"]) == (avg_run["avg_beat"].shape[1],)
    notched = ecg_delineate_12lead(rec["x"], FS, LEADS, fiducial_source="average", mains=50)
    assert notched["info"]["mains_hz"] == 50
    off = ecg_delineate_12lead(rec["x"], FS, LEADS, fiducial_source="average", mains=None)
    assert off["info"]["mains_hz"] is None
