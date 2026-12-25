"""The 12-lead detectors on the delineation of ecg_delineate_12lead (from ecg-diagnosis, 2026): pacing_analysis_12lead,
sqi_ecg_12lead, atrial_activity_12lead, beat_classify_12lead, rhythm_analysis_12lead, ecg_morphology_p_12lead,
ecg_morphology_qrs_12lead and ecg_morphology_st_t_12lead.

The detections are compared with the outputs of the original ecg-diagnosis code (the detection part of the
delineation document of ecg_diagnosis.delineate.build) stored in tests/reference/ecg_diagnosis_data/ecg_detections/
(see PROVENANCE.txt there) for the sample records ecg_0006 and ecg_0007 (10 s), ecg_0006 with pace spikes added
and a synthetic 12-lead ECG at a non-integer fs: labels, flags, counts and samples exactly, numbers within
NUM_RTOL (the filters' rounding differs slightly between NumPy/SciPy versions).

The edge cases have no reference: a record without beats, a single beat, the V leads only, an all-NaN lead (dropped
by the delineation) and points between samples at a non-integer fs; they check the fixed key sets, the per-lead
lengths and the readings left undone.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import copy

import numpy as np
import pytest
import stored_reference
from _ecg_12lead_inputs import LEADS, add_pace_spikes, inputs
from _ecg_detections_doc import as_document, differences, run_chain

from oset._compat import mround
from oset.ecg._detections_12lead import rr_patterned
from oset.ecg.beats import beat_classify_12lead
from oset.ecg.morphology import (
    ecg_morphology_p_12lead,
    ecg_morphology_qrs_12lead,
    ecg_morphology_st_t_12lead,
)
from oset.ecg.pacing import pacing_analysis_12lead
from oset.ecg.rhythm import atrial_activity_12lead, rhythm_analysis_12lead
from oset.sqi import sqi_ecg_12lead

REF = stored_reference.REF_DATA.parent / "ecg_diagnosis_data" / "ecg_detections"
CASES = sorted(p.stem for p in REF.glob("*.mat"))
NUM_RTOL = 1e-9             # unitless: relative tolerance of the numbers (axes, SNR, amplitudes)


def _case_input(case, ref):
    name = "ecg_0006" if case.startswith("ecg_0006") else case
    x, fs = inputs(name)
    if case == "ecg_0006_paced":
        x = add_pace_spikes(x, fs, ref["paced_r_peaks"])
    return x, fs


@pytest.fixture(scope="module")
def runs():
    out = {}
    for case in CASES:
        ref = stored_reference.load(REF / f"{case}.mat")
        x, fs = _case_input(case, ref)
        out[case] = (ref, run_chain(x, fs, LEADS), x, fs)
    return out


def test_cases_present():
    assert {"ecg_0006", "ecg_0007_10s", "synthetic", "ecg_0006_paced"} <= set(CASES)


# OSET departures from the stored ecg-diagnosis outputs, by design (2026-12-22 review, item 162): R_notched_or_slurred
# is a notched or slurred R of any width; in ecg-diagnosis it equalled R_broad_notched_slurred (unchanged).
def _oset_departures(ours, ref):
    ref = copy.deepcopy(ref)
    for lead, d in ref.get("lead_detections", {}).items():
        if "R_notched_or_slurred" in d:
            # the stored flag was the broad one; ours is at least as often true and agrees on broad R waves
            assert d["R_notched_or_slurred"] == d["R_broad_notched_slurred"]
            o = ours["lead_detections"][lead]
            assert o["R_notched_or_slurred"] or not o["R_broad_notched_slurred"]
            d["R_notched_or_slurred"] = o["R_notched_or_slurred"]
    return ref


@pytest.mark.parametrize("case", CASES)
def test_equals_ecg_diagnosis(runs, case):
    ref, out, _, _ = runs[case]
    ref = dict(ref)
    ref.pop("paced_r_peaks")
    ours = as_document(out)
    diff = differences(ours, _oset_departures(ours, ref), rtol=NUM_RTOL)
    assert not diff, "\n".join(diff[:20])


def test_paced_case(runs):
    _, out, _, _ = runs["ecg_0006_paced"]
    pa = out["pacing"]
    assert pa["examined"] and pa["pace_spikes"].size == out["delineation"]["r_peaks"].size
    assert set(pa["spike_chamber"]) == {"ventricular"}
    assert all(c == "ventricular_paced" for c in out["beats"]["beat_class"])
    _, clean, _, _ = runs["ecg_0006"]
    assert clean["pacing"]["pace_spikes"].size == 0 and clean["pacing"]["pace_spike_before_QRS"] is False


def test_layout(runs):
    _, out, _, _ = runs["ecg_0006"]
    d = out["delineation"]
    nl, nb = len(d["leads"]), d["r_peaks"].size
    assert out["quality"]["leads"] == d["leads"] and len(out["quality"]["present"]) == nl
    assert out["quality"]["signal_quality_index"].shape == (nl,)
    assert out["pacing"]["pace_spike_count"].shape == (nl,)
    assert len(out["beats"]["beat_class"]) == nb and out["beats"]["pr_ms"].shape == (nb,)
    for m in ("morph_p", "morph_qrs", "morph_st_t"):
        for k, v in out[m].items():
            if isinstance(v, np.ndarray):
                assert v.shape == (nl,), (m, k)
            elif isinstance(v, list):
                assert len(v) == nl, (m, k)
    a = out["atrial"]
    assert a["atrial_activity"] == "discrete_p" and a["p_waves"].ndim == 1
    assert np.array_equal(a["p_waves"], a["events"]["onset"])
    assert out["rhythm"]["rhythm"] == "sinus" and out["rhythm"]["capture_beats"] == 0.0


def _failed(d):
    """The layout of ecg_delineate_12lead when no R peak is found."""
    f = copy.copy(d)
    nl = len(d["leads"])
    f.update({"r_peaks": np.zeros(0, dtype=int), "beat_labels": np.zeros(0, dtype=int),
              "dominant": np.zeros(0, dtype=bool), "beat_lags": np.zeros(0, dtype=int), "cluster_corr": np.zeros(0),
              "template_corr": {}, "avg_beat": np.zeros((nl, 0)), "avg_center": np.nan, "avg_beats_used": np.zeros(0, dtype=int),
              "named_points": {}, "info": {**d["info"], "failure": "no R peak found", "beat_p_corr": np.zeros(0),
                                           "p_sync": None}})
    return f


def _keys(d, path=""):
    """{path: key set} of a dict and of the dicts inside it (not inside lists)."""
    out = {path: set(d)}
    for k, v in d.items():
        if isinstance(v, dict) and k not in ("params", "per_lead"):
            out.update(_keys(v, f"{path}.{k}"))
    return out


def _same_keys(a, b):
    """The dicts a and b have the same keys, and so have the dicts in them found in both."""
    ka, kb = _keys(a), _keys(b)
    return all(ka[p] == kb[p] for p in set(ka) & set(kb)) and set(a) == set(b)


def test_fixed_keys_without_beats(runs):
    _, out, x, fs = runs["ecg_0006"]
    f = _failed(out["delineation"])
    pa = pacing_analysis_12lead(x, fs, f, LEADS)
    q = sqi_ecg_12lead(x, fs, f, LEADS, pacing=pa)
    a = atrial_activity_12lead(f, fs, pacing=pa)
    b = beat_classify_12lead(x, fs, f, LEADS, atrial=a, pacing=pa, quality=q)
    r = rhythm_analysis_12lead(f, fs, atrial=a, beats=b)
    assert _same_keys(pa, out["pacing"]) and _same_keys(q, out["quality"])
    assert _same_keys(a, out["atrial"]) and _same_keys(b, out["beats"]) and _same_keys(r, out["rhythm"])
    assert not a["examined"] and not r["examined"] and b["beat_class"] == []
    assert r["rhythm"] is None and np.isnan(r["blocked_APC_count"])
    for fn, name in ((ecg_morphology_p_12lead, "morph_p"), (ecg_morphology_qrs_12lead, "morph_qrs"),
                     (ecg_morphology_st_t_12lead, "morph_st_t")):
        m = fn(f, fs)
        assert _same_keys(m, out[name])


def test_ecg_rows_by_lead_name(runs):
    _, out, x, fs = runs["ecg_0006"]
    d = out["delineation"]
    order = list(range(len(LEADS)))[::-1]
    pa = pacing_analysis_12lead(x[order], fs, d, [LEADS[i] for i in order])
    np.testing.assert_array_equal(pa["pace_spike_count"], out["pacing"]["pace_spike_count"])
    q = sqi_ecg_12lead(x, fs, d)                    # one row per delineated lead, in order
    np.testing.assert_array_equal(q["signal_quality_index"], out["quality"]["signal_quality_index"])
    with pytest.raises(ValueError):
        sqi_ecg_12lead(x[:3], fs, d)
    with pytest.raises(ValueError):
        sqi_ecg_12lead(x, fs, d, stroke_counts_as="bad")


def test_parameters_change_results(runs):
    _, out, x, fs = runs["ecg_0006"]
    d = out["delineation"]
    q = sqi_ecg_12lead(x, fs, d, LEADS, flat_range_uv=1e6)     # every window flat: no lead present
    assert not any(q["present"]) and q["technical_problem"] == "interferes"
    m = ecg_morphology_st_t_12lead(d, fs, tall_t_uv=None, prominent_t_uv=None)
    assert all(v is None for v in m["tall_T"]) and all(v is None for v in m["T_prominent"])
    m = ecg_morphology_qrs_12lead(d, fs, bizarre_reading=None, tall_rs_uv=None)
    assert m["QRS_bizarre"] is None and m["tall_biphasic_RS_several_leads"] is None
    r = rhythm_analysis_12lead(d, fs, atrial=out["atrial"], beats=out["beats"], tachy_bpm=10.0)
    assert r["rhythm"] in ("sinus", "sinus_arrhythmia")      # a sinus rhythm stays sinus at any tachycardia limit
    with pytest.raises(ValueError):
        rhythm_analysis_12lead(d, fs, atrial=out["atrial"], beats=out["beats"], sinus_arrhythmia_rule="bad")
    with pytest.raises(ValueError):
        ecg_morphology_qrs_12lead(d, fs, qrs_window="bad")


def test_rr_patterned():
    bigeminy = np.tile([500.0, 900.0], 6)
    assert rr_patterned(bigeminy, 80.0, 2, 4, 0.25, 0.8)
    assert not rr_patterned(np.full(12, 800.0), 80.0, 2, 4, 0.25, 0.8)
    rng = np.random.default_rng(1)
    assert not rr_patterned(600.0 + 400.0 * rng.random(12), 80.0, 2, 4, 0.25, 0.8)


def _all_same_keys(out, ref):
    """Every detector output of ``out`` has the key sets of the one in ``ref``."""
    return all(_same_keys(out[name], ref[name]) for name in ref if name != "delineation")


def _per_lead_lengths(out):
    """{(detector, key): length} of the per-lead outputs (one entry per delineated lead)."""
    nl = len(out["delineation"]["leads"])
    lens = {}
    for name in ("quality", "pacing", "morph_p", "morph_qrs", "morph_st_t"):
        for k, v in out[name].items():
            if isinstance(v, (np.ndarray, list)) and len(v) in (nl, 12):
                lens[(name, k)] = len(v)
    return nl, lens


SINGLE_BEAT_PRE_S = 0.35    # s: the window of one beat starts this long before its R peak
SINGLE_BEAT_POST_S = 0.5    # s: and ends this long after it (ecg_0006 beats are 0.93 s apart)


def test_single_beat(runs):
    _, full, x, fs = runs["ecg_0006"]
    r = full["delineation"]["r_peaks"][1]
    seg = x[:, mround(r - SINGLE_BEAT_PRE_S * fs):mround(r + SINGLE_BEAT_POST_S * fs)]
    out = run_chain(seg, fs, LEADS)
    assert out["delineation"]["r_peaks"].size == 1
    assert _all_same_keys(out, full)
    assert out["beats"]["beat_class"] == ["dominant"] and out["beats"]["pr_ms"].shape == (1,)
    assert not out["atrial"]["examined"] and not out["rhythm"]["examined"] and out["rhythm"]["rhythm"] is None


def test_v_leads_only(runs):
    _, full, x, fs = runs["ecg_0006"]
    v_leads = LEADS[6:]
    out = run_chain(x[6:], fs, v_leads)
    assert tuple(out["delineation"]["leads"]) == v_leads and _all_same_keys(out, full)
    nl, lens = _per_lead_lengths(out)
    assert nl == len(v_leads) and set(lens.values()) == {nl}
    # the limb-lead readings are not made: no lead II for the sinus P wave, no I, II and aVF for the P polarity
    assert out["rhythm"]["rhythm"] is None and out["rhythm"]["sinus_P_wave"] is None
    assert all(np.isnan(v) for v in out["rhythm"]["p_polarity"]["areas"].values())
    assert out["atrial"]["P_waves"] is None and out["atrial"]["p_axis_varies"] is None
    assert out["atrial"]["analysis"]["leads"] == ("V1", "V2")     # the atrial leads present


def test_nan_lead(runs):
    _, full, x, fs = runs["ecg_0006"]
    xn = np.asarray(x, float).copy()
    xn[LEADS.index("aVL")] = np.nan
    out = run_chain(xn, fs, LEADS)
    kept = tuple(n for n in LEADS if n != "aVL")
    assert tuple(out["delineation"]["leads"]) == kept and out["delineation"]["info"]["dropped_leads"] == ("aVL",)
    assert _all_same_keys(out, full)
    nl, lens = _per_lead_lengths(out)
    assert nl == len(kept) and set(lens.values()) == {nl}
    assert tuple(out["quality"]["leads"]) == kept and all(out["quality"]["present"])
    assert out["beats"]["beat_class"] == full["beats"]["beat_class"] and out["rhythm"]["rhythm"] == "sinus"


FRACTIONAL_SHIFTS = (-0.3, 0.3, 0.49)   # samples: shifts of every point, each rounding back to the same sample


def _shift_points(o, shift):
    """A copy of the named points with every point moved by ``shift`` samples (None stays None)."""
    if isinstance(o, dict):
        return {k: _shift_points(v, shift) for k, v in o.items()}
    if isinstance(o, list):
        return [_shift_points(v, shift) for v in o]
    if o is None or isinstance(o, (bool, np.bool_)):
        return o
    return float(o) + shift


@pytest.mark.parametrize("shift", FRACTIONAL_SHIFTS)
def test_fractional_points(runs, shift):
    """Points between samples, at a non-integer fs: every point is read at its nearest sample, so a shift of less
    than half a sample changes no detection."""
    _, full, x, fs = runs["synthetic"]
    assert fs != round(fs)
    d = copy.copy(full["delineation"])
    d["named_points"] = _shift_points(full["delineation"]["named_points"], shift)
    out = run_chain(x, fs, LEADS, delineation=d)
    diff = differences(as_document(out), as_document(full), rtol=NUM_RTOL)
    assert not diff, "\n".join(diff[:20])


SHORT_RECORD_SAMPLES = (0, 2, 9)    # samples: an empty record and records shorter than the mains-notch pad


@pytest.mark.parametrize("n", SHORT_RECORD_SAMPLES)
def test_sqi_short_record(runs, n):
    _, out, x, fs = runs["ecg_0006"]
    f = _failed(out["delineation"])
    f["ecg_filtered"] = f["ecg_filtered"][:, :n]
    q = sqi_ecg_12lead(x[:, :n], fs, f, LEADS)
    assert _same_keys(q, out["quality"])
    for i, ok in enumerate(q["present"]):
        if ok:
            assert np.isnan(q["max_strokes"][i]) and q["artifact_frac"][i] == 0 and q["artifact_grade"][i] == "none"


NONINTEGER_FS_HZ = 257.3        # Hz: a sampling rate at which the default durations are not whole samples
HIDE_T_MS = 450.0               # ms: hide_t_ms, 115.785 samples at NONINTEGER_FS_HZ
HIDE_LEAD_IN_S = 0.05           # s: hide_lead_in_s, 12.865 samples at NONINTEGER_FS_HZ
HIDE_T_SAMPLES = 116            # samples: HIDE_T_MS rounded half away from zero (truncation gives 115)
HIDE_LEAD_IN_SAMPLES = 13       # samples: HIDE_LEAD_IN_S rounded (truncation gives 12)
MASK_RECORD_SAMPLES = 1000      # samples: the record of the hidden-mask stub
QRS_ONSET_SAMPLE = 100          # samples: the first beat's QRS onset (no T offset)
NO_ONSET_R_PEAK_SAMPLE = 500    # samples: R peak of the second beat, which has no QRS onset
T_OFFSET_POINT = 599.6          # samples: the second beat's T offset, between samples
T_OFFSET_SAMPLE = 600           # samples: T_OFFSET_POINT rounded (truncation gives 599)


def _hidden_mask_view():
    """A stub view at NONINTEGER_FS_HZ: a beat with a QRS onset and no T offset, then a beat without a QRS onset."""
    from types import SimpleNamespace

    beats = [{"r_peak": QRS_ONSET_SAMPLE + HIDE_LEAD_IN_SAMPLES, "points": {"qrs_onset": QRS_ONSET_SAMPLE}},
             {"r_peak": NO_ONSET_R_PEAK_SAMPLE, "points": {"t_offset": T_OFFSET_POINT}}]
    return SimpleNamespace(signals=np.zeros((1, MASK_RECORD_SAMPLES)), fs=NONINTEGER_FS_HZ, beats=beats)


def test_hidden_mask_durations_rounded():
    """hide_t_ms and hide_lead_in_s become sample counts, and a T offset between samples a sample, by rounding half
    away from zero, not by truncation."""
    from oset.ecg.rhythm.atrial_activity_12lead import _hidden_mask

    m = _hidden_mask(_hidden_mask_view(), {"hide_t_ms": HIDE_T_MS, "hide_lead_in_s": HIDE_LEAD_IN_S, "hide_pre_ms": 0.0})
    runs = np.flatnonzero(np.diff(np.concatenate([[0], m.astype(int), [0]])))
    starts, ends = runs[::2], runs[1::2]
    assert starts[0] == QRS_ONSET_SAMPLE and ends[0] - starts[0] == HIDE_T_SAMPLES
    assert starts[1] == NO_ONSET_R_PEAK_SAMPLE - HIDE_LEAD_IN_SAMPLES and ends[1] == T_OFFSET_SAMPLE


FRACTIONAL_P_BEAT = 1           # the synthetic beat given a fractional P onset
FRACTIONAL_P_PART = 0.6         # samples: the fraction of that P onset (as 100.6), which rounds up


def test_fractional_p_onset_one_index(runs):
    """A P onset between samples (here one sample less 0.4, as 100.6) is the same sample among the atrial events and
    in beat_p (rounded half away from zero, not truncated)."""
    _, full, _, fs = runs["synthetic"]
    d = copy.deepcopy(full["delineation"])
    beat = d["named_points"]["beats"][FRACTIONAL_P_BEAT]
    whole = beat["p_onset"]
    beat["p_onset"] = whole - 1 + FRACTIONAL_P_PART
    a = atrial_activity_12lead(d, fs, pacing=full["pacing"])
    k = list(a["beat_p"]["beat"]).index(FRACTIONAL_P_BEAT)
    assert a["beat_p"]["onset"][k] == mround(beat["p_onset"]) == whole
    assert whole in a["events"]["onset"] and whole in a["candidates"]["onset"]


# ------------------------------------------------------------------ fixes after step 3b (items 161-165)
FLAT_WINDOW_MS = 300.0          # ms: flat_window_ms, 77 samples = 299.26 ms at NONINTEGER_FS_HZ
FLAT_WINDOW_SAMPLES = 77        # samples: FLAT_WINDOW_MS at NONINTEGER_FS_HZ, rounded
FLAT_WINDOWS = 3                # flat windows made in one lead
FLAT_FIRST_WINDOW = 4           # the first of them (0-based window number)
PARTIAL_MIN_S = 0.8995          # s: between 3 x 0.29926 s (the windows used) and 3 x 0.3 s (the nominal windows)
FLAT_LEVEL_UV = 40.0            # uV: the level of the flat stretch


def test_sqi_partial_flat_time_in_samples(runs):
    """The flat time of a lead is its flat windows times the window in whole samples: at 257.3 Hz a window of 300 ms
    is 77 samples, 299.26 ms, so three flat windows are 0.8978 s, below a partial_min_s of 0.8995 s (three nominal
    windows, 0.9 s, would reach it)."""
    from oset.sqi.sqi_flat_segments import sqi_flat_segments

    _, full, x, fs = runs["synthetic"]
    assert fs == NONINTEGER_FS_HZ and mround(FLAT_WINDOW_MS * fs / 1000.0) == FLAT_WINDOW_SAMPLES
    flat0, _ = sqi_flat_segments(x, fs, FLAT_WINDOW_MS)
    lead = int(np.flatnonzero(~flat0.any(axis=1))[0])        # a lead without flat windows
    xf = np.asarray(x, float).copy()
    lo = FLAT_FIRST_WINDOW * FLAT_WINDOW_SAMPLES
    xf[lead, lo:lo + FLAT_WINDOWS * FLAT_WINDOW_SAMPLES] = FLAT_LEVEL_UV
    flat, _ = sqi_flat_segments(xf, fs, FLAT_WINDOW_MS)
    assert flat[lead].sum() == FLAT_WINDOWS
    assert FLAT_WINDOWS * FLAT_WINDOW_SAMPLES / fs < PARTIAL_MIN_S <= FLAT_WINDOWS * FLAT_WINDOW_MS / 1000.0
    # no mains notch: the step into the flat stretch would make the notch ring over the first flat windows
    q = sqi_ecg_12lead(xf, fs, full["delineation"], LEADS, flat_window_ms=FLAT_WINDOW_MS, partial_min_s=PARTIAL_MIN_S,
                       mains_hz=())
    assert q["present"][lead] and q["partial"][lead] is False
    q = sqi_ecg_12lead(xf, fs, full["delineation"], LEADS, flat_window_ms=FLAT_WINDOW_MS,
                       partial_min_s=FLAT_WINDOWS * FLAT_WINDOW_SAMPLES / fs, mains_hz=())
    assert q["partial"][lead] is True


MAINS_LEAD = "V3"               # the lead replaced by mains hum alone
MAINS_HZ = 50.0                 # Hz
MAINS_UV = 30.0                 # uV: hum amplitude, a 60 uV range (flat_range_uv is 10 uV)
MAINS_PHASE_RAD = 0.3           # rad


def test_sqi_mains_only_lead_is_flat(runs):
    """A disconnected lead that picks up only mains hum is flat (not present): flatness is measured with the mains
    notched. Without the notch (mains_hz=()) the hum's range keeps every window from being flat."""
    _, full, x, fs = runs["ecg_0006"]
    xm = np.asarray(x, float).copy()
    k = LEADS.index(MAINS_LEAD)
    t = np.arange(xm.shape[1]) / fs
    xm[k] = MAINS_UV * np.sin(2 * np.pi * MAINS_HZ * t + MAINS_PHASE_RAD)
    q = sqi_ecg_12lead(xm, fs, full["delineation"], LEADS)
    assert q["present"][k] is False
    assert all(q["present"][i] for i in range(len(LEADS)) if i != k)
    q = sqi_ecg_12lead(xm, fs, full["delineation"], LEADS, mains_hz=())
    assert q["present"][k] is True and q["flat_frac"][k] == 0.0


ALL_PRECORDIAL = 6              # count: V1-V6 passed with every precordial lead present
LEADING_RUN = 4                 # count: V1-V4 passed with V5 missing


def test_transition_leads_by_position(runs, monkeypatch):
    """precordial_transition reads its inputs as V1, V2, ... by position: with V5 missing it gets V1-V4, never V6 in
    the place of V5."""
    import importlib

    from oset.ecg.delineation import ecg_delineate_12lead

    mod = importlib.import_module("oset.ecg.morphology.ecg_morphology_qrs_12lead")

    seen = []
    real = mod.precordial_transition

    def spy(r, s, params=None):
        seen.append(len(r))
        return real(r, s, params)

    monkeypatch.setattr(mod, "precordial_transition", spy)
    _, full, x, fs = runs["ecg_0006"]
    mod.ecg_morphology_qrs_12lead(full["delineation"], fs)
    keep = [i for i, lead in enumerate(LEADS) if lead != "V5"]
    d = ecg_delineate_12lead(np.asarray(x)[keep], fs, [LEADS[i] for i in keep])
    out = mod.ecg_morphology_qrs_12lead(d, fs)
    assert seen == [ALL_PRECORDIAL, LEADING_RUN] and out["qrs_transition"] is not None


GLOBAL_T_PEAK_BEFORE_END = 0.3  # samples: the global T peak this far before the end of the average beat (rounds past it)
GLOBAL_T_PEAK_INSIDE = 0.6      # samples: this far before the end it rounds to the last sample


def _st_t_global_t_peak(full, fs, before_end):
    d = copy.deepcopy(full["delineation"])
    n = np.asarray(d["avg_beat"]).shape[1]
    named = d["named_points"]
    for key in ("own", "global"):
        if named.get(key):
            named[key]["t_peak"] = n - before_end
    for pts in named["leads"]:
        pts.pop("t_peak", None)     # not delineated (a None T peak is a T wave delivered as absent)
    return n, ecg_morphology_st_t_12lead(d, fs, tall_t_uv=0.0)


def test_st_t_global_t_peak_at_window_end(runs):
    """A global T peak in the last half sample of the average beat rounds to one past its end: it is not used for the
    height of a lead without its own T peak (it raised IndexError); 0.6 samples before the end it is the last
    sample, and used."""
    _, full, _, fs = runs["ecg_0006"]
    n, edge = _st_t_global_t_peak(full, fs, GLOBAL_T_PEAK_BEFORE_END)
    assert mround(n - GLOBAL_T_PEAK_BEFORE_END) == n and mround(n - GLOBAL_T_PEAK_INSIDE) == n - 1
    _, inside = _st_t_global_t_peak(full, fs, GLOBAL_T_PEAK_INSIDE)
    measured = [i for i, t in enumerate(inside["tall_T"]) if t is not None]
    assert measured and all(edge["tall_T"][i] is None for i in measured)


STUB_FS_HZ = 500.0              # Hz: the sampling rate of the slice stubs
STUB_SAMPLES = 400              # samples: the record (or average beat) of the slice stubs
LEAD_IN_S = 0.1                 # s: hide_lead_in_s of the negative-end stub, 50 samples
SHORT_HIDE_T_MS = 40.0          # ms: hide_t_ms of the negative-end stub, 20 samples
EARLY_R_PEAK_SAMPLE = 10        # samples: an R peak this close to the record start
BEFORE_START = (-30, -12)       # samples: a QRS or P wave wholly before the record start
RAMP_UV = (-100.0, 300.0)       # uV: the first and last value of the stub ramp
P_AXIS_BEATS = 3                # beats with a P wave before the record (the P axis needs three)
TDP_BEATS = 6                   # beats of the torsades stub (tdp_min_beats is 5)
TDP_QRS = (100.0, 140.0)        # samples: the QRS of the other beats of the torsades stub
TDP_PARAMS = {"tdp_min_beats": 5, "tdp_modulation": 2.0}     # the defaults of rhythm_analysis_12lead
ACROSS_START = (-5, 20)         # samples: a P wave that starts before the window and ends inside it


def _stub_signal():
    """A ramp, so that every slice has a different sum (a wrapped slice would be noticed)."""
    return np.linspace(*RAMP_UV, STUB_SAMPLES)


def test_hidden_mask_negative_end():
    """A beat at the record start without QRS onset or T offset can end before sample 0: it hides nothing (the
    negative end counted from the record's end and hid nearly all of it)."""
    from types import SimpleNamespace

    from oset.ecg.rhythm.atrial_activity_12lead import _hidden_mask

    v = SimpleNamespace(signals=np.zeros((1, STUB_SAMPLES)), fs=STUB_FS_HZ,
                        beats=[{"r_peak": EARLY_R_PEAK_SAMPLE, "points": {}}])
    p = {"hide_t_ms": SHORT_HIDE_T_MS, "hide_lead_in_s": LEAD_IN_S, "hide_pre_ms": 0.0}
    assert EARLY_R_PEAK_SAMPLE - LEAD_IN_S * STUB_FS_HZ + SHORT_HIDE_T_MS * STUB_FS_HZ / 1000.0 < 0
    assert not _hidden_mask(v, p).any()


def _stub_view(**kw):
    from types import SimpleNamespace

    x = _stub_signal()
    sig = {"I": x, "aVF": 2.0 * x}
    return SimpleNamespace(leads=("I", "aVF"), signals=np.vstack([sig["I"], sig["aVF"]]), fs=STUB_FS_HZ,
                           lead=lambda name: sig[name], **kw)


def test_rhythm_slices_clipped_at_start():
    """The sample slices of rhythm_analysis_12lead start no earlier than sample 0: a QRS wholly before the record has
    no axis and no amplitude (it was read from the record's end); a P wave across the start of the average beat is
    measured from sample 0 (it gave an empty slice)."""
    from oset.ecg.rhythm.rhythm_analysis_12lead import _frontal_axis, _p_amplitude_avf, _twisting

    v = _stub_view()
    assert _frontal_axis(v, *BEFORE_START) is None
    on = np.array([BEFORE_START[0]] + [TDP_QRS[0]] * (TDP_BEATS - 1))
    off = np.array([BEFORE_START[1]] + [TDP_QRS[1]] * (TDP_BEATS - 1))
    assert _twisting(v, list(range(TDP_BEATS)), on, off, TDP_PARAMS) is False
    x = _stub_signal()
    va = _stub_view(avg={"aVF": x}, detection_points={"p_onset": ACROSS_START[0], "p_offset": ACROSS_START[1]})
    s = x[:ACROSS_START[1] + 1] - x[0]
    assert _p_amplitude_avf(va) == (float(s.max()), float(-s.min()))


P_AXIS_VARY_DEG = 30.0          # deg: the P-axis range threshold (any value: no axis is measured)


def test_atrial_slices_clipped_at_start():
    """The P waves of atrial_activity_12lead start no earlier than sample 0: P waves wholly before the record give no
    P axis (they were read from the record's end)."""
    from oset.ecg.rhythm.atrial_activity_12lead import _p_axis_varies

    beats = [{"r_peak": 0, "points": {"p_onset": BEFORE_START[0], "p_offset": BEFORE_START[1]}}] * P_AXIS_BEATS
    p = {"p_axis_vary_deg": P_AXIS_VARY_DEG, "p_axis_percentiles": (10, 90), "min_atrial_events": 3}
    assert _p_axis_varies(_stub_view(beats=beats), "discrete_p", p) is None


P_SEARCH_PARAMS = {"local_p_noise_k": 1.0, "local_p_mask_guard_s": 0.0, "abs_th_uv": 0.0, "local_p_onset_frac": 0.5,
                   "local_p_onset_max_s": 0.1}     # unitless, s, uV, unitless, s: permissive, so only the window decides


def test_beat_classify_p_search_before_start():
    """The local P-wave search of beat_classify_12lead keeps its window inside the record: a window before sample 0
    finds nothing."""
    from oset.ecg._detections_12lead import local_p_search

    a = {"params": P_SEARCH_PARAMS,
         "info": {"envelope": np.abs(np.sin(np.arange(STUB_SAMPLES))), "noise": 0.0},
         "mask": np.zeros(STUB_SAMPLES, bool)}
    assert local_p_search(a, *BEFORE_START, STUB_FS_HZ) is None


ALL_FLAT_RANGE_UV = 1e6     # uV: a flat-window range every window meets: the quality map marks no lead present


def test_no_lead_present_no_usable_beat(runs):
    """With a quality map in which no lead is present, no beat is usable (ecg-diagnosis RQ-953, option (b)); without
    a quality map every lead counts as present. The consumers of the usable flags still run: the rhythm analysis
    finds no T-wave alternans stretch (not measured, None) and keeps its rhythm."""
    _, out, x, fs = runs["ecg_0006"]
    d = out["delineation"]
    q = sqi_ecg_12lead(x, fs, d, LEADS, pacing=out["pacing"], flat_range_uv=ALL_FLAT_RANGE_UV)
    assert not any(q["present"])
    kw = {"atrial": out["atrial"], "pacing": out["pacing"]}
    b = beat_classify_12lead(x, fs, d, LEADS, quality=q, **kw)
    assert len(b["usable"]) == len(b["beat_class"]) > 0 and not any(b["usable"])
    assert b["beat_class"] == out["beats"]["beat_class"]       # the classes do not depend on the quality map
    assert beat_classify_12lead(x, fs, d, LEADS, **kw)["usable"] == out["beats"]["usable"]
    r = rhythm_analysis_12lead(d, fs, atrial=out["atrial"], beats=b)
    assert r["rhythm"] == out["rhythm"]["rhythm"] and r["T_wave_alternans"] is None     # not measured


ARTIFACT_HZ = 30.0          # Hz: a sine of 30 cycles per second, above the 16 strokes per second of the artifact test
ARTIFACT_UV = 500.0         # uV: its amplitude, each excursion above the 100 uV stroke
AUGMENTED_ONLY = ("aVR", "aVL", "aVF")  # present leads none of which is independent


def test_no_independent_lead_present_share_over_present_leads(runs):
    """With leads present but none of the independent ones (I, II, V1-V6), the artifact share is taken over the
    present leads, derived ones included (ecg-diagnosis RQ-955, option (c)): with artifact in every lead, only aVR,
    aVL and aVF present gives no usable beat, as every lead present or no quality map does; without artifact every
    beat stays usable. With an independent lead present, the derived leads do not count, as before."""
    _, out, x, fs = runs["ecg_0006"]
    d = out["delineation"]
    t = np.arange(x.shape[1]) / fs
    sine = ARTIFACT_UV * np.sin(2 * np.pi * ARTIFACT_HZ * t)
    xa = x + sine
    kw = {"atrial": out["atrial"], "pacing": out["pacing"]}
    nb = len(out["beats"]["usable"])
    assert all(beat_classify_12lead(x, fs, d, LEADS, **kw)["usable"])
    assert beat_classify_12lead(xa, fs, d, LEADS, **kw)["usable"] == [False] * nb
    every = {"present": [True] * len(LEADS)}
    assert beat_classify_12lead(xa, fs, d, LEADS, quality=every, **kw)["usable"] == [False] * nb
    augmented = {"present": [lead in AUGMENTED_ONLY for lead in LEADS]}
    assert beat_classify_12lead(xa, fs, d, LEADS, quality=augmented, **kw)["usable"] == [False] * nb
    assert beat_classify_12lead(x, fs, d, LEADS, quality=augmented, **kw)["usable"] == [True] * nb
    # artifact in the derived leads only: with lead I present as well, the share is over lead I alone
    derived = np.array([lead in AUGMENTED_ONLY for lead in LEADS])
    xd = x + np.where(derived[:, None], sine, 0.0)
    with_i = {"present": [lead in AUGMENTED_ONLY or lead == "I" for lead in LEADS]}
    assert beat_classify_12lead(xd, fs, d, LEADS, quality=with_i, **kw)["usable"] == [True] * nb
    assert beat_classify_12lead(xd, fs, d, LEADS, quality=augmented, **kw)["usable"] == [False] * nb
