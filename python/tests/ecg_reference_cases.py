"""Reference cases of the ECG analysis functions from the ecg-diagnosis project (2026): the harness.

Each case is a deterministic call: the inputs are sample records of datasets/sample-data (ecg_0006, a PTB-XL 12-lead
ECG at 500 Hz, and record ecg_0007 of the PTB database at 1 kHz), signals derived from them (pacemaker spikes added
at known samples) and synthetic signals; the inputs of the later steps of the chain (filtering, R peaks, beat
clusters, average beats, their points, QRS-T cancellation, atrial events) are the outputs of the earlier functions,
as in a 12-lead analysis.

API (stable: the later migration steps use the same harness):
    MODULES            function name -> the oset module that defines it.
    RESOLVE(name)      the function itself; replaced by a generator to run the cases on another implementation.
    fn(name)           RESOLVE(name), wrapped so that run_case records the first call of the case's function.
    cases()            [(function, case name, thunk)]: every case of every function; a thunk takes no argument.
    run_case(func, thunk) -> (output, call)
                       runs the thunk and returns its output and the call of `func` that produced it, (args list,
                       kwargs dict), deep-copied before the call; None when the thunk returns None without calling
                       `func`. The calls made while building the shared inputs (record, synthetic, chain, atrial;
                       cached) are not recorded, and the output must be the output of the recorded call itself, so
                       every case calls its function directly with the chain's values.
    recording(name, f) the wrapper of fn, for other cases modules that share run_case.
    INDEX_ARGS, INDEX_OUTPUTS, index_map()
                       which inputs and outputs are 0-based indexes (grammar and kinds at the tables), exported to
                       tests/reference/python_data/index_map.json.
tests/reference/make_python_reference.py stores every case (output and call) in
tests/reference/python_data/<function>/<case>.mat (format: stored_reference.py); python/tests/unit/
test_stored_references.py compares the functions with the stored outputs and repeats every stored call from the
file alone. A harness in another language reads the files, applies the index map to the stored args and kwargs
(MATLAB: +1), calls its port and compares the output with the stored one (index map applied to it as well).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import copy
import functools
import importlib
import inspect
from pathlib import Path

import numpy as np
import scipy.io as sio

SAMPLES = Path(__file__).resolve().parents[2] / "datasets" / "sample-data"
LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")
SV_LEADS = (0, 1, 6, 7, 8, 9, 10, 11)        # rows of the eight independent leads I, II, V1-V6
UV_PER_MV = 1000.0                           # uV per mV
AVG_PRE_MS, AVG_POST_MS = 500.0, 700.0       # ms: average-beat window before and after the R peak
PACE_LEAD_MS = 40.0                          # ms: a synthetic ventricular pacemaker spike precedes the R peak by this
PACE_UV = 3000.0                             # uV: amplitude of the synthetic spikes
NONINTEGER_FS = 257.3                        # Hz: sampling frequency of the synthetic non-integer-fs signal
LBBB_FS = 500.0                              # Hz: sampling frequency of the synthetic LBBB-like ECG
LBBB_S = 10.0                                # s: its length
LBBB_RR_S = 0.9                              # s: its RR interval
LBBB_FIRST_R_S = 0.5                         # s: its first R peak
LBBB_R_UV = 1200.0                           # uV: amplitude of its broad, plateau-topped R wave
LBBB_R_HALF_S = 0.04                         # s: half-width of that R wave (a flat top of about 60 ms)
LBBB_R_ORDER = 6                             # exponent of the flat-topped pulse exp(-|t / half|^order)
#: (center s from the R peak, width s, amplitude uV) of its Gaussian P wave and its discordant T wave
LBBB_WAVES = ((-0.2, 0.022, 100.0), (0.30, 0.05, -350.0))
#: unitless: gain of each of the 12 leads (R positive in I, aVL, V5, V6; QS in V1-V3, as in LBBB)
LBBB_GAINS = (1.0, 0.6, -0.4, -0.8, 0.9, 0.1, -0.9, -0.7, -0.3, 0.5, 1.0, 1.1)
LBBB_NOISE_UV = 8.0                          # uV: SD of the white noise
AVB_PP_S = 0.8                               # s: P-P interval of the synthetic second-degree AV block
AVB_FIRST_P_S = 0.3                          # s: its first P wave
AVB_PR_S = 0.18                              # s: its PR interval (P peak to R peak)
AVB_BLOCKED_EVERY = 4                        # every 4th P wave is not conducted (a dropped QRS)
AVB_P_UV, AVB_P_WIDTH_S = 150.0, 0.022       # uV, s: amplitude and width of its Gaussian P wave

# function name -> module of oset that defines it
MODULES = {
    "peak_det_gap_search": "oset.ecg.peak_detection", "peak_det_refine_multilead": "oset.ecg.peak_detection",
    "peak_det_reject_low_energy": "oset.ecg.peak_detection",
    "atrial_peak_detect": "oset.ecg.rhythm", "qrst_cancel_template": "oset.ecg.rhythm",
    "atrial_activity_spectrum": "oset.ecg.rhythm", "atrial_event_select": "oset.ecg.rhythm",
    "atrial_rhythm_march": "oset.ecg.rhythm", "av_conduction_pattern": "oset.ecg.rhythm",
    "beat_class_rhythm": "oset.ecg.rhythm",
    "masked_lag_correlation": "oset.generic.statistics",
    "avg_beat_multilead": "oset.ecg.beats", "avg_beat_trimmed_multilead": "oset.ecg.beats",
    "beat_clustering_correlation": "oset.ecg.beats", "beat_select_similar": "oset.ecg.beats",
    "wave_synchrony_index": "oset.ecg.beats",
    "t_wave_alternans_index": "oset.ecg.features", "ecg_frontal_axis": "oset.ecg.features",
    "vcg_plane_angle": "oset.ecg.features", "vcg_rotation_index": "oset.ecg.features",
    "vcg_spatial_velocity": "oset.ecg.features", "vcg_mean_spatial_velocity": "oset.ecg.features",
    "vcg_magnitude": "oset.ecg.features", "vcg_max_vector": "oset.ecg.features",
    "vcg_mean_vector": "oset.ecg.features",
    "ecg_delineate_avg_beat": "oset.ecg.delineation", "ecg_beat_points_template": "oset.ecg.delineation",
    "ecg_wave_components_nsca": "oset.ecg.delineation", "half_gaussian_bounds": "oset.ecg.delineation",
    "st_level_model": "oset.ecg.features", "ecg_delineate_wavedet": "oset.ecg.delineation",
    "envelope_poly_peak": "oset.ecg.delineation", "model_curve": "oset.ecg.delineation",
    "segment_line": "oset.ecg.delineation", "tangent_baseline_bound": "oset.ecg.delineation",
    "epsilon_wave_detect": "oset.ecg.morphology", "p_wave_notches": "oset.ecg.morphology",
    "precordial_transition": "oset.ecg.morphology", "qrs_delta_wave": "oset.ecg.morphology",
    "qrs_wave_segments": "oset.ecg.morphology", "rs_interval": "oset.ecg.morphology",
    "st_segment_shape": "oset.ecg.morphology", "t_wave_morphology": "oset.ecg.morphology",
    "terminal_qrs_notch_slur": "oset.ecg.morphology", "wave_notches": "oset.ecg.morphology",
    "pace_spike_classify": "oset.ecg.pacing", "pace_spike_detect": "oset.ecg.pacing",
    "pace_spike_remove": "oset.ecg.pacing",
    "vcg_construction": "oset.ecg.modeling",
    "baseline_knot_lines": "oset.generic.filters",
    "ecg_prefilter_diagnostic": "oset.ecg.denoising",
    "sqi_baseline_slope": "oset.sqi", "sqi_beat_snr": "oset.sqi", "sqi_flat_segments": "oset.sqi",
    "sqi_stroke_count": "oset.sqi",
    "ecg_delineate_12lead": "oset.ecg.delineation", "ecg_delineate_per_beat_median": "oset.ecg.delineation",
    "ecg_delineate_fusion_bayes": "oset.ecg.delineation", "ecg_delineate_fusion_bayes_fit": "oset.ecg.delineation",
    "ecg_features_12lead": "oset.ecg.features",
    "pacing_analysis_12lead": "oset.ecg.pacing", "sqi_ecg_12lead": "oset.sqi",
    "atrial_activity_12lead": "oset.ecg.rhythm", "beat_classify_12lead": "oset.ecg.beats",
    "rhythm_analysis_12lead": "oset.ecg.rhythm", "ecg_morphology_p_12lead": "oset.ecg.morphology",
    "ecg_morphology_qrs_12lead": "oset.ecg.morphology", "ecg_morphology_st_t_12lead": "oset.ecg.morphology",
    "fusion_blue": "oset.generic.statistics", "fusion_blue_fit": "oset.generic.statistics",
    "fusion_blue_load": "oset.generic.statistics",
}


# ------------------------------------------------------------------------------------------------- index map
# Which inputs and outputs are 0-based indexes, for a harness in a 1-based language (MATLAB adds 1). Exported to
# tests/reference/python_data/index_map.json by the generator. Every function of MODULES has an entry (empty when it
# takes and returns no index); the entries were read from each function's docstring and code.
#
# Location grammar: a path of segments joined by "/". In INDEX_ARGS the first segment is the argument (its 0-based
# position in "args", its name in "kwargs"; a parameter appears under both, so that either way of passing it is
# covered); in INDEX_OUTPUTS the path starts at the output ("" is the whole output; a tuple output's elements are
# "0", "1", ...). Further segments are a dict key, a list or tuple position, or "*" (every element of a list, every
# value of a dict); a position also selects an element of a 1-D array (e.g. t0 of a reference line (v0, t0, slope)).
# Every numeric leaf at the location (scalar, array, list element, dict value) is an index; None, NaN and absent
# keys stay as they are. An entry may also hold "conditions": {location: {"param": name, "equals": value} or
# {"param": name, "not": value}, "default": value}: the location is an index only when the parameter's value in the
# call (its default when the call does not pass it) equals, or differs from, the value.
# Kinds: "sample" (default): a sample index, possibly fractional, +1; "position": an index into another array (a
# beat, a lead row, an event, a cluster), +1, and -1 (none) becomes NaN; "line": a (slope per sample, value at
# sample 0) pair, whose value at the 1-based sample 0 is value - slope. An exclusive end (Python half-open range) is
# the 1-based inclusive end unchanged and is not listed. The kinds other than "sample" are in "kinds" (args, keyed
# by the location as in "args" and "kwargs", positions as strings) or are the value of INDEX_OUTPUTS.
def _ix(args=(), kwargs=(), conditions=None, **kinds):
    out = {"args": list(args), "kwargs": list(kwargs), "kinds": {k.replace("__", "/"): v for k, v in kinds.items()}}
    if conditions:
        out["conditions"] = conditions
    return out


_POINTS_WAVEDET = ("Pon", "P", "Pprima", "Poff", "QRSon", "Q", "R", "S", "Rprima", "QRSoff", "Ton", "T", "Tprima",
                   "Toff")
# the sample points of a delineation (the output of ecg_delineate_12lead) and of the detector outputs that the later
# detectors take (step 3b); a location is relative to the argument
_DELINEATION_SAMPLES = ("r_peaks", "incomplete_beats", "avg_center", *(f"{k}/*" for k in (
    "global_points", "own_points", "global_points_multilead", "global_points_extremes", "lead_points", "beat_points")),
    *(f"named_points/{k}/*" for k in ("global", "own", "multilead", "extremes")), "named_points/leads/*/*",
    "named_points/beats/*/*", "info/pace_spikes", "info/pace_spike_ends", "info/clusters/*/points/*")
_DELINEATION_POSITIONS = ("avg_beats_used", "beat_labels")
_PACING_SAMPLES = ("pace_spikes", "spike_extent")
_PACING_POSITIONS = ("spike_beat",)
_ATRIAL_SAMPLES = ("p_waves", "events/onset", "candidates/onset", "beat_p/onset", "beat_p/peak", "march/grid",
                   "march/times", "analysis/peaks", "analysis/info/onset", "analysis/info/offset",
                   "analysis/template_points")
_ATRIAL_POSITIONS = ("beat_p/beat", "march/event", "analysis/rows")
_BEATS_SAMPLES = ("qrs_onset", "qrs_offset")


def _ix_detector(params, **inputs):
    """The INDEX_ARGS entry of a step-3b detector: ``params`` its parameter names in signature order; ``inputs``
    {parameter: (sample locations, position locations)} of the delineation and detector outputs it takes."""
    args, kwargs, kinds = [], [], {}
    for name, (samples, positions) in inputs.items():
        pos = params.index(name)
        for loc in (*samples, *positions):
            args.append(f"{pos}/{loc}")
            kwargs.append(f"{name}/{loc}")
        for loc in positions:
            kinds[f"{pos}/{loc}"] = kinds[f"{name}/{loc}"] = "position"
    return {"args": args, "kwargs": kwargs, "kinds": kinds}


_DL = (_DELINEATION_SAMPLES, _DELINEATION_POSITIONS)


def _ix_features():
    """The INDEX_ARGS entry of ecg_features_12lead: the given delineation and atrial events (positions from the
    signature)."""
    from oset.ecg.features.ecg_features_12lead import ecg_features_12lead
    params = list(inspect.signature(ecg_features_12lead).parameters)
    out = _ix_detector(params, delineation=_DL)
    out["args"].append(params.index("atrial_peaks"))
    out["kwargs"].append("atrial_peaks")
    return out
_PACING = (_PACING_SAMPLES, _PACING_POSITIONS)
_ATRIAL = (_ATRIAL_SAMPLES, _ATRIAL_POSITIONS)
_BEATS_POSITIONS = ("premature_p_found",)
_BEATS = (_BEATS_SAMPLES, _BEATS_POSITIONS)
INDEX_ARGS = {
    "peak_det_gap_search": _ix([2], ["peaks"]),
    "peak_det_refine_multilead": _ix([2], ["peaks"]),
    "peak_det_reject_low_energy": _ix([2], ["peaks"]),
    "atrial_peak_detect": _ix([3, 5], ["ref_peaks", "template_points"]),
    "qrst_cancel_template": _ix([2, 3, 4, 5, 6, 7], ["positions", "labels", "qrs_onsets", "qrs_offsets", "t_offsets",
                                                     "next_p_onsets"], **{"3": "position", "labels": "position"}),
    "atrial_activity_spectrum": _ix(),
    "atrial_event_select": _ix([0, 2, 3, 4, 5], ["onsets", "beat_of", "qrs_onset", "qrs_offset", "t_offset"],
                               **{"2": "position", "beat_of": "position"}),
    "atrial_rhythm_march": _ix([0], ["times"]),
    "av_conduction_pattern": _ix([0, 1], ["p_onsets", "qrs_onsets"]),
    "beat_class_rhythm": _ix([0], ["r_peaks"]),
    "masked_lag_correlation": _ix(),
    "avg_beat_multilead": _ix([1], ["peaks"]),
    "avg_beat_trimmed_multilead": _ix([1], ["peaks"]),
    "beat_clustering_correlation": _ix([2], ["peaks"]),
    "beat_select_similar": _ix([1], ["positions"]),
    "wave_synchrony_index": _ix([1, 3, 4, 5], ["positions", "center", "onset", "offset"]),
    "t_wave_alternans_index": _ix([2, 3, 4], ["qrs_onsets", "t_onsets", "t_offsets"]),
    "ecg_frontal_axis": _ix(),
    "vcg_plane_angle": _ix(),
    "vcg_rotation_index": _ix([1, 2], ["start", "stop"]),
    "vcg_spatial_velocity": _ix(),
    "vcg_mean_spatial_velocity": _ix([2, 3], ["start", "stop"]),
    "vcg_magnitude": _ix(),
    "vcg_max_vector": _ix([1, 2], ["start", "stop"]),
    "vcg_mean_vector": _ix([1, 2], ["start", "stop"]),
    "ecg_delineate_avg_beat": _ix([2, "4/p_curve_leads", "4/t_curve_leads", 5],
                                  ["r_index", "params/p_curve_leads", "params/t_curve_leads", "sv_leads"],
                                  **{"4__p_curve_leads": "position", "4__t_curve_leads": "position", "5": "position",
                                     "params__p_curve_leads": "position", "params__t_curve_leads": "position",
                                     "sv_leads": "position"}),
    "ecg_beat_points_template": _ix([2, 4, "5/*"], ["positions", "center", "template_points/*"]),
    "ecg_wave_components_nsca": _ix([1], ["r_peaks"]),
    "half_gaussian_bounds": _ix([2, 3, 4], ["peak", "a", "b"]),
    "st_level_model": _ix([2, 3, 4, 5], ["qrs_onset", "j", "t_onset", "p_offset"]),
    "ecg_delineate_wavedet": _ix([2, "3/slr_leads", 4], ["ecg_rpeaks_index", "params/slr_leads", "leads"],
                                 **{"3__slr_leads": "position", "4": "position", "params__slr_leads": "position",
                                    "leads": "position"}),
    "envelope_poly_peak": _ix([1, 2], ["a", "b"]),
    "model_curve": _ix(["2/onset", "2/offset", "2/c_left", "2/c_right", "4/0", "4/1"],
                       ["hg/onset", "hg/offset", "hg/c_left", "hg/c_right", "poly/0", "poly/1"]),
    "segment_line": _ix([1, 2], ["a", "b"]),
    "tangent_baseline_bound": _ix([2, 3, 4, 8], ["peak", "a", "b", "line"], **{"8": "line", "line": "line"}),
    "epsilon_wave_detect": _ix([2, 4], ["qrs_offset", "st_end"]),  # st_end: keyword-only
    "p_wave_notches": _ix([2, 3], ["p_onset", "p_offset"]),
    "precordial_transition": _ix(),
    "qrs_delta_wave": _ix([2, 3], ["qrs_onset", "qrs_offset"]),
    "qrs_wave_segments": _ix([2, 3], ["qrs_onset", "qrs_offset"]),
    "rs_interval": _ix(["0/*/start", "0/*/end", "0/*/peak", 1], ["waves/*/start", "waves/*/end", "waves/*/peak",
                                                                 "qrs_onset"]),
    "st_segment_shape": _ix([2, 4, 5], ["j_index", "st_end", "t_peak"]),  # st_end, t_peak: keyword-only
    "t_wave_morphology": _ix([2, 3, 4, 7], ["t_start", "t_peak", "t_offset", "u_peak"]),  # u_peak: keyword-only
    "terminal_qrs_notch_slur": _ix([2, 3], ["qrs_onset", "qrs_offset"]),
    "wave_notches": _ix([2, 3], ["start", "end"]),
    "pace_spike_classify": _ix([0, 1, 3], ["spikes", "r_peaks", "qrs_onsets"]),
    "pace_spike_detect": _ix(),
    "pace_spike_remove": _ix([1, 4], ["spikes", "extent"]),
    "vcg_construction": _ix(),
    "baseline_knot_lines": _ix([1], ["knots"]),
    "ecg_prefilter_diagnostic": _ix(),
    "sqi_baseline_slope": _ix(),
    "sqi_beat_snr": _ix([1], ["peaks"]),
    "sqi_flat_segments": _ix(),
    "sqi_stroke_count": _ix(),
    "ecg_delineate_12lead": _ix(),
    # the given average-beat delineation (avg_delineation) holds 0-based samples of the average-beat axis
    "ecg_delineate_per_beat_median": _ix(
        [2, 4, 7, "9/global/*", "9/global_extremes/*", "9/leads/*/*", "9/curves/t_search_end"],
        ["r_index", "positions", "sv_leads", "avg_delineation/global/*", "avg_delineation/global_extremes/*",
         "avg_delineation/leads/*/*", "avg_delineation/curves/t_search_end"],
        **{"7": "position", "sv_leads": "position"}),
    "ecg_delineate_fusion_bayes": _ix(),
    "ecg_delineate_fusion_bayes_fit": _ix(),
    "fusion_blue": _ix(), "fusion_blue_fit": _ix(), "fusion_blue_load": _ix(),
    "pacing_analysis_12lead": _ix_detector(["ecg", "fs", "delineation"], delineation=_DL),
    "sqi_ecg_12lead": _ix_detector(["ecg", "fs", "delineation", "lead_names", "pacing"], delineation=_DL,
                                   pacing=_PACING),
    "atrial_activity_12lead": _ix_detector(["delineation", "fs", "pacing"], delineation=_DL, pacing=_PACING),
    "beat_classify_12lead": _ix_detector(["ecg", "fs", "delineation", "lead_names", "atrial", "pacing", "quality"],
                                         delineation=_DL, atrial=_ATRIAL, pacing=_PACING),
    "rhythm_analysis_12lead": _ix_detector(["delineation", "fs", "atrial", "beats"], delineation=_DL,
                                           atrial=_ATRIAL, beats=_BEATS),
    "ecg_morphology_p_12lead": _ix_detector(["delineation"], delineation=_DL),
    "ecg_morphology_qrs_12lead": _ix_detector(["delineation"], delineation=_DL),
    "ecg_morphology_st_t_12lead": _ix_detector(["delineation"], delineation=_DL),
    # the given delineation (keyword) holds samples, and so do the given atrial events
    "ecg_features_12lead": _ix_features(),
}

#: the points of every beat before the per-beat median merges them (average-beat axis); beats: indexes of beats
_PER_BEAT_POINTS = {
    "per_beat_points/beats": "position",
    **{f"per_beat_points/{k}": "sample" for k in ("global", "leads", "average/global/*", "average/global_extremes/*",
                                                  "average/leads/*/*")}}
_NOTCH_PATHS = ("notches/*/index", "notches/*/peaks/*")
INDEX_OUTPUTS = {
    "peak_det_gap_search": {"0": "sample", "1": "sample"},
    "peak_det_refine_multilead": {"0": "sample"},
    "peak_det_reject_low_energy": {"0": "sample", "1": "sample"},
    "atrial_peak_detect": {"0": "sample", "1/onset": "sample", "1/offset": "sample"},
    "qrst_cancel_template": {"2/*/0": "sample"},         # (start, end): end exclusive
    "atrial_activity_spectrum": {},
    "atrial_event_select": {"2": "position"},
    "atrial_rhythm_march": {"grid": "sample", "event": "position", "times": "sample"},
    "av_conduction_pattern": {"p_of_beat": "position", "blocked_p": "position", "drops/*/*": "position"},
    "beat_class_rhythm": {},
    "masked_lag_correlation": {},
    "avg_beat_multilead": {},
    "avg_beat_trimmed_multilead": {},
    "beat_clustering_correlation": {"0": "position"},
    "beat_select_similar": {},
    "wave_synchrony_index": {},
    "t_wave_alternans_index": {},
    "ecg_frontal_axis": {},
    "vcg_plane_angle": {},
    "vcg_rotation_index": {},
    "vcg_spatial_velocity": {},
    "vcg_mean_spatial_velocity": {},
    "vcg_magnitude": {},
    "vcg_max_vector": {"0": "sample"},
    "vcg_mean_vector": {},
    "ecg_delineate_avg_beat": {"global/*": "sample", "global_extremes/*": "sample", "leads/*/*": "sample",
                               "curves/t_search_end": "sample"},
    "ecg_beat_points_template": {"0/*/*": "sample"},
    "ecg_wave_components_nsca": {},
    "half_gaussian_bounds": {"onset": "sample", "offset": "sample", "c_left": "sample", "c_right": "sample"},
    "st_level_model": {},
    "ecg_delineate_wavedet": {**{k: "sample" for k in _POINTS_WAVEDET if k not in ("Pprima", "Q", "S", "Rprima")},
                              **{f"per_lead/*/{k}": "sample" for k in _POINTS_WAVEDET}},
    "envelope_poly_peak": {"": "sample"},
    "model_curve": {},
    "segment_line": {"": "line"},
    "tangent_baseline_bound": {"": "sample"},
    "epsilon_wave_detect": {"index": "sample"},
    "p_wave_notches": {**{f"parts/*/{k}": "sample" for k in ("start", "end", "peak")},
                       **{f"parts/*/{k}": "sample" for k in _NOTCH_PATHS}},
    "precordial_transition": {},
    "qrs_delta_wave": {"start": "sample", "peak": "sample"},
    "qrs_wave_segments": {f"waves/*/{k}": "sample" for k in ("start", "end", "peak")},
    "rs_interval": {},
    "st_segment_shape": {},
    "t_wave_morphology": {},
    "terminal_qrs_notch_slur": {"jo": "sample", "jp": "sample"},
    "wave_notches": {"peak": "sample", **{k: "sample" for k in _NOTCH_PATHS}, "slurs/*/index": "sample",
                     "plateau/start": "sample", "plateau/end": "sample"},
    "pace_spike_classify": {"1": "position"},
    "pace_spike_detect": {"0": "sample", "2": "sample"},
    "pace_spike_remove": {},
    "vcg_construction": {},
    "baseline_knot_lines": {},
    "ecg_prefilter_diagnostic": {},
    "sqi_baseline_slope": {"1": "sample"},
    "sqi_beat_snr": {},
    "sqi_flat_segments": {"1": "sample"},
    "sqi_stroke_count": {"1": "sample"},
    # every point dict of the 12-lead output holds samples (record axis for the beats, average-beat axis otherwise)
    "ecg_delineate_12lead": {
        "r_peaks": "sample", "incomplete_beats": "sample", "avg_center": "sample", "avg_beats_used": "position",
        "beat_labels": "position",
        **{f"{k}/*": "sample" for k in ("global_points", "own_points", "global_points_multilead",
                                        "global_points_extremes", "lead_points", "beat_points")},
        **{f"named_points/{k}/*": "sample" for k in ("global", "own", "multilead", "extremes")},
        "named_points/leads/*/*": "sample", "named_points/beats/*/*": "sample",
        "info/pace_spikes": "sample", "info/pace_spike_ends": "sample", "info/clusters/*/points/*": "sample",
        "info/curves/t_search_end": "sample",
        **{f"info/{k}": v for k, v in _PER_BEAT_POINTS.items()}},
    "ecg_delineate_per_beat_median": {"global/*": "sample", "global_extremes/*": "sample", "leads/*/*": "sample",
                                      "curves/t_search_end": "sample", **_PER_BEAT_POINTS},
    "ecg_delineate_fusion_bayes": {},
    "ecg_delineate_fusion_bayes_fit": {},
    "fusion_blue": {}, "fusion_blue_fit": {}, "fusion_blue_load": {},
    "pacing_analysis_12lead": {**{k: "sample" for k in _PACING_SAMPLES}, **{k: "position" for k in _PACING_POSITIONS}},
    "sqi_ecg_12lead": {},
    "atrial_activity_12lead": {**{k: "sample" for k in _ATRIAL_SAMPLES}, **{k: "position" for k in _ATRIAL_POSITIONS}},
    "beat_classify_12lead": {**{k: "sample" for k in _BEATS_SAMPLES}, **{k: "position" for k in _BEATS_POSITIONS}},
    "rhythm_analysis_12lead": {"av/p_of_beat": "position", "av/blocked_p": "position", "av/drops/*/*": "position"},
    "ecg_morphology_p_12lead": {},
    "ecg_morphology_qrs_12lead": {**{f"waves/*/waves/*/{k}": "sample" for k in ("start", "end", "peak")},
                                  "waves/*/waves/*/shape/peak": "sample",
                                  **{f"waves/*/waves/*/shape/{k}": "sample" for k in _NOTCH_PATHS},
                                  "waves/*/waves/*/shape/slurs/*/index": "sample",
                                  **{f"waves/*/waves/*/shape/plateau/{k}": "sample" for k in ("start", "end")}},
    "ecg_morphology_st_t_12lead": {},
    "ecg_features_12lead": {},
}


def index_map():
    """The index map as written to index_map.json: {"args": INDEX_ARGS, "outputs": INDEX_OUTPUTS} (positions of
    "args" as JSON numbers, sub-paths as strings)."""
    return {"args": INDEX_ARGS, "outputs": INDEX_OUTPUTS}


def _resolve_oset(name):
    return getattr(importlib.import_module(MODULES[name]), name)


RESOLVE = _resolve_oset     # replaced by the generator to run the chain on another implementation


# the call being recorded by run_case: function name, (args, kwargs) of its first call, that call's output
_RECORDING = {"func": None, "call": None, "output": None, "hidden": 0}


def fn(name):
    """Function `name` of the implementation in use (RESOLVE), wrapped so that run_case records its first call."""
    return recording(name, RESOLVE(name))


def recording(name, f):
    """`f` (the function `name`), wrapped so that run_case records its first call; other cases modules (e.g.
    ecg_measure_reference_cases) build their fn with it and share run_case."""
    @functools.wraps(f)
    def recording(*args, **kwargs):
        rec = _RECORDING
        if rec["func"] != name or rec["call"] is not None or rec["hidden"]:
            return f(*args, **kwargs)
        rec["call"] = (copy.deepcopy(list(args)), copy.deepcopy(kwargs))   # the inputs before the call
        rec["output"] = f(*args, **kwargs)
        return rec["output"]

    return recording


def _not_recorded(builder):
    """The calls made while building the shared inputs (records, chain, atrial events) are never recorded."""
    @functools.wraps(builder)
    def run(*args):
        _RECORDING["hidden"] += 1
        try:
            return builder(*args)
        finally:
            _RECORDING["hidden"] -= 1
    return run


def run_case(func, thunk):
    """(output, call) of a case: call is (args, kwargs) of the first call of `func` made by the thunk, outside the
    shared-input builders, or None if the thunk returns None without calling it. The output must be that call's
    output itself (not a part or a transform of it), so that the stored call reproduces the stored output."""
    _RECORDING.update(func=func, call=None, output=None, hidden=0)
    try:
        out = thunk()
        call, called_out = _RECORDING["call"], _RECORDING["output"]
    finally:
        _RECORDING.update(func=None, call=None, output=None, hidden=0)
    if call is None:
        assert out is None, f"{func}: the case returns a value without calling {func}"
    else:
        assert out is called_out, f"{func}: the case output is not the output of the recorded call"
    return out, call


# ------------------------------------------------------------------------------------------------- records
@functools.cache
@_not_recorded
def record(name):
    """dict(raw=leads x samples in uV, fs=float, leads=names, spikes=0-based samples of added pace spikes)."""
    if name == "ecg_0006":
        raw = sio.loadmat(SAMPLES / "ecg_0006.mat")["data"].astype(float)  # 1000 per mV: uV
        return {"raw": raw, "fs": 500.0, "leads": LEADS, "spikes": np.zeros(0, dtype=int)}
    if name == "ecg_0007":
        d = sio.loadmat(SAMPLES / "ecg_0007.mat")
        fs = float(d["fs"][0, 0])
        raw = d["data"][:12, :round(10 * fs)].astype(float) * UV_PER_MV     # first 10 s, mV -> uV
        return {"raw": raw, "fs": fs, "leads": LEADS, "spikes": np.zeros(0, dtype=int)}
    if name == "ecg_0006_paced":
        base = record("ecg_0006")
        raw = base["raw"].copy()
        fs = base["fs"]
        r = chain("ecg_0006")["r"]
        spikes = r - round(PACE_LEAD_MS * fs / 1000.0)
        sign = np.where(np.arange(raw.shape[0]) % 2 == 0, 1.0, -1.0)[:, None]    # polarity varies over the leads
        raw[:, spikes] += PACE_UV * sign
        return {"raw": raw, "fs": fs, "leads": LEADS, "spikes": spikes}
    if name == "ecg_0009":
        d = sio.loadmat(SAMPLES / "ecg_0009.mat")
        fs = float(d["fs"][0, 0])
        raw = d["data"][:12, :round(10 * fs)].astype(float) * UV_PER_MV     # first 10 s of the 12 leads, mV -> uV
        return {"raw": raw, "fs": fs, "leads": LEADS, "spikes": np.zeros(0, dtype=int)}
    if name == "av_block_synthetic":
        return {"raw": av_block_synthetic(), "fs": LBBB_FS, "leads": LEADS, "spikes": np.zeros(0, dtype=int)}
    raise KeyError(name)


def av_block_synthetic():
    """12 leads x samples (uV) at LBBB_FS: sinus P waves every AVB_PP_S, every AVB_BLOCKED_EVERY-th one not followed
    by a QRS (second-degree AV block, dropped QRS complexes); the QRS-T waves of synthetic()'s Gaussian pulses."""
    fs = LBBB_FS
    n = int(np.floor(LBBB_S * fs + 1e-9))
    t = np.arange(n) / fs
    rng = np.random.default_rng(3)
    x = np.zeros(n)
    for i, tp in enumerate(np.arange(AVB_FIRST_P_S, LBBB_S - AVB_FIRST_P_S - AVB_PR_S, AVB_PP_S)):
        x += AVB_P_UV * np.exp(-0.5 * ((t - tp) / AVB_P_WIDTH_S) ** 2)
        if (i + 1) % AVB_BLOCKED_EVERY == 0:
            continue
        for c, w, a in ((-0.02, 0.008, -80.0), (0.0, 0.010, 1200.0), (0.03, 0.012, -250.0), (0.28, 0.045, 300.0)):
            x += a * np.exp(-0.5 * ((t - tp - AVB_PR_S - c) / w) ** 2)
    return np.asarray(LBBB_GAINS)[:, None] * x[None] + LBBB_NOISE_UV * rng.standard_normal((len(LEADS), n))


@functools.cache
@_not_recorded
def synthetic():
    """3 leads of Gaussian-pulse beats at a non-integer fs, with known beats, a flat stretch and baseline wander."""
    fs = NONINTEGER_FS
    n = int(np.floor(8 * fs + 1e-9))
    t = np.arange(n) / fs
    rng = np.random.default_rng(7)
    r = np.round(np.arange(0.4, 7.7, 0.83) * fs).astype(int)
    beat = np.zeros(n)
    for k in r:
        for c, w, a in ((-0.17, 0.025, 120.0), (0.0, 0.010, 1200.0), (0.03, 0.012, -250.0), (0.28, 0.045, 300.0)):
            beat += a * np.exp(-0.5 * ((t - k / fs - c) / w) ** 2)
    x = np.vstack([beat, 0.6 * beat, -0.4 * beat]) + 15.0 * rng.standard_normal((3, n))
    x += 200.0 * np.sin(2 * np.pi * 0.3 * t)[None]
    x[2, int(fs * 5):int(fs * 6)] = 40.0        # lead off for 1 s: a flat stretch
    return {"x": x, "fs": fs, "r": r}


@functools.cache
@_not_recorded
def lbbb_synthetic():
    """dict(raw=12 leads x samples in uV, fs): beats with a broad, plateau-topped R wave (Hancock et al. 2009, part
    V: 'monophasic notched or plateau-topped R waves' of LBBB), so that the QRS shape reaches its plateau."""
    fs = LBBB_FS
    n = int(np.floor(LBBB_S * fs + 1e-9))
    t = np.arange(n) / fs
    rng = np.random.default_rng(5)
    r = np.round(np.arange(LBBB_FIRST_R_S, LBBB_S - LBBB_FIRST_R_S + LBBB_RR_S / 2, LBBB_RR_S) * fs).astype(int)
    beat = np.zeros(n)
    for k in r:
        tk = t - k / fs
        beat += LBBB_R_UV * np.exp(-np.abs(tk / LBBB_R_HALF_S) ** LBBB_R_ORDER)
        for c, w, a in LBBB_WAVES:
            beat += a * np.exp(-0.5 * ((tk - c) / w) ** 2)
    raw = np.asarray(LBBB_GAINS)[:, None] * beat[None] + LBBB_NOISE_UV * rng.standard_normal((len(LEADS), n))
    return {"raw": raw, "fs": fs}


@functools.cache
@_not_recorded
def lbbb_delineation():
    """The delineation (ecg_delineate_12lead) of lbbb_synthetic."""
    rec = lbbb_synthetic()
    return fn("ecg_delineate_12lead")(rec["raw"], rec["fs"], LEADS)


ALL_FLAT_RANGE_UV = 1e6         # uV: a flat-window range every window meets: no lead is present


@functools.cache
@_not_recorded
def no_lead_present_quality():
    """The quality map (sqi_ecg_12lead) of ecg_0006 with every window flat: no lead present."""
    rec, det = record("ecg_0006"), detections("ecg_0006")
    return fn("sqi_ecg_12lead")(rec["raw"], rec["fs"], det["delineation"], LEADS, pacing=det["pacing"],
                                flat_range_uv=ALL_FLAT_RANGE_UV)


ARTIFACT_HZ = 30.0              # Hz: a sine above the 16 strokes per second of the artifact test
ARTIFACT_UV = 500.0             # uV: its amplitude, each excursion above the 100 uV stroke
DERIVED_ONLY = ("aVR", "aVL", "aVF")    # present leads none of which is independent


@functools.cache
def artifact_raw():
    """ecg_0006 with a 30 Hz, 500 uV sine added to every lead: every 1-s window of every lead has artifact."""
    rec = record("ecg_0006")
    t = np.arange(rec["raw"].shape[1]) / rec["fs"]
    return rec["raw"] + ARTIFACT_UV * np.sin(2 * np.pi * ARTIFACT_HZ * t)


MAINS_ONLY_LEAD = "V3"          # the lead replaced by mains hum alone (a disconnected electrode)
MAINS_ONLY_HZ = 50.0            # Hz
MAINS_ONLY_UV = 30.0            # uV: hum amplitude, a 60 uV range (above the 10 uV flat range)
MAINS_ONLY_PHASE_RAD = 0.3      # rad


@functools.cache
def mains_only_raw():
    """ecg_0006 with lead V3 replaced by a 50 Hz, 30 uV sine alone: flat (not present) once the mains are notched."""
    rec = record("ecg_0006")
    x = np.array(rec["raw"], dtype=float)
    t = np.arange(x.shape[1]) / rec["fs"]
    x[LEADS.index(MAINS_ONLY_LEAD)] = MAINS_ONLY_UV * np.sin(2 * np.pi * MAINS_ONLY_HZ * t + MAINS_ONLY_PHASE_RAD)
    return x


def derived_only_quality():
    """A quality map in which only aVR, aVL and aVF are present (no independent lead)."""
    return {"present": [lead in DERIVED_ONLY for lead in LEADS]}


@functools.cache
@_not_recorded
def no_v5_delineation():
    """The delineation (ecg_delineate_12lead) of ecg_0006 without lead V5 (11 leads)."""
    rec = record("ecg_0006")
    keep = [i for i, lead in enumerate(LEADS) if lead != "V5"]
    return fn("ecg_delineate_12lead")(rec["raw"][keep], rec["fs"], [LEADS[i] for i in keep])


@functools.cache
@_not_recorded
def synthetic_mains(fs):
    """2 leads of Gaussian-pulse beats at fs (Hz) with 50 Hz mains and its second harmonic, noise and baseline
    wander (uV); the line stands out of its neighboring bins well above the 10 dB of automatic detection."""
    n = int(np.floor(10 * fs + 1e-9))  # 10 s
    t = np.arange(n) / fs
    rng = np.random.default_rng(11)
    beat = np.zeros(n)
    for k in np.arange(0.5, 9.6, 0.9):  # s: beat times
        for c, w, a in ((-0.17, 0.025, 120.0), (0.0, 0.010, 1200.0), (0.03, 0.012, -250.0), (0.28, 0.045, 300.0)):
            beat += a * np.exp(-0.5 * ((t - k - c) / w) ** 2)
    mains = 60.0 * np.sin(2 * np.pi * 50.0 * t + 0.3) + 20.0 * np.sin(2 * np.pi * 100.0 * t + 1.1)  # uV
    x = np.vstack([beat, -0.5 * beat]) + mains[None] + 10.0 * rng.standard_normal((2, n))
    return x + 150.0 * np.sin(2 * np.pi * 0.2 * t)[None]


# ------------------------------------------------------------------------------------------------- the chain
@functools.cache
@_not_recorded
def chain(name):
    """The 12-lead analysis chain of a record; every intermediate result, keyed by step."""
    rec = record(name)
    fs, raw = rec["fs"], rec["raw"]
    out = {"fs": fs, "raw": raw}
    spikes, amp, extent, _ = fn("pace_spike_detect")(raw[list(SV_LEADS)], fs)
    out["pace_detect"] = (spikes, amp, extent)
    x_in = fn("pace_spike_remove")(raw, spikes, fs, extent=extent) if len(spikes) else raw
    x, info = fn("ecg_prefilter_diagnostic")(x_in, fs)
    out["x_in"], out["x"], out["filter_info"] = x_in, x, info
    from oset.ecg.peak_detection import (
        peak_det_likelihood,  # existing OSET detector: the candidates
    )

    cand = np.asarray(peak_det_likelihood(x, fs)[2], dtype=int)
    r, _ = fn("peak_det_refine_multilead")(x, fs, cand, 100.0, 200.0)
    r, _ = fn("peak_det_reject_low_energy")(x, fs, r, energy_frac=0.02)
    r2, added = fn("peak_det_gap_search")(x, fs, r, gap_factor=1.6)
    if added.size:
        r, _ = fn("peak_det_refine_multilead")(x, fs, r2, 100.0, 200.0)
    out["cand"], out["r"] = cand, r
    labels, lags, corr = fn("beat_clustering_correlation")(x, fs, r)
    out["clusters"] = (labels, lags, corr)
    normal = labels == 0
    pos = r + lags
    out["normal"], out["pos"] = normal, pos
    n = x.shape[1]
    pre, post = round(AVG_PRE_MS * fs / 1000.0), round(AVG_POST_MS * fs / 1000.0)
    use = [p for p in pos[normal] if p - pre >= 0 and p + post < n]
    avg, cover = fn("avg_beat_multilead")(x, use, pre, post, "median")
    ok = np.flatnonzero(cover > 0)
    avg, center = avg[:, ok[0]:ok[-1] + 1], pre - int(ok[0])
    out["avg"], out["center"], out["avg_used"], out["avg_window"] = avg, center, use, (pre, post)
    rr = np.diff(r) * 1000.0 / fs
    rr_ms = float(np.median(rr[normal[1:] & normal[:-1]])) if np.any(normal[1:] & normal[:-1]) else float(np.median(rr))
    out["rr_ms"] = rr_ms
    dl = fn("ecg_delineate_avg_beat")(avg, fs, center, rr_ms, None, list(SV_LEADS), rr_ms)
    out["dl"] = dl
    g = dl["global"]
    pts, cors = fn("ecg_beat_points_template")(x, fs, pos, avg, center, g)
    out["beat_points"] = (pts, cors)

    def per_beat(key):
        return np.array([np.nan if p.get(key) is None else float(p[key]) for p in pts])

    qon, qoff, ton, toff = per_beat("qrs_onset"), per_beat("qrs_offset"), per_beat("t_onset"), per_beat("t_offset")
    pon, ppk = per_beat("p_onset"), per_beat("p_peak")
    out["per_beat"] = {"qrs_onset": qon, "qrs_offset": qoff, "t_onset": ton, "t_offset": toff, "p_onset": pon,
                       "p_peak": ppk}
    nxt = list(pon[1:]) + [np.nan]
    out["next_p_onset"] = nxt
    res, mask, windows = fn("qrst_cancel_template")(x, fs, pos, labels, qon, qoff, toff, nxt)
    out["cancel"] = (res, mask, windows)
    return out


@functools.cache
@_not_recorded
def atrial(name):
    """Atrial events of a record: the cancelled residual, its peaks, the marched rhythm and the selected events."""
    c = chain(name)
    fs, x, avg, g = c["fs"], c["x"], c["avg"], c["dl"]["global"]
    res, mask, _ = c["cancel"]
    out = {}
    ref = c["per_beat"]["p_peak"]
    ref = ref[np.isfinite(ref)].astype(int)
    tpl = tp = None
    if g.get("p_onset") is not None:
        tpl = avg[:, g["p_onset"]:g["p_offset"] + 1]
        tp = (0, g["p_peak"] - g["p_onset"], g["p_offset"] - g["p_onset"])
    out["detect_args"] = (res, fs, mask, ref, tpl, tp)
    det = fn("atrial_peak_detect")(res, fs, mask, ref, tpl, tp)
    out["detect"] = det
    on = np.asarray(det[1]["onset"], dtype=int)
    out["onsets"] = on
    n = x.shape[1]
    march = fn("atrial_rhythm_march")(on, fs, n, hidden=mask)
    out["march"] = march
    return out


def _lead_points(name, lead):
    c = chain(name)
    return c["avg"][lead], c["dl"]["leads"][lead], c["dl"]["global"]


def _vcg_avg(name, method="kors"):
    c = chain(name)
    return fn("vcg_construction")(c["avg"], LEADS, method=method)


# ------------------------------------------------------------------------------------------------- the cases
def cases():
    """[(function, case, thunk)]: every case of every function."""
    out = []

    def add(func, case, thunk):
        out.append((func, case, thunk))

    syn = synthetic
    # filters, SQI, pacing
    for rec in ("ecg_0006", "ecg_0007"):
        add("ecg_prefilter_diagnostic", rec, lambda rec=rec: fn("ecg_prefilter_diagnostic")(record(rec)["raw"],
                                                                                          record(rec)["fs"]))
    add("ecg_prefilter_diagnostic", "ecg_0006_mains50_harmonics2",
        lambda: fn("ecg_prefilter_diagnostic")(record("ecg_0006")["raw"][:, :2500], 500.0, hp_cutoff=0.67, mains=50,
                                               harmonics=2))
    add("ecg_prefilter_diagnostic", "synthetic_noninteger_fs_no_highpass",
        lambda: fn("ecg_prefilter_diagnostic")(syn()["x"], syn()["fs"], hp_cutoff=None, mains=None))
    for f, label in ((500.0, "fs500"), (NONINTEGER_FS, "noninteger_fs")):
        add("ecg_prefilter_diagnostic", f"synthetic_mains50_auto_harmonics2_{label}",
            lambda f=f: fn("ecg_prefilter_diagnostic")(synthetic_mains(f), f, harmonics=2))
    add("ecg_prefilter_diagnostic", "synthetic_noninteger_fs_vector",
        lambda: fn("ecg_prefilter_diagnostic")(syn()["x"][0], syn()["fs"], hp_order=3))
    for rec in ("ecg_0006", "synthetic"):
        x = (lambda: record("ecg_0006")["raw"]) if rec == "ecg_0006" else (lambda: syn()["x"])
        f = (lambda: 500.0) if rec == "ecg_0006" else (lambda: syn()["fs"])
        add("sqi_baseline_slope", rec, lambda x=x, f=f: fn("sqi_baseline_slope")(x(), f()))
        add("sqi_flat_segments", rec, lambda x=x, f=f: fn("sqi_flat_segments")(x(), f()))
        add("sqi_stroke_count", rec, lambda x=x, f=f: fn("sqi_stroke_count")(x(), f()))
    add("sqi_baseline_slope", "ecg_0006_window_2s", lambda: fn("sqi_baseline_slope")(record("ecg_0006")["raw"], 500.0,
                                                                                    window_s=2.0))
    add("sqi_flat_segments", "synthetic_range_100", lambda: fn("sqi_flat_segments")(syn()["x"], syn()["fs"],
                                                                                    window_ms=250.0, flat_range=100.0))
    add("sqi_stroke_count", "ecg_0006_min_stroke_50", lambda: fn("sqi_stroke_count")(chain("ecg_0006")["x"], 500.0,
                                                                                    min_stroke=50.0))
    add("sqi_beat_snr", "ecg_0006", lambda: fn("sqi_beat_snr")(chain("ecg_0006")["x"], chain("ecg_0006")["r"], 500.0))
    add("sqi_beat_snr", "ecg_0007", lambda: fn("sqi_beat_snr")(chain("ecg_0007")["x"], chain("ecg_0007")["r"], 1000.0))
    add("sqi_beat_snr", "synthetic", lambda: fn("sqi_beat_snr")(syn()["x"], syn()["r"], syn()["fs"], 200.0, 400.0))
    add("pace_spike_detect", "ecg_0006_paced", lambda: fn("pace_spike_detect")(record("ecg_0006_paced")["raw"], 500.0))
    add("pace_spike_detect", "ecg_0006", lambda: fn("pace_spike_detect")(record("ecg_0006")["raw"], 500.0))
    add("pace_spike_detect", "ecg_0006_paced_8_leads", lambda: fn("pace_spike_detect")(
        record("ecg_0006_paced")["raw"][list(SV_LEADS)], 500.0))
    add("pace_spike_remove", "ecg_0006_paced_extent",
        lambda: fn("pace_spike_remove")(record("ecg_0006_paced")["raw"], chain("ecg_0006_paced")["pace_detect"][0],
                                        500.0, extent=chain("ecg_0006_paced")["pace_detect"][2]))
    add("pace_spike_remove", "ecg_0006_paced_half_width",
        lambda: fn("pace_spike_remove")(record("ecg_0006_paced")["raw"][:, :2500],
                                        record("ecg_0006_paced")["spikes"][record("ecg_0006_paced")["spikes"] < 2400],
                                        500.0, half_width_ms=6.0))
    add("pace_spike_classify", "ecg_0006_paced",
        lambda: fn("pace_spike_classify")(chain("ecg_0006_paced")["pace_detect"][0], chain("ecg_0006_paced")["r"], 500.0,
                                          chain("ecg_0006_paced")["per_beat"]["qrs_onset"]))
    add("pace_spike_classify", "atrial_and_ventricular",
        lambda: fn("pace_spike_classify")(np.sort(np.r_[chain("ecg_0006")["r"] - 80, chain("ecg_0006")["r"] - 20]),
                                          chain("ecg_0006")["r"], 500.0))
    add("baseline_knot_lines", "ecg_0006_qrs_onsets",
        lambda: fn("baseline_knot_lines")(record("ecg_0006")["raw"],
                                          chain("ecg_0006")["per_beat"]["qrs_onset"][
                                              np.isfinite(chain("ecg_0006")["per_beat"]["qrs_onset"])].astype(int) - 10,
                                          window=5))
    add("baseline_knot_lines", "synthetic_vector",
        lambda: fn("baseline_knot_lines")(syn()["x"][0], syn()["r"] - 30))
    # R peaks
    for rec in ("ecg_0006", "ecg_0007", "ecg_0006_paced"):
        add("peak_det_refine_multilead", rec,
            lambda rec=rec: fn("peak_det_refine_multilead")(chain(rec)["x"], chain(rec)["fs"], chain(rec)["cand"]))
        add("peak_det_reject_low_energy", rec,
            lambda rec=rec: fn("peak_det_reject_low_energy")(chain(rec)["x"], chain(rec)["fs"],
                                                             np.sort(np.r_[chain(rec)["r"], chain(rec)["r"][:-1] +
                                                                           np.diff(chain(rec)["r"]) // 2])))
        add("peak_det_gap_search", rec + "_missing_beats",
            lambda rec=rec: fn("peak_det_gap_search")(chain(rec)["x"], chain(rec)["fs"],
                                                      np.delete(chain(rec)["r"], [2, 5])))
    add("peak_det_refine_multilead", "synthetic_noninteger_fs",
        lambda: fn("peak_det_refine_multilead")(syn()["x"], syn()["fs"], syn()["r"] + 5, 60.0, 150.0))
    add("peak_det_gap_search", "synthetic_noninteger_fs",
        lambda: fn("peak_det_gap_search")(syn()["x"], syn()["fs"], np.delete(syn()["r"], 4)))
    add("peak_det_reject_low_energy", "synthetic_noninteger_fs",
        lambda: fn("peak_det_reject_low_energy")(syn()["x"], syn()["fs"], np.sort(np.r_[syn()["r"], syn()["r"] + 70])))
    # beats
    for rec in ("ecg_0006", "ecg_0007"):
        add("beat_clustering_correlation", rec, lambda rec=rec: _clusters(rec))
        add("avg_beat_multilead", rec + "_median", lambda rec=rec: fn("avg_beat_multilead")(
            chain(rec)["x"], chain(rec)["avg_used"], *chain(rec)["avg_window"], "median"))
        add("avg_beat_trimmed_multilead", rec, lambda rec=rec: fn("avg_beat_trimmed_multilead")(
            chain(rec)["x"], chain(rec)["pos"], *chain(rec)["avg_window"]))
        add("ecg_delineate_avg_beat", rec, lambda rec=rec: _delineate(rec))
        add("ecg_beat_points_template", rec, lambda rec=rec: fn("ecg_beat_points_template")(
            chain(rec)["x"], chain(rec)["fs"], chain(rec)["pos"], chain(rec)["avg"], chain(rec)["center"],
            chain(rec)["dl"]["global"]))
        add("qrst_cancel_template", rec, lambda rec=rec: _cancel(rec))
    add("beat_clustering_correlation", "ecg_0006_paced", lambda: _clusters("ecg_0006_paced"))
    add("beat_clustering_correlation", "ecg_0006_threshold_0.99_width",
        lambda: fn("beat_clustering_correlation")(chain("ecg_0006")["x"], 500.0, chain("ecg_0006")["r"],
                                                  corr_threshold=0.99, width_tol_ms=10.0))
    for m in ("mean", "robust_median", "robust_mean", "best_beat"):
        add("avg_beat_multilead", "ecg_0006_" + m, lambda m=m: fn("avg_beat_multilead")(
            chain("ecg_0006")["x"], chain("ecg_0006")["pos"], 100, 150, m, 3))
    add("avg_beat_trimmed_multilead", "ecg_0006_trim_0.1_edges", lambda: fn("avg_beat_trimmed_multilead")(
        chain("ecg_0006")["x"], chain("ecg_0006")["pos"], 400, 400, 0.1, 2))
    add("ecg_delineate_avg_beat", "ecg_0006_no_rr", lambda: fn("ecg_delineate_avg_beat")(
        chain("ecg_0006")["avg"], 500.0, chain("ecg_0006")["center"]))
    add("ecg_delineate_avg_beat", "ecg_0006_paced", lambda: _delineate("ecg_0006_paced"))
    add("ecg_beat_points_template", "ecg_0006_lags", lambda: fn("ecg_beat_points_template")(
        chain("ecg_0006")["x"], 500.0, chain("ecg_0006")["pos"], chain("ecg_0006")["avg"], chain("ecg_0006")["center"],
        chain("ecg_0006")["dl"]["global"], lag_ms={"p": 30.0, "qrs": 5.0, "t": 30.0}, min_corr=0.9))
    for rec in ("ecg_0006", "ecg_0007"):
        def wsi(rec=rec, wave="p"):
            c = chain(rec)
            g = c["dl"]["global"]
            a, b = (g["p_onset"], g["p_offset"]) if wave == "p" else (g["t_onset"], g["t_offset"])
            return fn("wave_synchrony_index")(c["x"], c["pos"][c["normal"]], c["avg"], c["center"], a, b)
        add("wave_synchrony_index", rec + "_p", wsi)
        add("wave_synchrony_index", rec + "_t", lambda rec=rec: wsi(rec, "t"))

        def bss(rec=rec, **kw):
            c = chain(rec)
            g = c["dl"]["global"]
            return fn("beat_select_similar")(c["x"], c["pos"], g["qrs_offset"] - c["center"],
                                             g["t_offset"] - c["center"], **kw)
        add("beat_select_similar", rec + "_st_t", bss)
        add("beat_select_similar", rec + "_strict", lambda rec=rec: bss(rec, min_corr=0.99, max_rel_rms=0.1,
                                                                         min_keep=3))
    # delineation
    for rec in ("ecg_0006", "ecg_0007"):
        add("ecg_delineate_wavedet", rec, lambda rec=rec: _wavedet(rec))
        add("ecg_wave_components_nsca", rec, lambda rec=rec: _nsca(rec))
    add("ecg_delineate_wavedet", "ecg_0006_faithful_leads", lambda: fn("ecg_delineate_wavedet")(
        chain("ecg_0006")["x"], 500.0, chain("ecg_0006")["r"], {"faithful": True}, [1, 7]))
    add("ecg_wave_components_nsca", "ecg_0006_keep_2", lambda: _nsca("ecg_0006", keep=2))
    for rec, lead in (("ecg_0006", 1), ("ecg_0006", 7), ("ecg_0007", 10)):
        tag = f"{rec}_{LEADS[lead]}"
        add("half_gaussian_bounds", tag + "_t", lambda rec=rec, lead=lead: _hg(rec, lead, "t"))
        add("half_gaussian_bounds", tag + "_p_noise", lambda rec=rec, lead=lead: _hg(rec, lead, "p", k="noise"))
        for model, ref in (("sample", "mean"), ("line", "pr_line"), ("quad", "mean")):
            add("st_level_model", f"{tag}_{model}_{ref}", lambda rec=rec, lead=lead, model=model, ref=ref: _st_level(
                rec, lead, model, ref))
    for shape in ("hann", "sigmoid"):
        add("half_gaussian_bounds", "ecg_0006_II_t_" + shape, lambda shape=shape: _hg("ecg_0006", 1, "t",
                                                                                      params={"shape": shape}))
    add("half_gaussian_bounds", "ecg_0006_II_t_nls_to_minimum", lambda: _hg(
        "ecg_0006", 1, "t", params={"fit": "nls", "segment": "to_minimum"}))
    # the helpers of half_gaussian_bounds (own modules since the OSET review, item 65)
    for rec, lead in (("ecg_0006", 1), ("ecg_0007", 10)):
        tag = f"{rec}_{LEADS[lead]}"
        for wave in ("t", "p"):
            add("envelope_poly_peak", f"{rec}_{wave}_rms", lambda rec=rec, wave=wave: _env_peak(rec, wave))
        add("envelope_poly_peak", f"{rec}_t_rms_order_6", lambda rec=rec: _env_peak(rec, "t", 6))
        add("segment_line", tag + "_tp", lambda rec=rec, lead=lead: _tp_line(rec, lead))
        add("segment_line", tag + "_two_samples", lambda rec=rec, lead=lead: fn("segment_line")(
            _lead_points(rec, lead)[0], 10, 11))
        for side in ("right", "left"):
            add("model_curve", f"{tag}_t_hg_{side}", lambda rec=rec, lead=lead, side=side: _model(rec, lead, side))
            add("tangent_baseline_bound", f"{tag}_t_level_{side}", lambda rec=rec, lead=lead, side=side: _tangent(
                rec, lead, side, "level"))
        add("model_curve", tag + "_t_sigmoid_right", lambda rec=rec, lead=lead: _model(rec, lead, "right",
                                                                                         shape="sigmoid"))
        add("model_curve", tag + "_t_poly_3", lambda rec=rec, lead=lead: _model(rec, lead, "right", poly=True))
        add("tangent_baseline_bound", tag + "_t_line_right", lambda rec=rec, lead=lead: _tangent(
            rec, lead, "right", "line"))
        add("tangent_baseline_bound", tag + "_t_curve_right", lambda rec=rec, lead=lead: _tangent(
            rec, lead, "right", "curve"))
    # morphology on the leads of the average beats
    for rec in ("ecg_0006", "ecg_0007"):
        for lead in range(12):
            tag = f"{rec}_{LEADS[lead]}"
            add("qrs_wave_segments", tag, lambda rec=rec, lead=lead: _qrs_waves(rec, lead))
            add("rs_interval", tag, lambda rec=rec, lead=lead: _rs(rec, lead))
            add("qrs_delta_wave", tag, lambda rec=rec, lead=lead: _with_qrs(rec, lead, "qrs_delta_wave"))
            add("terminal_qrs_notch_slur", tag, lambda rec=rec, lead=lead: _with_qrs(rec, lead,
                                                                                      "terminal_qrs_notch_slur"))
            add("wave_notches", tag + "_largest_qrs_wave", lambda rec=rec, lead=lead: _notches(rec, lead))
            add("st_segment_shape", tag, lambda rec=rec, lead=lead: _st_shape(rec, lead))
            add("t_wave_morphology", tag, lambda rec=rec, lead=lead: _t_morph(rec, lead))
            add("p_wave_notches", tag, lambda rec=rec, lead=lead: _p_notches(rec, lead))
            add("epsilon_wave_detect", tag, lambda rec=rec, lead=lead: _epsilon(rec, lead))
        add("precordial_transition", rec, lambda rec=rec: _transition(rec))
    for r_uv, s_uv, tag in (([100, 300, 600, 900, 1200, 1300], [-900, -800, -500, -300, -100, -50], "normal"),
                            ([800, 900, 1000, 1100, 1200, 1300], [-100, -100, -100, -80, -50, -50], "early"),
                            ([50, 60, 80, 100, 400, 900], [-900, -900, -900, -800, -300, -100], "late"),
                            ([100, 120, 140, 150], [-900, -800, -700, -600], "four_leads")):
        add("precordial_transition", tag, lambda r_uv=r_uv, s_uv=s_uv: fn("precordial_transition")(r_uv, s_uv))
    add("precordial_transition", "normal_tolerance_0.3", lambda: fn("precordial_transition")(
        [100, 300, 600, 900, 1200, 1300], [-900, -800, -500, -300, -100, -50], {"equiphasic_tol": 0.3}))
    # frontal axis
    for i_uv, avf_uv in ((1000.0, 1000.0), (-500.0, 800.0), (0.0, 0.0), (300.0, -700.0), (-1.0, -0.0)):
        add("ecg_frontal_axis", f"i_{i_uv:g}_avf_{avf_uv:g}", lambda a=i_uv, b=avf_uv: fn("ecg_frontal_axis")(a, b))
    add("ecg_frontal_axis", "ecg_0006_qrs_net", lambda: _axis("ecg_0006"))
    add("ecg_frontal_axis", "ecg_0007_qrs_net_gain_1", lambda: _axis("ecg_0007", 1.0))
    # VCG
    for rec in ("ecg_0006", "ecg_0007"):
        for method in ("lead_vectors", "kors", "inverse_dower", "quasi_orthogonal"):
            add("vcg_construction", f"{rec}_{method}", lambda rec=rec, method=method: fn("vcg_construction")(
                chain(rec)["avg"], LEADS, method=method))
        # the 2023 lead-vector method: its stored outputs are those of the pre-2026-12-22 default, bitwise
        add("vcg_construction", f"{rec}_lead_vectors_legacy", lambda rec=rec: fn("vcg_construction")(
            chain(rec)["avg"], LEADS, method="lead_vectors", legacy=True))
        for plane in ("frontal", "horizontal", "sagittal"):
            add("vcg_plane_angle", f"{rec}_{plane}", lambda rec=rec, plane=plane: fn("vcg_plane_angle")(
                _vcg_avg(rec), plane))
            add("vcg_rotation_index", f"{rec}_qrs_{plane}", lambda rec=rec, plane=plane: _vcg_window(
                rec, "vcg_rotation_index", plane=plane))
            add("vcg_magnitude", f"{rec}_{plane}", lambda rec=rec, plane=plane: fn("vcg_magnitude")(
                _vcg_avg(rec), plane))
            add("vcg_max_vector", f"{rec}_qrs_{plane}", lambda rec=rec, plane=plane: _vcg_window(
                rec, "vcg_max_vector", plane=plane))
        add("vcg_magnitude", f"{rec}_spatial", lambda rec=rec: fn("vcg_magnitude")(_vcg_avg(rec)))
        add("vcg_max_vector", f"{rec}_qrs_spatial", lambda rec=rec: _vcg_window(rec, "vcg_max_vector"))
        add("vcg_max_vector", f"{rec}_t_spatial_fractional", lambda rec=rec: _vcg_window(
            rec, "vcg_max_vector", wave="t", frac=0.4))
        for wave in ("qrs", "t"):
            add("vcg_mean_vector", f"{rec}_{wave}", lambda rec=rec, wave=wave: _vcg_window(rec, "vcg_mean_vector",
                                                                                           wave=wave))
            add("vcg_mean_vector", f"{rec}_{wave}_fractional", lambda rec=rec, wave=wave: _vcg_window(
                rec, "vcg_mean_vector", wave=wave, frac=0.25))
            for norm in ("euclidean", "sum_abs"):
                add("vcg_mean_spatial_velocity", f"{rec}_{wave}_{norm}", lambda rec=rec, wave=wave, norm=norm:
                    _vcg_window(rec, "vcg_mean_spatial_velocity", wave=wave, frac=0.5, norm=norm, fs=True))
        for norm in ("euclidean", "sum_abs"):
            add("vcg_spatial_velocity", f"{rec}_{norm}", lambda rec=rec, norm=norm: fn("vcg_spatial_velocity")(
                _vcg_avg(rec, "inverse_dower"), chain(rec)["fs"], norm))
        add("vcg_rotation_index", f"{rec}_t_horizontal_clockwise", lambda rec=rec: _vcg_window(
            rec, "vcg_rotation_index", wave="t", plane="horizontal", clockwise_positive=True))
    add("vcg_plane_angle", "vector_flip_second", lambda: fn("vcg_plane_angle")(np.array([0.3, -0.2, 0.5]),
                                                                               "horizontal", True))
    add("vcg_plane_angle", "zero_and_nonfinite", lambda: fn("vcg_plane_angle")(
        np.array([[0.0, 1.0, np.nan, -1.0], [0.0, 0.0, 1.0, -0.0], [0.0, 2.0, 0.0, 0.0]]), "frontal"))
    add("vcg_construction", "custom_matrix", lambda: fn("vcg_construction")(
        chain("ecg_0006")["avg"], LEADS, method="matrix",
        matrix=[[0.5, 0.0, 0.25, 0.0], [0.0, 1.0, 0.0, -0.5], [0.1, 0.2, -0.6, 0.3]],
        matrix_leads=("V6", "II", "V1", "aVL")))
    add("vcg_construction", "lead_vectors_custom", lambda: fn("vcg_construction")(
        chain("ecg_0006")["avg"], LEADS, {"V1": [0.0, -0.2, 1.0], "I": [1.0, 0.0, 0.0]}))
    add("vcg_construction", "lead_vectors_custom_legacy", lambda: fn("vcg_construction")(
        chain("ecg_0006")["avg"], LEADS, {"V1": [0.0, -0.2, 1.0], "I": [1.0, 0.0, 0.0]}, legacy=True))
    # rhythm
    for rec in ("ecg_0006", "ecg_0007"):
        add("atrial_peak_detect", rec, lambda rec=rec: fn("atrial_peak_detect")(*atrial(rec)["detect_args"]))
        add("atrial_rhythm_march", rec, lambda rec=rec: fn("atrial_rhythm_march")(
            atrial(rec)["onsets"], chain(rec)["fs"], chain(rec)["x"].shape[1], hidden=chain(rec)["cancel"][1]))
        add("atrial_activity_spectrum", rec, lambda rec=rec: fn("atrial_activity_spectrum")(
            chain(rec)["cancel"][0], chain(rec)["fs"], chain(rec)["cancel"][1], original=chain(rec)["x"]))
        add("atrial_event_select", rec, lambda rec=rec: _event_select(rec))
        add("av_conduction_pattern", rec, lambda rec=rec: _av(rec))
        add("beat_class_rhythm", rec, lambda rec=rec: _beat_class(rec))
        add("masked_lag_correlation", rec, lambda rec=rec: _lag_corr(rec))
        add("t_wave_alternans_index", rec, lambda rec=rec: _twa(rec))
    add("atrial_peak_detect", "ecg_0006_no_template", lambda: fn("atrial_peak_detect")(
        chain("ecg_0006")["cancel"][0], 500.0, chain("ecg_0006")["cancel"][1], normalize=False, abs_th=5.0))
    add("atrial_rhythm_march", "regular_with_hidden_events", lambda: _march_synthetic())
    add("atrial_activity_spectrum", "ecg_0006_band_4_9_df_only", lambda: fn("atrial_activity_spectrum")(
        chain("ecg_0006")["cancel"][0], 500.0, chain("ecg_0006")["cancel"][1], band_hz=(4.0, 9.0), n_harmonics=1))
    add("av_conduction_pattern", "two_to_one", lambda: _av_synthetic(2))
    add("av_conduction_pattern", "wenckebach", lambda: _av_wenckebach())
    add("av_conduction_pattern", "dissociation", lambda: _av_dissociation())
    add("beat_class_rhythm", "premature_and_escape", lambda: _beat_class_synthetic())
    add("beat_class_rhythm", "ecg_0006_paced", lambda: _beat_class("ecg_0006_paced", paced=True))
    add("beat_class_rhythm", "ecg_0006_fibrillation", lambda: _beat_class("ecg_0006", atrial="fibrillation"))
    add("masked_lag_correlation", "synthetic_noninteger_fs", lambda: fn("masked_lag_correlation")(
        syn()["x"], syn()["fs"], [0.83 * syn()["fs"], 0.415 * syn()["fs"], 50.0], band_hz=(1.0, 20.0)))
    add("t_wave_alternans_index", "synthetic_abab", lambda: _twa_synthetic())
    # the 12-lead delineation chain and the fusion (step 2)
    f12 = "ecg_delineate_12lead"
    add(f12, "ecg_0006", lambda: fn(f12)(record("ecg_0006")["raw"], 500.0, LEADS))
    add(f12, "ecg_0006_per_beat_median", lambda: fn(f12)(record("ecg_0006")["raw"], 500.0, LEADS,
                                                        fiducial_source="per_beat_median"))
    add(f12, "ecg_0006_cardiologists", lambda: fn(f12)(record("ecg_0006")["raw"], 500.0, LEADS,
                                                      bayes_reference="cardiologists"))
    add(f12, "ecg_0006_paced", lambda: fn(f12)(record("ecg_0006_paced")["raw"], 500.0, LEADS))
    add(f12, "ecg_0006_lead_ii", lambda: fn(f12)(record("ecg_0006")["raw"][1:2], 500.0, ["II"]))
    add("ecg_delineate_per_beat_median", "ecg_0006", lambda: _per_beat_median("ecg_0006"))
    add("ecg_delineate_per_beat_median", "ecg_0006_given_delineation_row_positions",
        lambda: _per_beat_median("ecg_0006", given=True))
    for ref in ("12sl", "cardiologists"):
        add("ecg_delineate_fusion_bayes", f"estimates_{ref}", lambda ref=ref: fn("ecg_delineate_fusion_bayes")(
            _fusion_estimates(ref), reference=ref))
    add("ecg_delineate_fusion_bayes", "estimates_12sl_no_gate", lambda: fn("ecg_delineate_fusion_bayes")(
        _fusion_estimates("12sl"), gate_ms=None))
    add("ecg_delineate_fusion_bayes_fit", "synthetic_covariance", lambda: _fit_synthetic(200))
    add("ecg_delineate_fusion_bayes_fit", "synthetic_univariate", lambda: _fit_synthetic(30))
    # the generic BLUE fusion (step 4a): well-conditioned calibrations, no tie between subsets (the tie rule changes
    # in step 4b) and no near-singular covariance (whose solutions differ between LAPACK builds)
    add("fusion_blue", "covariance_3_methods", lambda: fn("fusion_blue")(BLUE_VALUES, _blue_cal(BLUE_COV)))
    add("fusion_blue", "diagonal_3_methods", lambda: fn("fusion_blue")(BLUE_VALUES, _blue_cal(np.diag(np.diag(
        BLUE_COV)))))
    add("fusion_blue", "covariance_gated_out_point", lambda: fn("fusion_blue")(BLUE_VALUES_OUTLIER,
                                                                               _blue_cal(BLUE_COV), gate=BLUE_GATE))
    add("fusion_blue_fit", "small_errors_with_nans_covariance", lambda: _blue_fit(BLUE_FIT_MIN_RECORDS_COV))
    add("fusion_blue_fit", "small_errors_with_nans_univariate", lambda: _blue_fit(BLUE_FIT_MIN_RECORDS_UNI))
    add("fusion_blue_load", "covariance_calibration", lambda: fn("fusion_blue_load")(
        _blue_fitted(BLUE_FIT_MIN_RECORDS_COV)))
    add("fusion_blue_load", "univariate_calibration", lambda: fn("fusion_blue_load")(
        _blue_fitted(BLUE_FIT_MIN_RECORDS_UNI)))
    # the 12-lead measurement set (step 4b): the default (intervals from the fused points), the lead extremes, the
    # fused features of both references (the shipped feature calibrations), a paced record, ecg_0007 (1 kHz), given
    # atrial events in fibrillation, and a given delineation (lbbb_synthetic: a broad, plateau-topped R)
    ff = "ecg_features_12lead"
    add(ff, "ecg_0006", lambda: fn(ff)(record("ecg_0006")["raw"], 500.0, LEADS))
    add(ff, "ecg_0006_lead_extremes", lambda: fn(ff)(record("ecg_0006")["raw"], 500.0, LEADS,
                                                    global_intervals="lead_extremes"))
    for ref in ("12sl", "cardiologists"):
        add(ff, f"ecg_0006_fused_{ref}", lambda ref=ref: fn(ff)(record("ecg_0006")["raw"], 500.0, LEADS,
                                                               fuse_features=True, reference=ref))
    add(ff, "ecg_0006_paced", lambda: fn(ff)(record("ecg_0006_paced")["raw"], 500.0, LEADS))
    add(ff, "ecg_0007", lambda: fn(ff)(record("ecg_0007")["raw"], record("ecg_0007")["fs"], LEADS))
    add(ff, "ecg_0006_fibrillation_events", lambda: fn(ff)(
        record("ecg_0006")["raw"], 500.0, LEADS, atrial_peaks=np.arange(100, 5000, 80), atrial_activity="fibrillation",
        atrial_cycle_ms=160.0))
    add(ff, "lbbb_synthetic_given_delineation", lambda: fn(ff)(None, lbbb_synthetic()["fs"], LEADS,
                                                               delineation=_features_delineation()))
    # an earlier ECG (the serial features) and the limits that have no default
    add(ff, "ecg_0006_serial_and_limits", lambda: fn(ff)(
        record("ecg_0006")["raw"], 500.0, LEADS, priors=[_features_prior()], qrs_notch_min_dip_uv=FEATURE_NOTCH_DIP_UV,
        jpoint_dynamic_change_uv=FEATURE_JPOINT_CHANGE_UV, pta_transient_change_uv=FEATURE_PTA_CHANGE_UV,
        p_configuration_amp_change_uv=FEATURE_P_AMP_CHANGE_UV, p_configuration_dur_change_ms=FEATURE_P_DUR_CHANGE_MS))
    # the MATLAB port (2026-12): another sample record (PTB, 1 kHz), ecg_0006 at 250 Hz, a short record (2.5 s), a
    # missing lead (V5), synthetic records (no P wave; LBBB-like; second-degree AV block), the fusions without
    # wavedet, two earlier ECGs read from the earliest, and the detectors run on a given full delineation
    add(ff, "ecg_0009", lambda: fn(ff)(record("ecg_0009")["raw"], record("ecg_0009")["fs"], LEADS))
    add(ff, "ecg_0006_250hz", lambda: fn(ff)(ecg_0006_250hz(), FEATURE_FS_250, LEADS))
    add(ff, "ecg_0006_short", lambda: fn(ff)(record("ecg_0006")["raw"][:, :FEATURE_SHORT_SAMPLES], 500.0, LEADS))
    add(ff, "ecg_0006_no_v5", lambda: fn(ff)(np.delete(record("ecg_0006")["raw"], LEADS.index("V5"), axis=0), 500.0,
                                             [ld for ld in LEADS if ld != "V5"]))
    add(ff, "no_p_synthetic", lambda: fn(ff)(no_p_synthetic(), LBBB_FS, LEADS))
    add(ff, "lbbb_synthetic", lambda: fn(ff)(lbbb_synthetic()["raw"], lbbb_synthetic()["fs"], LEADS))
    add(ff, "av_block_synthetic", lambda: fn(ff)(record("av_block_synthetic")["raw"], LBBB_FS, LEADS))
    add(ff, "ecg_0006_fused_wavedet_exclude", lambda: fn(ff)(record("ecg_0006")["raw"], 500.0, LEADS,
                                                            fuse_features=True, wavedet="exclude"))
    add(ff, "ecg_0006_priors_earliest", lambda: fn(ff)(
        record("ecg_0006")["raw"], 500.0, LEADS, priors=[_features_prior(), _features_prior_shifted()],
        prior_pick="earliest", jpoint_dynamic_change_uv=FEATURE_JPOINT_CHANGE_UV,
        pta_transient_change_uv=FEATURE_PTA_CHANGE_UV, p_configuration_amp_change_uv=FEATURE_P_AMP_CHANGE_UV,
        p_configuration_dur_change_ms=FEATURE_P_DUR_CHANGE_MS))
    add(ff, "ecg_0006_given_full_delineation", lambda: fn(ff)(record("ecg_0006")["raw"], 500.0, LEADS,
                                                             delineation=detections("ecg_0006")["delineation"]))
    # the 12-lead detectors on the delineation (step 3b): ecg_0007 (1 kHz) for the atrial and rhythm analyses only, whose
    # ms-to-sample roundings depend on fs (each stored call holds the whole delineation)
    for rec in ("ecg_0006", "ecg_0006_paced", "ecg_0007"):
        if rec == "ecg_0007":
            add("atrial_activity_12lead", rec, lambda: fn("atrial_activity_12lead")(
                detections("ecg_0007")["delineation"], record("ecg_0007")["fs"], pacing=detections("ecg_0007")["pacing"]))
            add("rhythm_analysis_12lead", rec, lambda: fn("rhythm_analysis_12lead")(
                detections("ecg_0007")["delineation"], record("ecg_0007")["fs"], atrial=detections("ecg_0007")["atrial"],
                beats=detections("ecg_0007")["beats"]))
            continue
        add("pacing_analysis_12lead", rec, lambda rec=rec: fn("pacing_analysis_12lead")(
            record(rec)["raw"], record(rec)["fs"], detections(rec)["delineation"], LEADS))
        add("sqi_ecg_12lead", rec, lambda rec=rec: fn("sqi_ecg_12lead")(
            record(rec)["raw"], record(rec)["fs"], detections(rec)["delineation"], LEADS,
            pacing=detections(rec)["pacing"]))
        add("atrial_activity_12lead", rec, lambda rec=rec: fn("atrial_activity_12lead")(
            detections(rec)["delineation"], record(rec)["fs"], pacing=detections(rec)["pacing"]))
        add("beat_classify_12lead", rec, lambda rec=rec: fn("beat_classify_12lead")(
            record(rec)["raw"], record(rec)["fs"], detections(rec)["delineation"], LEADS,
            atrial=detections(rec)["atrial"], pacing=detections(rec)["pacing"], quality=detections(rec)["quality"]))
        add("rhythm_analysis_12lead", rec, lambda rec=rec: fn("rhythm_analysis_12lead")(
            detections(rec)["delineation"], record(rec)["fs"], atrial=detections(rec)["atrial"],
            beats=detections(rec)["beats"]))
        for f in ("ecg_morphology_p_12lead", "ecg_morphology_qrs_12lead", "ecg_morphology_st_t_12lead"):
            add(f, rec, lambda rec=rec, f=f: fn(f)(detections(rec)["delineation"], record(rec)["fs"]))
    # second-degree AV block: dropped QRS complexes (av/drops), an index output no sample record reaches
    add("rhythm_analysis_12lead", "av_block_synthetic", lambda: fn("rhythm_analysis_12lead")(
        detections("av_block_synthetic")["delineation"], record("av_block_synthetic")["fs"],
        atrial=detections("av_block_synthetic")["atrial"], beats=detections("av_block_synthetic")["beats"]))
    # a broad, plateau-topped R (LBBB-like): the plateau of a QRS wave, an index output no sample record reaches
    add("ecg_morphology_qrs_12lead", "lbbb_synthetic", lambda: fn("ecg_morphology_qrs_12lead")(
        lbbb_delineation(), lbbb_synthetic()["fs"]))
    # a quality map with no lead present (every window flat): no beat is usable
    add("beat_classify_12lead", "ecg_0006_no_lead_present", lambda: fn("beat_classify_12lead")(
        record("ecg_0006")["raw"], record("ecg_0006")["fs"], detections("ecg_0006")["delineation"], LEADS,
        atrial=detections("ecg_0006")["atrial"], pacing=detections("ecg_0006")["pacing"],
        quality=no_lead_present_quality()))
    # artifact in every lead, only aVR, aVL, aVF present: the share over the present leads, no beat is usable
    add("beat_classify_12lead", "ecg_0006_artifact_derived_only", lambda: fn("beat_classify_12lead")(
        artifact_raw(), record("ecg_0006")["fs"], detections("ecg_0006")["delineation"], LEADS,
        atrial=detections("ecg_0006")["atrial"], pacing=detections("ecg_0006")["pacing"],
        quality=derived_only_quality()))
    # a lead with mains hum alone: flat once the mains are notched, so not present
    add("sqi_ecg_12lead", "ecg_0006_mains_only_v3", lambda: fn("sqi_ecg_12lead")(
        mains_only_raw(), record("ecg_0006")["fs"], detections("ecg_0006")["delineation"], LEADS,
        pacing=detections("ecg_0006")["pacing"]))
    # V5 missing: the precordial transition from V1 up to the first missing lead (V1-V4), its inputs by position
    add("ecg_morphology_qrs_12lead", "ecg_0006_no_v5", lambda: fn("ecg_morphology_qrs_12lead")(
        no_v5_delineation(), record("ecg_0006")["fs"]))
    return out


@functools.cache
@_not_recorded
def detections(name):
    """The delineation of a record (ecg_delineate_12lead) and the detector outputs the later detectors take."""
    rec = record(name)
    raw, fs = rec["raw"], rec["fs"]
    d = fn("ecg_delineate_12lead")(raw, fs, LEADS)
    pacing = fn("pacing_analysis_12lead")(raw, fs, d, LEADS)
    quality = fn("sqi_ecg_12lead")(raw, fs, d, LEADS, pacing=pacing)
    atrial_out = fn("atrial_activity_12lead")(d, fs, pacing=pacing)
    beats = fn("beat_classify_12lead")(raw, fs, d, LEADS, atrial=atrial_out, pacing=pacing, quality=quality)
    return {"delineation": d, "pacing": pacing, "quality": quality, "atrial": atrial_out, "beats": beats}


# ------------------------------------------------------------------------------------------------- case helpers
# the steps of the chain, called again with the chain's inputs (so that the call of the case is the real one)
def _clusters(rec):
    c = chain(rec)
    return fn("beat_clustering_correlation")(c["x"], c["fs"], c["r"])


def _delineate(rec):
    c = chain(rec)
    return fn("ecg_delineate_avg_beat")(c["avg"], c["fs"], c["center"], c["rr_ms"], None, list(SV_LEADS), c["rr_ms"])


def _cancel(rec):
    c = chain(rec)
    pb = c["per_beat"]
    return fn("qrst_cancel_template")(c["x"], c["fs"], c["pos"], c["clusters"][0], pb["qrs_onset"], pb["qrs_offset"],
                                      pb["t_offset"], c["next_p_onset"])


def _per_beat_median(rec, given=False):
    c = chain(rec)
    pos = c["pos"][c["normal"]]
    kw = {"avg_delineation": c["dl"]} if given else {}
    return fn("ecg_delineate_per_beat_median")(c["avg"], c["fs"], c["center"], ecg=c["x"],
                                               positions=pos[None, :] if given else pos, rr_ms=c["rr_ms"],
                                               sv_leads=list(SV_LEADS), next_ms=c["rr_ms"], **kw)


#: the limits of the stored serial case of ecg_features_12lead (uV, uV, uV, uV, ms; none has a default)
FEATURE_NOTCH_DIP_UV, FEATURE_JPOINT_CHANGE_UV, FEATURE_PTA_CHANGE_UV = 20.0, 50.0, 20.0
FEATURE_P_AMP_CHANGE_UV, FEATURE_P_DUR_CHANGE_MS = 20.0, 10.0
#: the per-lead features of an earlier ECG that the serial features read
FEATURE_PRIOR_KEYS = ("STJ_uV", "PTa_shift_uV", "P_amp_uV", "P_lead_dur_ms")


@_not_recorded
def _features_prior():
    """The features of an earlier ECG of the patient for the serial case: those of the paced copy of ecg_0006,
    cut to the per-lead entries the serial features read (a smaller stored call)."""
    f = fn("ecg_features_12lead")(record("ecg_0006_paced")["raw"], 500.0, LEADS)
    return {k: float(v) for k, v in f.items() if k.split("[")[0] in FEATURE_PRIOR_KEYS}


#: the stored cases of ecg_features_12lead for the MATLAB port: ecg_0006 at 250 Hz (Hz), the short record (samples:
#: 2.5 s at 500 Hz), the shift of the second earlier ECG (uV)
FEATURE_FS_250 = 250.0
FEATURE_SHORT_SAMPLES = 1250
FEATURE_PRIOR_SHIFT_UV = 60.0
#: the synthetic ECG without P waves: RR (s), first R peak (s), (center s from the R peak, width s, amplitude uV) of
#: its Q, R, S and T waves, the seed of its noise
NO_P_RR_S, NO_P_FIRST_R_S = 0.75, 0.4
NO_P_WAVES = ((-0.02, 0.008, -80.0), (0.0, 0.010, 1200.0), (0.03, 0.012, -250.0), (0.28, 0.045, 300.0))
NO_P_SEED = 13


@functools.cache
def ecg_0006_250hz():
    """ecg_0006 at 250 Hz: the mean of each pair of samples (a two-sample boxcar against aliasing, then every
    second sample), uV."""
    raw = record("ecg_0006")["raw"]
    return 0.5 * (raw[:, 0::2] + raw[:, 1::2])


@functools.cache
def no_p_synthetic():
    """12 leads x samples (uV) at LBBB_FS: regular QRS-T beats of Gaussian pulses (NO_P_WAVES) with no P wave (as in
    a junctional rhythm), the gains and noise of lbbb_synthetic."""
    fs = LBBB_FS
    n = int(np.floor(LBBB_S * fs + 1e-9))
    t = np.arange(n) / fs
    rng = np.random.default_rng(NO_P_SEED)
    x = np.zeros(n)
    for tr in np.arange(NO_P_FIRST_R_S, LBBB_S - NO_P_FIRST_R_S, NO_P_RR_S):
        for c, w, a in NO_P_WAVES:
            x += a * np.exp(-0.5 * ((t - tr - c) / w) ** 2)
    return np.asarray(LBBB_GAINS)[:, None] * x[None] + LBBB_NOISE_UV * rng.standard_normal((len(LEADS), n))


@_not_recorded
def _features_prior_shifted():
    """The earlier ECG of _features_prior with every value FEATURE_PRIOR_SHIFT_UV higher: a second earlier ECG."""
    return {k: v + FEATURE_PRIOR_SHIFT_UV for k, v in _features_prior().items()}


@_not_recorded
def _features_delineation():
    """The parts of lbbb_synthetic's delineation that ecg_features_12lead reads (a smaller stored call)."""
    d = lbbb_delineation()
    return {k: d[k] for k in ("leads", "avg_beat", "r_peaks", "named_points")}


@_not_recorded
def _fusion_estimates(ref):
    """Estimates (ms from the aligned R peak) of the methods of the shipped calibration of `ref`: plausible points,
    one method without a P onset and one far from the others at the T end (left out by the gate)."""
    from oset.ecg.delineation.ecg_delineate_fusion_bayes import _load_calibration
    cal = _load_calibration(None, ref)["references"][ref]
    names = list(cal["methods"])
    base = {"p_onset": -180.0, "p_offset": -90.0, "qrs_onset": -40.0, "qrs_offset": 52.0, "t_offset": 360.0}
    est = {}
    for i, m in enumerate(names):
        est[m] = {k: v + 2.0 * i for k, v in base.items()}         # ms: a 2 ms step between methods
    est[names[1]]["p_onset"] = None
    est[names[-1]]["t_offset"] = 460.0                             # ms: 100 ms late, beyond the 40 ms gate
    return est


def _fit_synthetic(n):
    """Correlated errors (ms) of three methods on n records, with missing points and one outlying record."""
    rng = np.random.default_rng(3)
    common = 6.0 * rng.standard_normal(n)
    e = {"a": 2.0 + common + 3.0 * rng.standard_normal(n), "b": -4.0 + 0.5 * common + 5.0 * rng.standard_normal(n),
         "c": 1.0 + 8.0 * rng.standard_normal(n)}
    e["b"][::7] = np.nan                                           # every 7th record without the point
    e["c"][0] = 200.0                                              # ms: an outlier, trimmed from the covariance
    return fn("ecg_delineate_fusion_bayes_fit")(e, ["a", "b", "c"])


# the generic BLUE fusion: three methods (units: ms); the covariance is well conditioned (eigenvalues 3.8 to 16.2) and
# its unconstrained weights are all positive, so the three-method subset wins by a clear margin
BLUE_COV = np.array([[4.0, 1.0, 0.5], [1.0, 9.0, -1.0], [0.5, -1.0, 16.0]])     # ms^2
BLUE_BIAS = [0.5, -1.0, 2.0]                                                    # ms
BLUE_VALUES = np.array([[10.0, 12.0, 9.0], [3.0, np.nan, 6.5], [np.nan, np.nan, -2.0], [np.nan] * 3,
                        [0.25, -1.5, 1.75]])                                    # ms: rows with missing methods
BLUE_VALUES_OUTLIER = np.array([[10.0, 12.0, 9.0], [10.0, 11.0, 40.0], [0.25, -1.5, 1.75]])  # ms: row 1, c far out
# ms: the gate; in row 1, c lies 26 ms from the median of the corrected values, a and b within 2.5 ms
BLUE_GATE = 10.0
BLUE_FIT_RECORDS = 40           # records of the fit's error matrix
BLUE_FIT_MIN_RECORDS_COV = 2    # records per covariance entry: 12 needed, enough complete records (covariance)
BLUE_FIT_MIN_RECORDS_UNI = 10   # records per covariance entry: 60 needed, too few (univariate)


def _blue_cal(cov):
    """A calibration of the three methods (the run-time keys only)."""
    return {"method_names": ["a", "b", "c"], "bias": list(BLUE_BIAS), "cov": np.asarray(cov, float).tolist()}


def _blue_errors():
    """Correlated errors (ms) of three methods on BLUE_FIT_RECORDS records, with missing values and an outlier."""
    rng = np.random.default_rng(17)
    common = 4.0 * rng.standard_normal(BLUE_FIT_RECORDS)
    e = np.column_stack([1.0 + common + 2.0 * rng.standard_normal(BLUE_FIT_RECORDS),
                         -2.0 + 0.5 * common + 3.0 * rng.standard_normal(BLUE_FIT_RECORDS),
                         0.5 + 5.0 * rng.standard_normal(BLUE_FIT_RECORDS)])
    e[::6, 1] = np.nan                                              # every 6th record without method b
    e[3, 2] = np.nan
    e[5, 0] = 80.0                                                  # ms: an outlier, trimmed from the covariance
    return e


def _blue_fit(min_records):
    return fn("fusion_blue_fit")(_blue_errors(), ["a", "b", "c"], sd_floor=0.5, min_records_per_entry=min_records,
                                 quantity="qrs_onset", units="ms", reference="synthetic",
                                 provenance={"dataset": "synthetic", "split": "all"})


@functools.cache
@_not_recorded
def _blue_fitted_cached(min_records):
    return _blue_fit(min_records)


def _blue_fitted(min_records):
    """A fitted calibration (built outside the recording), a fresh copy per call."""
    return copy.deepcopy(_blue_fitted_cached(min_records))


def _wavedet(rec):
    c = chain(rec)
    return fn("ecg_delineate_wavedet")(c["x"], c["fs"], c["r"])


def _nsca(rec, keep=None):
    c = chain(rec)
    g = c["dl"]["global"]
    ctr = c["center"]
    win = {"qrs": (g["qrs_onset"] - ctr, g["qrs_offset"] - ctr)}
    if g.get("t_onset") is not None:
        win["t"] = (g["t_onset"] - ctr, g["t_offset"] - ctr)
    if g.get("p_onset") is not None:
        win["p"] = (g["p_onset"] - ctr, g["p_offset"] - ctr)
    return fn("ecg_wave_components_nsca")(c["x"][list(SV_LEADS)], c["pos"][c["normal"]], win, keep=keep)


def _hg(rec, lead, wave, k=3.0, params=None):
    y, pt, g = _lead_points(rec, lead)
    fs = chain(rec)["fs"]
    if wave == "t":
        a, b = pt.get("t_onset", g["t_onset"]), pt.get("t_offset", g["t_offset"])
        a = g["t_onset"] if a is None else a
        b = g["t_offset"] if b is None else b
        pk = a + int(np.argmax(np.abs(y[a:b + 1] - y[a])))
        lo, hi = max(g["qrs_offset"], a - (b - a) // 2), min(len(y) - 1, b + (b - a) // 2)
    else:
        a, b = g["p_onset"], g["p_offset"]
        pk = a + int(np.argmax(np.abs(y[a:b + 1] - y[a])))
        lo, hi = max(0, a - (b - a) // 2), g["qrs_onset"]
    pol = 1 if y[pk] >= y[a] else -1
    return fn("half_gaussian_bounds")(y, fs, pk, lo, hi, pol, k, params)


def _hg_window(rec, lead):
    """The T-wave inputs of half_gaussian_bounds in one lead: (y, fs, peak, lo, hi, pol)."""
    y, pt, g = _lead_points(rec, lead)
    a, b = pt.get("t_onset", g["t_onset"]), pt.get("t_offset", g["t_offset"])
    a = g["t_onset"] if a is None else a
    b = g["t_offset"] if b is None else b
    pk = a + int(np.argmax(np.abs(y[a:b + 1] - y[a])))
    lo, hi = max(g["qrs_offset"], a - (b - a) // 2), min(len(y) - 1, b + (b - a) // 2)
    return y, chain(rec)["fs"], pk, lo, hi, (1 if y[pk] >= y[a] else -1)


def _env_peak(rec, wave, order=4):
    c = chain(rec)
    g = c["dl"]["global"]
    env = c["dl"]["curves"][wave + "_rms"]
    return fn("envelope_poly_peak")(env, g[wave + "_onset"], g[wave + "_offset"], order)


def _tp_line(rec, lead):
    y, _pt, g = _lead_points(rec, lead)
    tp_ms = 60.0                                # ms: the TP segment after the T end
    return fn("segment_line")(y, g["t_offset"], g["t_offset"] + round(tp_ms * chain(rec)["fs"] / 1000.0))


def _model(rec, lead, side, shape=None, poly=False):
    y, fs, pk, lo, hi, pol = _hg_window(rec, lead)
    if poly:
        return fn("model_curve")(y, len(y), poly=(pk, hi, 3))
    hg = fn("half_gaussian_bounds")(y, fs, pk, lo, hi, pol, 3.0, None if shape is None else {"shape": shape})
    return fn("model_curve")(y, len(y), hg=hg, side=side)


def _tangent(rec, lead, side, baseline):
    y, fs, pk, lo, hi, pol = _hg_window(rec, lead)
    hg = fn("half_gaussian_bounds")(y, fs, pk, lo, hi, pol)
    level = hg["level_" + side]
    if baseline == "line":
        return fn("tangent_baseline_bound")(y, fs, pk, lo, hi, pol, side, None, _tp_line(rec, lead))
    if baseline == "curve":
        return fn("tangent_baseline_bound")(y, fs, pk, pk, hi, pol, side, level,
                                            curve=fn("model_curve")(y, len(y), hg=hg, side=side))
    return fn("tangent_baseline_bound")(y, fs, pk, lo, hi, pol, side, level)


def _st_level(rec, lead, model, ref):
    y, pt, g = _lead_points(rec, lead)
    return fn("st_level_model")(y, chain(rec)["fs"], pt.get("qrs_onset", g["qrs_onset"]),
                                pt.get("qrs_offset", g["qrs_offset"]), g.get("t_onset"), g.get("p_offset"),
                                60.0 if model == "quad" else 80.0, model, ref)


def _qrs_waves(rec, lead):
    y, _pt, g = _lead_points(rec, lead)
    return fn("qrs_wave_segments")(y, chain(rec)["fs"], g["qrs_onset"], g["qrs_offset"])


def _rs(rec, lead):
    return fn("rs_interval")(_qrs_waves(rec, lead)["waves"], chain(rec)["dl"]["global"]["qrs_onset"],
                             chain(rec)["fs"])


def _with_qrs(rec, lead, func):
    y, _pt, g = _lead_points(rec, lead)
    return fn(func)(y, chain(rec)["fs"], g["qrs_onset"], g["qrs_offset"])


def _notches(rec, lead):
    y, _pt, _g = _lead_points(rec, lead)
    waves = _qrs_waves(rec, lead)
    if not waves["waves"]:
        return None
    w = max(waves["waves"], key=lambda v: abs(v["amp_uV"]))
    return fn("wave_notches")(y, chain(rec)["fs"], w["start"], w["end"], w["sign"], waves["level"])


def _st_shape(rec, lead):
    y, _pt, g = _lead_points(rec, lead)
    return fn("st_segment_shape")(y, chain(rec)["fs"], g["qrs_offset"], st_end=g.get("t_onset"),
                                  t_peak=g.get("t_peak"), level=float(y[g["qrs_onset"]]))


def _t_morph(rec, lead):
    y, _pt, g = _lead_points(rec, lead)
    if g.get("t_onset") is None:
        return None
    return fn("t_wave_morphology")(y, chain(rec)["fs"], g["qrs_offset"], g["t_peak"], g["t_offset"],
                                   level=float(y[g["qrs_onset"]]))


def _p_notches(rec, lead):
    y, _pt, g = _lead_points(rec, lead)
    if g.get("p_onset") is None:
        return None
    return fn("p_wave_notches")(y, chain(rec)["fs"], g["p_onset"], g["p_offset"])


def _epsilon(rec, lead):
    y, _pt, g = _lead_points(rec, lead)
    return fn("epsilon_wave_detect")(y, chain(rec)["fs"], g["qrs_offset"], st_end=g.get("t_onset"))


def _transition(rec):
    r_uv, s_uv = [], []
    for lead in range(6, 12):
        waves = _qrs_waves(rec, lead)["waves"]
        r_uv.append(max([w["amp_uV"] for w in waves if w["sign"] > 0], default=0.0))
        s_uv.append(min([w["amp_uV"] for w in waves if w["sign"] < 0], default=0.0))
    return fn("precordial_transition")(r_uv, s_uv)


def _axis(rec, gain=None):
    c = chain(rec)
    g = c["dl"]["global"]
    net = [float(np.sum(c["avg"][lead, g["qrs_onset"]:g["qrs_offset"] + 1] - c["avg"][lead, g["qrs_onset"]]))
           for lead in (0, 5)]
    return fn("ecg_frontal_axis")(*net) if gain is None else fn("ecg_frontal_axis")(*net, augmented_gain=gain)


def _vcg_window(rec, func, wave="qrs", frac=0.0, fs=False, **kw):
    c = chain(rec)
    g = c["dl"]["global"]
    v = _vcg_avg(rec)
    a, b = (g["qrs_onset"], g["qrs_offset"]) if wave == "qrs" else (g["t_onset"], g["t_offset"])
    start, stop = a + frac, b - frac
    if fs:
        return fn(func)(v, c["fs"], start, stop, **kw)
    return fn(func)(v, start, stop, **kw)


def _event_select(rec):
    c, at = chain(rec), atrial(rec)
    det = at["detect"]
    on = at["onsets"]
    corr = np.asarray(det[1]["corr"], dtype=float)
    pb = c["per_beat"]
    beat_of = np.full(on.size, -1)
    for j, p in enumerate(pb["p_onset"]):
        if np.isfinite(p):
            k = np.flatnonzero(np.abs(on - p) <= round(0.02 * c["fs"]))
            if k.size:
                beat_of[k[0]] = j
    march = at["march"]
    on_rhythm = np.zeros(on.size, dtype=bool)
    if march["accepted"]:
        order = np.argsort(on, kind="stable")
        on_rhythm[order] = np.asarray(march["on_grid"], dtype=bool)
    return fn("atrial_event_select")(on, corr, beat_of, pb["qrs_onset"], pb["qrs_offset"], pb["t_offset"], c["fs"],
                                     c["x"].shape[1], on_rhythm, c["cancel"][1])


def _av(rec):
    c = chain(rec)
    keep, _, _beat_p = _event_select(rec)
    on = atrial(rec)["onsets"]
    p_on = np.sort(on[keep])
    q = c["per_beat"]["qrs_onset"]
    q = np.where(np.isfinite(q), q, c["r"] - round(0.04 * c["fs"]))
    return fn("av_conduction_pattern")(p_on, q, c["fs"], eligible=c["normal"])


def _av_synthetic(ratio):
    fs = 500.0
    p = np.arange(0.5, 9.5, 0.4) * fs
    q = p[::ratio] + 0.16 * fs
    return fn("av_conduction_pattern")(p, q, fs)


def _av_wenckebach():
    fs = 500.0
    p = np.arange(0.4, 9.6, 0.8) * fs
    pr = np.tile([0.16, 0.22, 0.26, np.nan], 4)[:p.size] * fs
    q = (p + pr)[np.isfinite(pr)]
    return fn("av_conduction_pattern")(p, q, fs)


def _av_dissociation():
    fs = 500.0
    p = np.arange(0.3, 9.7, 0.7) * fs
    q = np.arange(0.5, 9.7, 1.3) * fs
    return fn("av_conduction_pattern")(p, q, fs)


def _beat_class(rec, atrial="discrete_p", paced=False):
    c = chain(rec)
    fs = c["fs"]
    pb = c["per_beat"]
    qrs_ms = (pb["qrs_offset"] - pb["qrs_onset"]) * 1000.0 / fs
    pr_ms = (pb["qrs_onset"] - pb["p_onset"]) * 1000.0 / fs
    p_corr = np.array([cc.get("p", np.nan) for cc in c["beat_points"][1]], dtype=float)
    kinds = None
    if paced:
        kinds = fn("pace_spike_classify")(c["pace_detect"][0], c["r"], fs, pb["qrs_onset"])[2]
    return fn("beat_class_rhythm")(c["r"], fs, c["normal"], qrs_ms, pr_ms, p_corr, kinds, atrial)


def _beat_class_synthetic():
    fs = 500.0
    rr = np.array([0.8, 0.8, 0.8, 0.5, 1.1, 0.8, 0.8, 1.3, 0.8, 0.8, 0.45, 0.8]) * fs
    r = np.round(np.cumsum(np.r_[0.3 * fs, rr])).astype(int)
    dominant = np.ones(r.size, dtype=bool)
    dominant[[4, 8]] = False
    qrs = np.full(r.size, 90.0)
    qrs[[4, 8]] = 150.0
    pr = np.full(r.size, 160.0)
    pr[[4, 8]] = np.nan
    pr[11] = 120.0
    p_corr = np.full(r.size, 0.95)
    p_corr[11] = 0.5
    return fn("beat_class_rhythm")(r, fs, dominant, qrs, pr, p_corr)


def _march_synthetic():
    fs = 500.0
    n = int(10 * fs)
    t = np.arange(0.35, 9.8, 0.62) * fs
    hidden = np.zeros(n, dtype=bool)
    for k in range(0, n, int(0.9 * fs)):
        hidden[k:k + int(0.12 * fs)] = True
    seen = np.array([v for v in t if not hidden[int(v)]])
    extra = np.array([1.11, 4.47]) * fs
    return fn("atrial_rhythm_march")(np.r_[seen, extra][::-1], fs, n, hidden=hidden)


def _lag_corr(rec):
    c = chain(rec)
    rr = c["rr_ms"] * c["fs"] / 1000.0
    return fn("masked_lag_correlation")(c["cancel"][0], c["fs"], [rr / 2, rr / 3, rr], c["cancel"][1])


def _twa(rec):
    c = chain(rec)
    pb = c["per_beat"]
    return fn("t_wave_alternans_index")(c["x"], c["fs"], pb["qrs_onset"], pb["t_onset"], pb["t_offset"],
                                        usable=c["normal"], min_beats=4)


def _twa_synthetic():
    fs = 500.0
    n_beats, rr = 12, 400
    n = n_beats * rr + 200
    x = np.zeros((2, n))
    t = np.arange(n)
    qon, ton, toff = [], [], []
    for k in range(n_beats):
        r0 = 100 + k * rr
        amp = 300.0 + (40.0 if k % 2 else -40.0)
        x[:, :] += np.vstack([1.0, -0.5])[:, :] * 1000.0 * np.exp(-0.5 * ((t - r0) / 4.0) ** 2)
        x[:, :] += np.vstack([1.0, 0.5])[:, :] * amp * np.exp(-0.5 * ((t - r0 - 150) / 25.0) ** 2)
        qon.append(r0 - 20)
        ton.append(r0 + 80)
        toff.append(r0 + 230)
    return fn("t_wave_alternans_index")(x, fs, np.array(qon, float), np.array(ton, float), np.array(toff, float))
