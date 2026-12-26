"""Unit tests of the fixes agreed in the OSET review of the step-1 functions (28 items, batches 1-3), ported from the
ecg-diagnosis project (tests/delineate/test_oset_review_rq942.py, RQ-942). One test per behavior fix; each fails on
the code before the fix. The test number is the item number of the review.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import importlib
import inspect
import warnings

import numpy as np
import pytest
import stored_reference

from oset.ecg.beats.avg_beat_multilead import avg_beat_multilead
from oset.ecg.beats.avg_beat_trimmed_multilead import avg_beat_trimmed_multilead
from oset.ecg.beats.beat_clustering_correlation import beat_clustering_correlation
from oset.ecg.beats.beat_select_similar import beat_select_similar
from oset.ecg.delineation.ecg_beat_points_template import ecg_beat_points_template
from oset.ecg.delineation.ecg_delineate_avg_beat import _finite_or_none, _first_set
from oset.ecg.delineation.ecg_delineate_wavedet import ecg_delineate_wavedet
from oset.ecg.delineation.ecg_wave_components_nsca import ecg_wave_components_nsca
from oset.ecg.delineation.half_gaussian_bounds import half_gaussian_bounds, tangent_baseline_bound
from oset.ecg.delineation.model_curve import model_curve
from oset.ecg.features._vcg_window import window_knots
from oset.ecg.features.ecg_frontal_axis import ecg_frontal_axis
from oset.ecg.features.st_level_model import st_level_model
from oset.ecg.features.t_wave_alternans_index import t_wave_alternans_index
from oset.ecg.features.vcg_max_vector import vcg_max_vector
from oset.ecg.morphology._morphology_common import split_signed
from oset.ecg.morphology.epsilon_wave_detect import epsilon_wave_detect
from oset.ecg.morphology.p_wave_notches import p_wave_notches
from oset.ecg.morphology.qrs_delta_wave import qrs_delta_wave
from oset.ecg.morphology.qrs_wave_segments import qrs_wave_segments
from oset.ecg.morphology.st_segment_shape import st_segment_shape
from oset.ecg.morphology.t_wave_morphology import t_wave_morphology
from oset.ecg.morphology.terminal_qrs_notch_slur import terminal_qrs_notch_slur
from oset.ecg.morphology.wave_notches import wave_notches
from oset.ecg.pacing.pace_spike_classify import pace_spike_classify
from oset.ecg.rhythm.atrial_event_select import atrial_event_select
from oset.ecg.rhythm.atrial_peak_detect import atrial_peak_detect
from oset.ecg.rhythm.atrial_rhythm_march import atrial_rhythm_march
from oset.ecg.rhythm.av_conduction_pattern import av_conduction_pattern
from oset.ecg.rhythm.beat_class_rhythm import beat_class_rhythm
from oset.generic.filters.baseline_knot_lines import baseline_knot_lines

FS = 1000.0                 # Hz, sampling rate of the synthetic inputs
NAN = float("nan")
# the delineator module (the package exports a function of the same name)
AVG_BEAT = importlib.import_module("oset.ecg.delineation.ecg_delineate_avg_beat")


def _delineate_stored(case, **params):
    """ecg_delineate_avg_beat on the stored call of one of its reference cases, with `params` overriding."""
    args, kwargs = stored_reference.load_call(stored_reference.REF_DATA / "ecg_delineate_avg_beat" / f"{case}.mat")
    args, kwargs = list(args), dict(kwargs)
    if len(args) > 4:                       # params is the fifth positional argument
        args[4] = dict(args[4] or {}, **params)
    else:
        kwargs["params"] = dict(kwargs.get("params") or {}, **params)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return AVG_BEAT.ecg_delineate_avg_beat(*args, **kwargs)


# ------------------------------------------------------------------ batch 1
def test_1_ref_window_zero_uses_no_dominant_rr():
    rr_ms = [1000, 1000, 1000, 600, 1400]                  # ms, RR intervals of six dominant beats
    r = np.concatenate([[0], np.cumsum(rr_ms)])
    _, info = beat_class_rhythm(r, FS, np.ones(r.size, bool), ref_window=0)
    beat = 3                                               # the beat before the short RR
    # no dominant RR window: the mean of the RR intervals before and after the beat (was the median of all before)
    assert info["reference_rr_ms"][beat] == pytest.approx(0.5 * (rr_ms[beat - 1] + rr_ms[beat]))


def test_2_hidden_corr_min_only_inside_hidden():
    n = 3000                                               # samples
    corr_min, hidden_corr_min, corr = 0.8, 0.5, 0.6        # unitless correlations
    on = [500.0, 1500.0]                                   # samples: one candidate outside, one inside `hidden`
    hidden_from, hidden_to = 1400, 1600                    # samples: the QRS-T span where a P wave may hide
    qrs_on, qrs_off = [2900.0], [2950.0]                   # samples: the one beat, after both candidates
    hidden = np.zeros(n, bool)
    hidden[hidden_from:hidden_to] = True
    keep, reason, _ = atrial_event_select(on, [corr, corr], [-1, -1], qrs_on, qrs_off, [NAN], FS, n,
                                          hidden=hidden, corr_min=corr_min, hidden_corr_min=hidden_corr_min,
                                          drop_incomplete=False)
    assert keep.tolist() == [False, True]
    assert reason == ["residue", "morphology"]


def test_3_pace_spike_beat_searched_on_r_peaks():
    # beat 0 without a QRS onset (its reference is the R peak), beat 1 with an onset before it: the mixed
    # reference points are not sorted, a binary search on them missed beat 0
    spikes, r_peaks, onsets = [990], [1000, 1100], [None, 950]     # samples
    _, beat_of, _ = pace_spike_classify(spikes, r_peaks, FS, qrs_onsets=onsets)
    assert beat_of.tolist() == [0]
    with pytest.raises(ValueError, match="increasing"):
        pace_spike_classify(spikes, r_peaks[::-1], FS)
    # a NaN R peak has its own error: with several peaks it gave "must be increasing", alone none
    for bad in ([NAN], [1000, NAN]):
        with pytest.raises(ValueError, match="r_peaks must be finite"):
            pace_spike_classify(spikes, bad, FS)


def test_4_frontal_axis_range_excludes_minus_180():
    half_turn_deg = 180.0                       # deg, the closed end of the range (-180, 180]
    assert ecg_frontal_axis(-1.0, -0.0) == half_turn_deg


def test_5_vcg_max_vector_skips_nan():
    largest_mV = 3.0                            # mV, X of the largest vector, at the last sample
    loop = np.array([[1.0, NAN, largest_mV], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    last = loop.shape[1] - 1
    k, v = vcg_max_vector(loop, 0, last)
    assert k == last and v[0] == largest_mV
    k, v = vcg_max_vector(np.full(loop.shape, NAN), 0, last)
    assert np.isnan(k) and np.all(np.isnan(v))


def test_6_beat_select_fallback_is_stable():
    n_beats, period, width = 40, 50, 20         # count, samples, samples
    beat = np.sin(np.linspace(0, np.pi, width))
    x = np.tile(np.concatenate([beat, np.zeros(period - width)]), n_beats)[None, :]
    pos = np.arange(n_beats) * period + width // 2
    impossible_corr = 2.0                       # unitless: no beat passes, the min_keep fallback decides
    min_keep = 3                                # count
    keep, _, _ = beat_select_similar(x, pos, -width // 2, width // 2 - 1, min_corr=impossible_corr,
                                     min_keep=min_keep)
    assert np.flatnonzero(keep).tolist() == list(range(min_keep))


def test_7_average_beats_nan_aware_per_lead():
    n, lead1_uV, nan_at = 100, 2.0, 30          # samples, uV (lead 1's constant level), sample
    peaks, half = [20, 30, 40, 50], 5           # samples: four beats, 5 samples on each side
    x = np.vstack([np.ones(n), lead1_uV * np.ones(n)])
    x[1, nan_at] = NAN                          # one NaN sample in lead 1 only
    for fn in (avg_beat_trimmed_multilead, avg_beat_multilead):
        avg, cover = fn(x, peaks, half, half)
        assert cover.shape == (2 * half + 1,)
        assert np.all(np.isfinite(avg)) and np.allclose(avg[1], lead1_uV)
        # the minimum over leads: lead 1 lost one beat at one sample
        assert cover.min() == len(peaks) - 1 and cover.max() == len(peaks)


def test_7_min_beats_applied_per_lead():
    n, half, nan_at, min_beats = 100, 5, 30, 3   # samples, samples, sample, count
    peaks = [20, 30, 40, 50]                    # samples: four beats
    x = np.ones((2, n))
    x[1, [nan_at, nan_at + 10]] = NAN           # lead 1 loses two of the four beats at the same window sample
    k = half + (nan_at - peaks[1])              # that window sample (the beats at 30 and 40 hit it)
    for fn in (avg_beat_trimmed_multilead, avg_beat_multilead):
        avg, cover = fn(x, peaks, half, half, min_beats=min_beats)
        # lead 1 has 2 < min_beats beats there: NaN in lead 1 only; lead 0 keeps its 4 beats
        assert np.isnan(avg[1, k]) and np.isfinite(avg[0, k])
        assert np.isfinite(np.delete(avg[1], k)).all() and np.isfinite(avg[0]).all()
        assert cover[k] == len(peaks) - 2


def test_8_clustering_window_outside_record_and_order():
    n, period = 2000, 20.0                      # samples
    peaks = [500, 1000, 1500, 2500]             # samples: the last beat lies past the end of the record
    x = np.sin(np.arange(n) / period)[None, :]
    labels, _, _ = beat_clustering_correlation(x, FS, peaks)
    assert labels.size == len(peaks)
    assert labels[-1] == -1                     # since 5.1.0: a beat outside the record is incomplete, in no cluster
    labels, _, corr = beat_clustering_correlation(x, FS, peaks, exclude_incomplete=False)
    assert labels[-1] == labels.max() > 0 and corr[-1] == 1.0   # OSET 5.0.0: a cluster of its own
    with pytest.raises(ValueError, match="increasing"):
        beat_clustering_correlation(x, FS, peaks[1::-1])


def test_9_t_wave_alternans_edges():
    n_beats, period = 8, 100                    # count, samples
    x = np.tile(np.arange(period, dtype=float), n_beats)[None, :]
    q_at, t_on, t_off = 10.0, 30, 60            # samples: QRS onset in the period, T window after it
    q = np.arange(n_beats) * period + q_at
    to, tf = q + t_on, q + t_off
    with warnings.catch_warnings():
        warnings.simplefilter("error")          # an empty T window gives NaN without a RuntimeWarning
        to2, tf2 = to.copy(), tf.copy()
        neg_on, first_off = -5.0, 20.0          # samples: a negative onset is clipped at 0 (it read from the end)
        to2[0], tf2[0] = neg_on, first_off
        amp, _, nb = t_wave_alternans_index(x, FS, q, to2, tf2)
        assert nb == n_beats and np.all(np.isfinite(amp))
        to3, tf3 = to.copy(), tf.copy()
        past_on, past_off = 5000.0, 5050.0      # samples: a T window with no sample in the record
        to3[-1], tf3[-1] = past_on, past_off
        amp, _, _ = t_wave_alternans_index(x, FS, q, to3, tf3)
        assert np.all(np.isnan(amp))
    amp, _, nb = t_wave_alternans_index(x, FS, q, to, tf, usable=[NAN] * n_beats)
    assert nb == 0 and np.all(np.isnan(amp))   # NaN in `usable` is False (bool(NaN) is True)


def test_10_epsilon_without_qrs_offset():
    n = 200                                     # samples
    r = epsilon_wave_detect(np.zeros(n), FS, None)
    assert r["present"] is None and r["index"] is None and np.isnan(r["height_uV"])


def test_10b_epsilon_signature_matches_matlab():
    """params is the 4th positional input and st_end keyword-only, as in MATLAB (st_end was 4th)."""
    fs, n, off = 500.0, 300, 100                 # Hz, samples, sample of the QRS offset
    x = np.zeros(n)                              # uV
    x[107:120] = 60.0 * np.hanning(13)           # a 60 uV deflection 14-40 ms after the QRS offset (peak: 113)
    x[120:133] = -20.0 * np.hanning(13)          # its reversal
    x[140:200] = 300.0 * np.hanning(60)          # the T wave
    assert inspect.signature(epsilon_wave_detect).parameters["st_end"].kind is inspect.Parameter.KEYWORD_ONLY
    assert epsilon_wave_detect(x, fs, off)["present"] is True
    assert epsilon_wave_detect(x, fs, off, {"min_uV": 100.0})["present"] is False   # params positional
    assert epsilon_wave_detect(x, fs, off, st_end=112)["present"] is False          # T onset before the wave
    assert epsilon_wave_detect(x, fs, off, None, st_end=135)["index"] == 113
    with pytest.raises(TypeError):
        epsilon_wave_detect(x, fs, off, None, 135)


def test_11_morphology_nan_beat_raises():
    n, w_from, w_to, amp_uV, nan_at = 300, 100, 140, 500.0, 150    # samples, samples, samples, uV, sample
    on, off, peak = 90, 160, 120                # samples: the window around the wave, its middle
    x = np.zeros(n)
    x[w_from:w_to] = np.hanning(w_to - w_from) * amp_uV
    x[nan_at] = NAN
    calls = [lambda: qrs_wave_segments(x, FS, on, off), lambda: qrs_delta_wave(x, FS, on, off),
             lambda: p_wave_notches(x, FS, on, off), lambda: terminal_qrs_notch_slur(x, FS, on, off),
             lambda: epsilon_wave_detect(x, FS, off), lambda: st_segment_shape(x, FS, off),
             lambda: t_wave_morphology(x, FS, w_from, peak, w_to), lambda: wave_notches(x, FS, w_from, w_to, 1, 0.0),
             lambda: split_signed(np.array([1.0, NAN, -1.0]), 0, 0.5)]
    for c in calls:
        with pytest.raises(ValueError, match="beat contains NaN"):
            c()


def test_12_input_checks():
    events, n, short = [100, 900, 1700], 3000, 100      # samples, samples, samples (a mask too short)
    with pytest.raises(ValueError, match="hidden"):
        atrial_rhythm_march(events, FS, n, hidden=np.zeros(short, bool))


def test_13_assoc_share_always_present():
    p_on, qrs_on = [100.0], [300.0]             # samples: one P wave, one beat (the early return)
    out = av_conduction_pattern(p_on, qrs_on, FS)
    assert "assoc_share" in out and np.isnan(out["assoc_share"])


# ------------------------------------------------------------------ batch 2
def test_18_a_sample_index_0_is_set():
    default = 5                                 # sample
    assert _first_set(0, default) == 0 and _first_set(None, default) == default


def test_18_envelope_peak_at_sample_0_is_used(monkeypatch):
    # The three envelope-polynomial sites (the P wave, the global T end, the lead T ends) keep a peak at sample 0:
    # with `x or y` it fell back to the P peak or the last T peak. Every half-Gaussian fit must be centered on it.
    centres = []
    fit = AVG_BEAT.half_gaussian_bounds

    def record(x, fs, peak, a, b, *args, **kwargs):
        centres.append((peak, b))
        return fit(x, fs, peak, a, b, *args, **kwargs)

    monkeypatch.setattr(AVG_BEAT, "envelope_poly_peak", lambda *args, **kwargs: 0)
    monkeypatch.setattr(AVG_BEAT, "half_gaussian_bounds", record)
    out = _delineate_stored("ecg_0006", p_bound_rule="half_gaussian", t_end_rule="half_gaussian",
                            hg_peak_rule="envelope_poly")
    qrs_onset, t_search_end = out["global"]["qrs_onset"], out["curves"]["t_search_end"]
    assert centres and all(peak == 0 for peak, _ in centres)
    assert any(b == qrs_onset for _, b in centres)          # the P site: fitted up to the QRS onset
    assert any(b == t_search_end for _, b in centres)       # the global T site: up to the end of the T search
    assert sum(qrs_onset < b < t_search_end for _, b in centres) > 1     # the lead T sites


def test_18_finite_or_none():
    assert _finite_or_none(None) is None and _finite_or_none(NAN) is None and _finite_or_none(float("inf")) is None
    assert _finite_or_none(0.0) == 0.0 and isinstance(_finite_or_none(np.float64(2.5)), float)


def test_19_t_off_lead_k_after_aha4():
    # ecg_0007: the aha4 rule ends the T wave at the latest lead T end; the 2nd latest lead T end lies after the end of
    # the RMS curve but before the aha4 end. Compared with the RMS curve's end (before the fix), t_off_lead_k = 2
    # moved the aha4 end back to it; compared with the current global T end, it leaves it.
    t_end = {}
    for rule in ("aha4", None):
        for k in (0, 2):
            t_end[rule, k] = _delineate_stored("ecg_0007", t_off_lead_rule=rule, t_off_lead_k=k)["global"]["t_offset"]
    rms_end, second_latest = t_end[None, 0], t_end[None, 2]
    assert rms_end < second_latest < t_end["aha4", 0]
    assert t_end["aha4", 2] == t_end["aha4", 0]


def test_20_no_lag_evaluated_is_not_matched():
    n = 200                                     # samples
    x = np.random.default_rng(0).normal(size=(1, n))
    width, center, at = 100, 50, 45             # samples: template length, its alignment, the beat's alignment
    points = {"qrs_onset": 10, "qrs_offset": 20}            # samples on the template
    lag_ms = {"qrs": 2.0}                       # ms: too narrow for the matched segment to fit at the record start
    pts, cc = ecg_beat_points_template(x, FS, [at], x[:, :width], center, points, lag_ms=lag_ms,
                                       min_corr=-np.inf)
    assert "qrs_onset" not in pts[0] and cc[0]["qrs"] == -np.inf


def test_21_knots_must_be_integers():
    n, knots, fraction = 10, [2.0, 7.0], [2.5]  # samples, samples (integral floats), sample
    x = np.arange(float(n))
    y, _ = baseline_knot_lines(x, knots)
    assert np.allclose(y, 0.0)
    for bad in (fraction, [NAN]):
        with pytest.raises(ValueError, match="integer"):
            baseline_knot_lines(x, bad)


def test_22_fixed_key_sets():
    n, peak, sd = 200, 100, 10.0                # samples
    t = np.arange(float(n))
    wave = np.exp(-0.5 * ((t - peak) / sd) ** 2)
    full = half_gaussian_bounds(wave, FS, peak, 0, n - 1)
    short = half_gaussian_bounds(wave, FS, peak, peak - 1, n - 1)    # a left side of 2 samples: not fitted
    assert set(short) == set(full)
    assert short["onset"] is None and np.isnan(short["level_left"]) and np.isnan(short["k_left"])
    assert tangent_baseline_bound(wave, FS, peak, peak - 1, n - 1, +1, "left", short["level_left"]) is None
    n_nsca, beats, qrs_win = 500, [100, 300], (-10, 10)      # samples
    x = np.random.default_rng(1).normal(size=(2, n_nsca))
    assert ecg_wave_components_nsca(x, beats, {"P": None, "QRS": qrs_win})["P"] is None

    # NaN fit fields: model_curve has no model of the side that is not fitted, and models the fitted one
    assert model_curve(wave, n, hg=short, side="left") is None
    assert model_curve(wave, n, hg=short, side="right").shape == (n,)
    # waves and segments too short to measure: NaN numbers (wave_notches' peak_uV was 0.0), None labels
    beat = np.zeros(n)
    wn = wave_notches(beat, FS, peak, peak + 1, 1, 0.0)
    assert wn["peak"] is None and np.isnan(wn["peak_uV"])
    st = st_segment_shape(beat, FS, peak, st_end=peak + 1)
    assert np.isnan(st["end_uV"]) and np.isnan(st["change_uV"]) and np.isnan(st["sagitta_uV"])
    assert st["slope"] is None and st["curvature"] is None


# ------------------------------------------------------------------ batch 3 (wavedet)
# the wavedet port is an optional extra (package oset_wavedet, third_party/wavedet/): skipped without it
def _wavedet_module(name):
    pytest.importorskip("oset_wavedet", reason='the wavedet port is optional: pip install ./third_party/wavedet/python')
    return importlib.import_module(f"oset_wavedet.{name}")


def test_25_wavedet_nsamp_below_overlap():
    _wavedet_module("ecg_delineate_wavedet")
    fs = 360.0                                  # Hz
    n, r, amp_uV, nsamp = 4000, [1000, 2000, 3000], 1000.0, 367     # samples, samples, uV, samples
    x = np.zeros(n)
    x[r] = amp_uV
    with pytest.raises(ValueError, match="at least"):
        ecg_delineate_wavedet(x, fs, r, params={"nsamp": nsamp})


def test_26_wavedet_t_wave_with_one_extremum():
    _classify = _wavedet_module("_twave")._classify
    p = _wavedet_module("ecg_delineate_wavedet")._params(None)
    n = 120                                     # samples
    t = np.arange(n)
    n_scales, scale = 5, 4                      # count; the WT scale of the T search
    beg, end, at, sd = 10, 90, 50, 6.0          # samples: the T window, the extremum, its width
    w = np.zeros((n, n_scales))
    dip_at, dip_sd, dip_amp = 30, 3.0, 0.01     # samples, samples, unitless: a negative dip below umbralsig
    w[:, scale - 1] = np.exp(-0.5 * ((t - at) / sd) ** 2) - dip_amp * np.exp(-0.5 * ((t - dip_at) / dip_sd) ** 2)
    fs = 250.0                                  # Hz
    t_at = int(np.flatnonzero(np.diff(np.sign(w[beg:at, scale - 1])) > 0)[-1]) + beg + 1    # the WT's zero crossing
    # only a maximum: the positive branch, "only upwards" (tipoT 2), T at the zero crossing before the maximum
    T, Tprima, picon, picoff, tipo = _classify(w, beg, end, at, None, 1.0, None, scale, scale, scale, fs, p, False)
    assert (T, Tprima, picon, picoff, tipo) == (t_at, None, None, at, 2)
    # only a minimum: the negative branch, "only downwards" (tipoT 3), its mirror
    T, Tprima, picon, picoff, tipo = _classify(-w, beg, end, None, at, None, 1.0, scale, scale, scale, fs, p, False)
    assert (T, Tprima, picon, picoff, tipo) == (t_at, None, None, at, 3)


def test_28_wavedet_filter_bank_names_and_rates():
    filter_path = _wavedet_module("_lead").filter_path
    p = _wavedet_module("ecg_delineate_wavedet")._params(None)
    qspfilt5_hz, other_hz = 500.0, 300.0       # Hz: a qspfilt5 rate, a rate with neither bank
    with pytest.raises(ValueError, match="unknown filter_bank"):
        filter_path(qspfilt5_hz, dict(p, filter_bank="spline"))
    with pytest.raises(ValueError, match="qspfilt5"):
        filter_path(other_hz, dict(p, filter_bank="qspfilt5"))
    assert filter_path(other_hz, p) == "general" and filter_path(qspfilt5_hz, p) == "qspfilt5"


# ------------------------------------------------------------------ batch 10
def test_119_nsca_keep_must_be_finite():
    n, beats, qrs_win = 500, [100, 300], (-10, 10)      # samples
    x = np.random.default_rng(1).normal(size=(2, n))
    for bad in (NAN, float("inf")):
        with pytest.raises(ValueError, match="keep must be a finite count"):
            ecg_wave_components_nsca(x, beats, {"QRS": qrs_win}, keep=bad)


def test_120_st_reading_point_before_the_beat():
    n, qrs_onset, j, at_ms = 200, 10, 20, -100.0       # samples, samples, samples, ms: J + at_ms is sample -80
    ramp = np.arange(float(n))                          # a ramp beat: a wrapped index would read a late sample
    assert st_level_model(ramp, FS, qrs_onset, j, at_ms=at_ms) is None
    assert st_level_model(ramp, FS, qrs_onset, j, at_ms=-float(j)) is not None     # sample 0 is inside the beat


# ------------------------------------------------------------------ dead code removed (docs-step1c)
def test_atrial_peaks_none_found_after_the_noise_level():
    n, fs = 2000, 500.0                         # samples, Hz
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        peaks, info = atrial_peak_detect(np.zeros((2, n)), fs)
    # a flat residual passes the unmasked-length check (a finite threshold) and keeps no peak: empty float amplitudes
    assert np.isfinite(info["threshold"]) and peaks.size == 0
    assert info["amplitude"].dtype == np.float64 and info["amplitude"].shape == (0,)


def test_window_knots_inner_samples():
    assert window_knots(1.5, 4.0) == [1.5, 2.0, 3.0, 4.0]      # samples: whole samples strictly between the ends
    assert window_knots(2.0, 3.0) == [2.0, 3.0]
