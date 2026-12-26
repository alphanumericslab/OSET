"""
_delineate_12lead - Private chain of the 12-lead delineation (ecg_delineate_12lead and its stages).

The stages, run by `run`: pace spikes are removed, the leads are filtered (diagnostic high-pass and mains notch, or
an OSET baseline), R peaks are detected on all leads together and refined, beats are grouped by QRS shape, the
dominant beats are averaged (median beat), and the median beat is delineated per lead and globally. The global
points are then taken from the beats one by one (the per-beat median), from an external per-beat delineator, or
from the Bayesian fusion of several delineators. Last, every beat gets its own points by template matching with its
cluster's median beat, and QRS onsets that precede a removed pace spike are moved to the spike.

The chain works on a params dict with internal names (``delineator`` is the public ``delineator_params``) and on
the point dicts of the average-beat delineator: names p_onset ... t_offset, None for an absent wave, a key left out
for a point not delineated. Sample indices are 0-based. The public interface, with units and defaults, is
ecg_delineate_12lead.

Revision History:
    2026: First release (ecg-diagnosis project: the core chain, the per-beat median, the Bayesian fusion and the
          12SL-calibrated default)
    2026: Moved to OSET from ecg-diagnosis (ecg_diagnosis/delineate/core.py)
    2026: Review fixes: a failed fusion component is recorded and left out (only ParamError is raised), "ours"
          runs as calibrated, gated-out points leave their wave out, MATLAB rounding of half samples, recorded
          fallbacks; paced_spike_extra_ms moved into DEFAULTS (was the constant PACED_EXTRA_S, default
          unchanged); the window after the R peak capped by the RR (avg_post_rr_margin_ms)
    2026: A missing install (ImportError, e.g. oset[wavedet] not installed) is raised rather than recorded as a
          failed fusion component
    2026: wavedet ("required" or "exclude"): "exclude" runs the fusion without its wavedet-based components
          (optional extra), with a WavedetExcludedWarning; "required" (default) stops with the missing-dependency
          error, which names the extra and the option
    2026 (v5.1.0): bayes_diff compares the params by value (dicts key by key, lists, tuples and arrays element by
          element), so a delineator setting given as a NumPy array falls back instead of raising; a per-beat
          delineation that raises counts as a beat without the waves in the majority rule of the per-beat median
          (it was left out of the count); bayes_gate_ms is checked at the start (ParamError naming it); the
          results carry "mains_hz"
    2026 (v5.1.0): cluster_exclude_incomplete (default True): a beat the record does not wholly contain (its
          clustering window leaves the record or enters a flat run of all recorded leads at the record's edge;
          beat_clustering_correlation, with the recorded ECG as edge_signal) gets no cluster (label -1), is not
          dominant, enters no average beat and gets no points; the results carry "incomplete" (bool per beat).
          Its R peak stays in "r_peaks". When no beat is complete, every beat is clustered as before. The key is
          not a calibrated param of the fusion (either value keeps it; the components follow the caller's value)

Authors:
    Reza Sameni, 2026

References:
    Li Q, Barnett K, Xue J, et al. Fusion-based QT interval estimation for enhanced long QT detection on a South
    African population using mobile ECG. Physiol Meas 2026;47:025011. doi:10.1088/1361-6579/ae3fe4 (the median of
    per-beat estimates)
    Rautaharju PM, Surawicz B, Gettes LS, et al. AHA/ACCF/HRS recommendations for the standardization and
    interpretation of the electrocardiogram: part IV. Circulation 2009;119:e241-e250.
    doi:10.1161/CIRCULATIONAHA.108.191096 (a lead's QT more than 40 ms from the others' may be in error)
    Surawicz B, Childers R, Deal BJ, Gettes LS. AHA/ACCF/HRS recommendations for the standardization and
    interpretation of the electrocardiogram: part III. Circulation 2009;119:e235-e240.
    doi:10.1161/CIRCULATIONAHA.108.191095 (a QRS of 120 ms or more in complete bundle branch block)
    Further references: see oset.ecg.delineation.ecg_delineate_12lead.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import itertools
import numbers
import warnings

import numpy as np

from oset._compat import mround


class ParamError(ValueError):
    """A parameter that is not valid. The only error of a Bayesian-fusion component that is re-raised; any other
    error of a component is a failure of that method on the record's data, kept in the fusion's "failed"."""


class WavedetExcludedWarning(UserWarning):
    """The 12-lead fusion ran without its wavedet-based components (wavedet="exclude"): its results differ from
    those of the full fusion. MATLAB: warning identifier OSET:wavedetExcluded."""


DEFAULTS = {
    # Hz: at most 0.67 Hz for zero-phase linear filters (AHA/ACCF/HRS recommendations, part I, p. 4)
    "hp_cutoff_hz": 0.5,
    # or "lp", "median_200_600", "mdmn", "md_md_mn": an OSET baseline subtracted instead of the high-pass
    "baseline_method": "highpass",
    "baseline_lp_hz": 0.5,      # Hz: the "lp" baseline's cut-off (the high-pass cut-off above)
    # ms: the first (median) and second stages of the median baselines (de Chazal et al. 2004)
    "baseline_median_ms": 200,
    "baseline_median2_ms": 600,
    "mains": "auto",            # "auto" (when a 50/60 Hz line stands out), 50, 60 (Hz) or None
    "remove_pace_spikes": True,     # before filtering and R-peak detection, as 12SL does
    "pace_spike_half_width_ms": 10.0,   # ms
    # A QRS onset found before a removed pace spike, at most paced_onset_max_ms before it, moves to the spike:
    # ventricular activation cannot start before its stimulus, and the blanking ramp of the spike removal leans the
    # signal early (QRS onsets 10-24 ms before the spike on PTB-XL paced records). Added by interpretation.
    "paced_onset_at_spike": True,
    "paced_onset_max_ms": 40.0,  # ms
    # ms: the pace spike of an averaged beat is searched up to 2 x paced_onset_max_ms + this before its R peak
    # (180 ms by default), which covers the stimulus-to-R-peak delay of a paced QRS
    "paced_spike_extra_ms": 100.0,
    "rpeak_search_ms": 100.0,   # ms: half-window of the multilead refinement to the main QRS peak
    "rpeak_refractory_ms": 200.0,   # ms
    # unitless: candidates below this fraction of the 75th-percentile QRS-band energy are T or P waves taken for
    # beats; 0: off (Added by interpretation)
    "rpeak_min_energy_frac": 0.02,
    "rpeak_gap_factor": 1.6,    # unitless, x median RR: search back for missed beats in longer gaps; 0: off
    "cluster_corr": 0.9,        # unitless correlation (Added by interpretation)
    "cluster_amp_ratio": 2.0,   # unitless amplitude ratio (Added by interpretation)
    "cluster_width_tol_ms": None,   # ms or None (off): QRS-width condition of a cluster's members
    # count: cluster sizes this close are near ties, given to the not premature, narrower cluster (bigeminy; GE's
    # primary beat type is the one of highest origin, GE 12SL Physician's Guide, p. 25). Added by interpretation.
    "cluster_tie_beats": 1,
    # True: a beat the record does not wholly contain (clustering window outside the record, or in a flat run of
    # all recorded leads at the record's edge) gets no cluster, no template share and no points; False: every beat
    # is clustered (OSET 5.0.0)
    "cluster_exclude_incomplete": True,
    "avg_kind": "median",       # GE prescribes a median beat (GE 12SL Physician's Guide, pp. 24-26)
    # "per_beat_median" (each dominant beat delineated on its own, each point the median over the beats), "average"
    # (the median beat's own points), "wavedet", "lsim" or "bayes" (the fusion of several delineators)
    "fiducial_source": "bayes",
    # params of the caller's wavedet; the fusion's components always run with their calibrated params
    "wavedet_params": None,
    "bayes_reference": "12sl",  # the reference of the fusion's calibration: "12sl" or "cardiologists"
    "bayes_calibration": None,  # None: the calibration shipped in oset/data for bayes_reference
    "bayes_gate_ms": 40.0,      # ms: a method this far from the median of the corrected estimates is left out
    # "required": the fusion runs its wavedet-based components (the optional extra oset[wavedet]; missing-dependency
    # error without it); "exclude": they are left out, even when installed (warning: the results differ)
    "wavedet": "required",
    # "per_beat": the median over the beats of each beat's latest lead T end; "leads": the latest merged lead T end.
    # The latest of 12 noisy lead values is biased late; the median over the beats first removes the noise before
    # the extreme is taken.
    "t_end_global": "per_beat",
    # "independent": I, II, V1-V6 (III, aVR, aVL and aVF are combinations of I and II; with "all" these two leads
    # weigh twice in the global curves)
    "global_curve_leads": "independent",
    "wavedet_slr_leads": None,  # "independent": wavedet's multilead rules over I, II, V1-V6 only (same reason)
    "avg_pre_ms": 500.0,        # ms: average-beat window before the R peak
    "avg_post_ms": 700.0,       # ms: ... and after it, at most (see avg_post_rr_margin_ms)
    # ms; None: off. The window after the R peak ends this long before the next beat's R peak, at the RR that
    # follows the averaged beats (their 25th percentile, the bound of the delineator's T search): the next QRS onset
    # precedes its R peak by up to half a wide QRS (120 ms, the lower limit of complete bundle branch block, Surawicz
    # et al. 2009), so the window holds no part of the next QRS. The capped window is at least the delineator's
    # qrs_peak_search_ms (60 ms by default), so that it always holds the QRS.
    "avg_post_rr_margin_ms": 60.0,
    "delineator": {},           # overrides of ecg_delineate_avg_beat.DEFAULTS
    "global_points": "multilead",   # "multilead" (spatial velocity / RMS curves) or "extremes" (over the leads)
    "beat_min_corr": 0.6,       # unitless: template correlation a beat's points need (Added by interpretation)
    # ms: lag ranges of the template matching per wave. The P lag is narrow: the PR interval of conducted beats
    # changes little from beat to beat, and a wide lag lets the match follow a P wave not locked to the QRS
    # (dissociation) and fake a constant PR (Added by interpretation).
    "beat_lag_ms": {"p": 20.0, "qrs": 10.0, "t": 50.0},
    "beat_p_min_corr_other": 0.8,   # unitless: P match needed by the P points of a non-dominant cluster's beats
    # unitless median correlation; None: off. The median beat's P wave counts only when the dominant beats' P
    # segments match it: a P wave not time-locked to the QRS (fibrillation, dissociation) is no P wave of the
    # average beat (Added by interpretation).
    "p_sync_min": 0.5,
}

#: the eight independent leads of the 12-lead ECG (the leads of the global, multilead curves)
SV_LEADS = ("I", "II", "V1", "V2", "V3", "V4", "V5", "V6")
#: characters: length of an exception's text kept when a Bayesian-fusion method fails on a record
ERROR_TEXT_CHARS = 200
#: percentile: the RR that follows a beat of a cluster is summarized by this percentile (the shortest usual RR)
RR_NEXT_PERCENTILE = 25
#: s: records longer than this use peak_det_likelihood_long_recs
LONG_RECORD_S = 60.0
#: the points the Bayesian fusion replaces
BAYES_POINTS = ("p_onset", "p_offset", "qrs_onset", "qrs_offset", "t_offset")
#: the global points of each wave: a wave is delineated or left out as a whole
WAVE_POINTS = {"p": ("p_onset", "p_peak", "p_offset"), "qrs": ("qrs_onset", "qrs_offset"),
               "t": ("t_onset", "t_peak", "t_offset")}
_BAYES_KEYS = ("fiducial_source", "bayes_reference", "bayes_calibration", "bayes_gate_ms", "wavedet")
#: the values of the param wavedet
WAVEDET_OPTIONS = ("required", "exclude")
#: the hint of the missing-dependency error of the fusion (the option that runs it without wavedet)
WAVEDET_HINT = ('or pass wavedet="exclude" to run the fusion without its wavedet-based methods (an install without the optional wavedet package; '
                "a warning is issued and the results differ from the full fusion)")
#: params of the caller's wavedet only: the fusion's components run with their calibrated params
_WAVEDET_ONLY_KEYS = ("wavedet_params", "wavedet_slr_leads")
#: params that are not part of the fusion's calibration: either value keeps the fusion, and its components run with
#: the caller's value (the calibrations were fitted before the param existed; it changes at most the edge beats)
_UNCALIBRATED_KEYS = ("cluster_exclude_incomplete",)
POINT_ORDER = ("p_onset", "p_peak", "p_offset", "qrs_onset", "qrs_offset", "t_onset", "t_peak", "t_offset")
#: the columns of the per-beat point arrays (per_beat_points): the points of the P, QRS, T and U waves
BEAT_POINT_NAMES = POINT_ORDER + ("u_onset", "u_peak", "u_offset")
#: names of the per-beat points of the external delineators (OSET's LSIM; the wavedet port) in ours
EXT_NAMES = {"Pon": "p_onset", "P": "p_peak", "Poff": "p_offset", "QRSon": "qrs_onset", "QRSoff": "qrs_offset",
             "Ton": "t_onset", "T": "t_peak", "Toff": "t_offset"}


def curve_leads(leads, p):
    """The rows of the global (multilead) curves: the 8 independent leads ("independent", default) or every lead
    ("all"); None when fewer than two are present (then the delineator uses all)."""
    if p["global_curve_leads"] == "all":
        return list(range(len(leads))) if len(leads) >= 2 else None
    if p["global_curve_leads"] != "independent":
        raise ParamError(f"global_curve_leads: {p['global_curve_leads']!r} is not 'independent' or 'all'")
    sv = [leads.index(lead) for lead in SV_LEADS if lead in leads]
    return sv if len(sv) >= 2 else None


def baseline(x, fs, method, p):
    """Baseline wander of x (leads x samples, uV), to be subtracted; same shape and unit as x.

    "lp": a zero-phase low-pass at ``baseline_lp_hz``; "median_200_600": two cascaded medians of
    ``baseline_median_ms`` and ``baseline_median2_ms`` (de Chazal et al. 2004); "mdmn": a median then a moving mean;
    "md_md_mn": the two medians then a moving mean of ``baseline_median_ms``. Window lengths are odd sample counts
    so that the median is centered. ParamError for another method."""
    from oset.generic.filters.baseline_sliding_window import baseline_sliding_window
    from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase

    def n(ms):      # odd window lengths (samples)
        return max(1, round(ms * fs / 1000.0) | 1)
    w1, w2 = p["baseline_median_ms"], p["baseline_median2_ms"]
    if method == "lp":
        return lp_filter_zero_phase(x, p["baseline_lp_hz"] / fs)
    if method == "median_200_600":
        return baseline_sliding_window(baseline_sliding_window(x, n(w1), "md"), n(w2), "md")
    if method == "mdmn":
        return baseline_sliding_window(baseline_sliding_window(x, n(w1), "md"), n(w2), "mn")
    if method == "md_md_mn":
        b = baseline_sliding_window(baseline_sliding_window(x, n(w1), "md"), n(w2), "md")
        return baseline_sliding_window(b, n(w1), "mn")
    raise ParamError(f"baseline_method: unknown method {method!r}")


def detect_r_peaks(x, fs, p):
    """R peaks (0-based samples) of the filtered leads x (leads x samples).

    The likelihood-based detector runs on all usable leads together (its long-record version beyond
    LONG_RECORD_S); its candidates are refined across leads to the main QRS peak (one fiducial per beat), candidates
    of low QRS-band energy are rejected (T or P waves taken for beats), and long RR gaps are searched again for
    missed beats. Returns an empty array when no lead is usable."""
    from oset.ecg.peak_detection.peak_det_likelihood import peak_det_likelihood
    from oset.ecg.peak_detection.peak_det_likelihood_long_recs import peak_det_likelihood_long_recs
    from oset.ecg.peak_detection.peak_det_refine_multilead import peak_det_refine_multilead
    x_all = x
    # The detector fails on flat or non-finite leads: it sees only the usable ones.
    ok = [i for i in range(x.shape[0]) if np.all(np.isfinite(x[i])) and np.ptp(x[i]) > 0]
    if not ok:
        return np.zeros(0, dtype=int)
    x = x[ok]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if x.shape[1] / fs > LONG_RECORD_S:
            out = peak_det_likelihood_long_recs(x, fs)
        else:
            out = peak_det_likelihood(x, fs)
    cand = np.asarray(out[2], dtype=int)
    # Refinement, rejection and gap search work on all leads.
    x = x_all
    r, _ = peak_det_refine_multilead(x, fs, cand, p["rpeak_search_ms"], p["rpeak_refractory_ms"])
    if p["rpeak_min_energy_frac"]:
        from oset.ecg.peak_detection.peak_det_reject_low_energy import peak_det_reject_low_energy
        r, _ = peak_det_reject_low_energy(x, fs, r, energy_frac=p["rpeak_min_energy_frac"])
    if p["rpeak_gap_factor"]:
        from oset.ecg.peak_detection.peak_det_gap_search import peak_det_gap_search
        r2, added = peak_det_gap_search(x, fs, r, gap_factor=p["rpeak_gap_factor"])
        # Beats found in a gap are refined with the others (the refractory period applies to the new set).
        if added.size:
            r, _ = peak_det_refine_multilead(x, fs, r2, p["rpeak_search_ms"], p["rpeak_refractory_ms"])
    return r


def window(fs, p, rr_next=None):
    """(pre, post): the samples of the average-beat window before and after the alignment sample.

    pre is `avg_pre_ms`. post is `avg_post_ms`, capped at `rr_next` - `avg_post_rr_margin_ms` when the RR that follows
    the averaged beats (`rr_next`, ms) is known: above about 86 bpm a fixed 700 ms reaches the next beat, whose QRS
    would enter the average beat (smeared by the beat-to-beat RR changes) and every beat's own window. With fewer
    than two beats there is no RR (`rr_next` None), and post stays `avg_post_ms`. The R peaks are at least the
    refractory period (`rpeak_refractory_ms`, 200 ms by default) apart, so a capped post is still longer than the
    QRS after the R peak. The cap never takes post below the average-beat delineator's R-peak search half-width
    (`qrs_peak_search_ms` of `delineator`, 60 ms by default): a margin set at or above the RR (or a lowered
    refractory period) would leave post at or below zero, and the average beat would not hold the QRS its delineator
    looks for. The defaults never reach this floor (post >= 200 - 60 = 140 ms). pre is not capped: the delineator
    searches nothing before the P search, which starts at most `p_rr_frac` of the RR before the QRS onset, after the
    previous beat's QRS; samples before it enter only the curves' percentile floors."""
    from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS as AVG
    pre = round(p["avg_pre_ms"] * fs / 1000.0)
    post_ms = p["avg_post_ms"]
    margin = p["avg_post_rr_margin_ms"]
    if rr_next is not None and margin is not None:
        # ms: the R-peak search half-width of the average-beat delineator, the floor of the capped window
        floor_ms = (p.get("delineator") or {}).get("qrs_peak_search_ms", AVG["qrs_peak_search_ms"])
        post_ms = min(post_ms, max(rr_next - margin, floor_ms))
    return pre, mround(post_ms * fs / 1000.0)  # rr_next may fall between samples: MATLAB rounding


def average(x, fs, pos, p, n, info=None, rr_next=None):
    """Average beat (avg_kind) of the beats at `pos` (alignment samples), all leads on one time axis.

    The window is `window(fs, p, rr_next)`: `avg_pre_ms` before the alignment sample, and `avg_post_ms` after it,
    capped by the RR that follows the averaged beats (`rr_next`, ms; None: not capped). Only the beats whose full
    window lies in the record are averaged, so that every sample of the average has the same beats; when none does,
    every beat is averaged on its partial window, and `info` (a dict, optional) gets "partial_window" True (else
    False). The window is then cut to the samples covered by at least one beat. Returns (avg, center, positions
    used): avg leads x samples (uV), center the alignment sample on the average-beat axis."""
    from oset.ecg.beats.avg_beat_multilead import avg_beat_multilead
    pre, post = window(fs, p, rr_next)
    full = [q for q in pos if q - pre >= 0 and q + post < n]
    use = full if full else list(pos)
    if info is not None:
        info["partial_window"] = not full
    avg, cover = avg_beat_multilead(x, use, pre, post, p["avg_kind"])
    ok = np.flatnonzero(cover > 0)
    a, b = int(ok[0]), int(ok[-1])
    return avg[:, a:b + 1], pre - a, use  # the center moves by the samples cut at the start


def per_beat_outs(x, fs, pos, width, center, rr, rr_next, delineator, sv, fails=None):
    """{beat index in `pos`: the delineator's output for that beat alone, on the average beat's axis}.

    Each beat is cut with the average beat's window and alignment, so its points are on the same axis as the
    average beat's. Beats whose window leaves the record are skipped. A beat whose delineation raises has no points
    and no entry here; with `fails` (a list, optional) its reason is appended, and the caller passes their count to
    merge_beat_points, where such a beat counts as a beat without the waves."""
    from oset.ecg.delineation.ecg_delineate_avg_beat import ecg_delineate_avg_beat
    n = x.shape[1]
    outs = {}
    for j, q in enumerate(pos):
        a = int(q) - int(center)
        if a < 0 or a + width > n:
            continue
        try:
            outs[j] = ecg_delineate_avg_beat(x[:, a:a + width], fs, center, rr, delineator, sv, rr_next)
        except Exception as e:  # noqa: BLE001 - a beat that cannot be delineated counts as not having the points
            if fails is not None:
                fails.append(repr(e)[:ERROR_TEXT_CHARS])
            continue
    return outs


def per_beat_points(dl, outs, n_failed=0, beats=None):
    """The points of the beats of `outs` before they are merged, as arrays (the input of merge_beat_points).

    `dl` is the average beat's delineation before the merge, `outs` the dict of per_beat_outs, `n_failed` the number
    of beats whose delineation raised and `beats` (optional) the caller's index of every beat of `pos` given to
    per_beat_outs (default: the position in `pos`). Returns a dict:

    * "names": the point names, the last axis of the arrays (BEAT_POINT_NAMES: the P, QRS, T and U points);
    * "beats": 1-D int array, the index of each delineated beat (the rows of the arrays);
    * "global": float array, beats x points, each beat's global points (0-based samples of the average-beat axis;
      NaN = the beat does not have the point: absent or not delineated; the U columns are NaN, there is no global
      U wave);
    * "leads": float array, beats x leads x points, each beat's points per lead (same units and NaN meaning);
    * "n_failed": the number of beats whose delineation raised (count; they have no row);
    * "average": {"global": dict, "global_extremes": dict, "leads": list of dicts} the average beat's own points
      before the merge, in the delineator's naming (None = absent, a key left out = not delineated): the points a
      wave keeps when fewer than half of the beats have it, or when the merged wave is out of order.

    merge_beat_points applied to these gives the merged points: nothing else enters the merge (a point that a beat
    lacks and a point that it leaves out both count as not having the wave; without a delineated beat the average
    beat's points stand)."""
    keys = sorted(outs)
    nl = len(dl["leads"])

    def row(pt):
        v = [pt.get(k) for k in BEAT_POINT_NAMES]
        return [float(q) if isinstance(q, (int, np.integer)) else np.nan for q in v]

    glob = np.full((len(keys), len(BEAT_POINT_NAMES)), np.nan)
    leads = np.full((len(keys), nl, len(BEAT_POINT_NAMES)), np.nan)
    for i, j in enumerate(keys):
        glob[i] = row(outs[j]["global"])
        for lead in range(nl):
            leads[i, lead] = row(outs[j]["leads"][lead])
    idx = np.asarray(keys if beats is None else [beats[j] for j in keys], dtype=int)
    return {"names": BEAT_POINT_NAMES, "beats": idx, "global": glob, "leads": leads, "n_failed": int(n_failed),
            "average": {"global": dict(dl["global"]), "global_extremes": dict(dl["global_extremes"]),
                        "leads": [dict(d) for d in dl["leads"]]}}


def merge_beat_points(dl, outs, n_failed=0):
    """Replace the points of `dl` (the average beat's delineation) by medians over the beats of `outs`, in place.

    Wave by wave, globally and per lead, a point becomes the median over the beats that have the whole wave, when
    these are at least half of the beats; otherwise the wave keeps the average beat's points (a wave found in a
    minority of beats is not taken from them). `n_failed` (count, default 0) is the number of beats whose own
    delineation raised: they are beats without the waves, so they count among the beats and not among those that
    have a wave. Half is the majority rule and the median's 50 % breakdown point: when
    most beats lack the whole wave, a median over the others would come from a minority. The median of independent
    per-beat estimates removes the beat-to-beat noise that delineating one beat carries, and avoids the smearing of
    an averaged beat (Li et al. 2026). A merged wave that would break the order of the points (P before QRS before
    T before U) keeps the average beat's points. The extremes over the leads are rebuilt from the merged lead points."""
    if not outs:
        return

    waves = (("p_onset", "p_peak", "p_offset"), ("qrs_onset", "qrs_offset"), ("t_onset", "t_peak", "t_offset"),
             ("u_onset", "u_peak", "u_offset"))

    # True when the points of each wave and its neighbors are in time order.
    def ordered(pt):
        seq = [("p_onset", "p_peak", "p_offset", "qrs_onset"), ("qrs_onset", "qrs_offset"),
               ("qrs_offset", "t_onset", "t_peak", "t_offset"), ("t_offset", "u_onset", "u_peak", "u_offset")]
        for names in seq:
            v = [pt.get(k) for k in names]
            if all(isinstance(q, (int, np.integer)) for q in v) and any(v[m] > v[m + 1] for m in range(len(v) - 1)):
                return False
        return True

    def merge(target, got):
        for names in waves:
            names = tuple(k for k in names if k in target)
            if not names:
                continue
            have = [g for g in got if all(isinstance(g.get(k), (int, np.integer)) for k in names)]
            if len(have) * 2 >= len(got) + n_failed:  # at least half of the beats have the whole wave
                old = {k: target[k] for k in names}
                for k in names:
                    target[k] = round(float(np.median([g[k] for g in have])))
                if not ordered(target):
                    target.update(old)

    # Global points from the beats' global points; each lead from the beats' points in that lead.
    merge(dl["global"], [o["global"] for o in outs])
    for i in range(len(dl["leads"])):
        merge(dl["leads"][i], [o["leads"][i] for o in outs])
    # Earliest onset and latest end over the leads. A P or T wave no lead has is cleared (P and T waves can be truly
    # absent, and a stale extreme would be a guessed point); the QRS extremes are kept (every beat has a QRS: a beat is
    # an R peak).
    leads = dl["leads"]
    ext = dl["global_extremes"]
    for k, fn in (("qrs_onset", min), ("qrs_offset", max), ("p_onset", min), ("p_offset", max), ("t_offset", max)):
        v = [pt[k] for pt in leads if isinstance(pt.get(k), (int, np.integer))]
        if v:
            ext[k] = int(fn(v))
        elif k in ext and k not in ("qrs_onset", "qrs_offset"):
            ext[k] = None


def external_outs(x, fs, pos, center, width, p, method, pos_all=None):
    """The points of every beat of `pos` from an external per-beat delineator ("wavedet" or "lsim"), in the layout
    of per_beat_outs.

    The delineator runs once on the whole record, given our R peaks (`pos_all`, all beats, so that it sees every
    beat's context), and its marks are moved to each beat's average-beat axis; a point outside the window counts as
    not found. Wavedet gives multilead (global) marks of its own; LSIM is single-lead, so a beat's global point is
    the median of its lead points (rounded to a sample)."""
    pos = np.asarray(pos, dtype=int)
    if pos.size == 0:
        return {}
    nl, n = x.shape
    per_lead = [None] * nl
    glob = None
    src = np.unique(np.asarray(pos if pos_all is None else pos_all, dtype=int))
    src = src[(src >= 0) & (src < n)]
    col = {int(v): i for i, v in enumerate(src)}
    idx_of = [col.get(int(q)) for q in pos]
    if src.size == 0:
        return {}
    # Run the delineator on the record, with every R peak.
    if method == "wavedet":
        from oset.ecg.delineation.ecg_delineate_wavedet import ecg_delineate_wavedet
        res = ecg_delineate_wavedet(x, fs, src, params=p.get("wavedet_params"))
        per_lead = list(res["per_lead"])
        glob = res
    elif method == "lsim":
        from oset.ecg.delineation.ecg_delineate_lsim import ecg_delineate_lsim
        for lead in range(nl):
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    per_lead[lead] = ecg_delineate_lsim(x[lead], fs, src)[0]
            except Exception:       # noqa: BLE001 - a lead the method cannot delineate gives no points
                per_lead[lead] = None
    else:
        raise ParamError(f"unknown fiducial_source {method!r}")

    # Mark `name` of beat j in the delineator's output `d`, on the average-beat axis (None when missing).
    def at(d, name, j):
        i = idx_of[j]
        if d is None or name not in d or i is None:
            return None
        v = np.asarray(d[name], dtype=float)
        if i >= v.size or not np.isfinite(v[i]):
            return None
        k = round(v[i]) - int(pos[j]) + int(center)
        return k if 0 <= k < width else None

    outs = {}
    for j in range(pos.size):
        leads = [{ours: at(per_lead[lead], ext, j) for ext, ours in EXT_NAMES.items()} for lead in range(nl)]
        if glob is not None:
            g = {ours: at(glob, ext, j) for ext, ours in EXT_NAMES.items()}
        else:
            g = {}
            for ours in EXT_NAMES.values():
                v = [pt[ours] for pt in leads if pt[ours] is not None]
                g[ours] = round(float(np.median(v))) if v else None
        outs[j] = {"global": g, "leads": leads}
    return outs


def global_t_end_from_leads(dl, p, fs):
    """`t_end_global` "leads": the global T end is the latest of the merged lead T ends, in place.

    A lead whose T end lies more than `t_off_lead_outlier_ms` (40 ms by default) after the next latest is stepped
    past, as each beat's rule does: a QT measured in one lead that differs by more than 40 ms from the other leads
    may be in error (AHA/ACCF/HRS recommendations, part IV, p. 5). The global T end is kept when the result does not
    lie after the T peak."""
    from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS as AVG
    guard = (p.get("delineator") or {}).get("t_off_lead_outlier_ms", AVG["t_off_lead_outlier_ms"])
    v = sorted((int(ld["t_offset"]) for ld in dl["leads"] if ld.get("t_offset") is not None), reverse=True)
    if not v:
        return
    k = fs * guard / 1000.0
    while len(v) > 1 and v[0] - v[1] > k:
        v.pop(0)
    t_peak = dl["global"].get("t_peak")
    if t_peak is not None and v[0] <= t_peak:
        return
    dl["global"]["t_offset"] = v[0]


def rr_ms(r, normal, fs):
    """(median RR between consecutive dominant beats, 25th percentile of the RR that follows a dominant beat), ms.

    The first bounds the delineator's search windows; the second, the shortest usual RR after a beat, bounds the
    T-wave search before the next beat. Falls back to all RRs when no pair of dominant beats exists; (None, None)
    with fewer than two beats."""
    if len(r) < 2:
        return None, None
    rr = np.diff(r) * 1000.0 / fs
    nn = [rr[i - 1] for i in range(1, len(r)) if normal[i] and normal[i - 1]]
    after = [rr[i] for i in range(len(r) - 1) if normal[i]]
    return float(np.median(nn if nn else rr)), float(np.percentile(after if after else rr, RR_NEXT_PERCENTILE))


def beat_order(pts):
    """Drop the waves of one beat that are out of order with its QRS (left out: not delineated), in place.

    A QRS that ends before it starts is dropped; then a P wave ending after the QRS onset and a T wave starting
    before the QRS end are dropped. Returns `pts`."""
    on, off = pts.get("qrs_onset"), pts.get("qrs_offset")
    if on is not None and off is not None and off <= on:
        for k in ("qrs_onset", "qrs_offset"):
            pts.pop(k, None)
        on = off = None
    if on is not None and pts.get("p_offset") is not None and pts["p_offset"] > on:
        for k in ("p_onset", "p_peak", "p_offset"):
            pts.pop(k, None)
    if off is not None and pts.get("t_onset") is not None and pts["t_onset"] < off:
        for k in ("t_onset", "t_peak", "t_offset"):
            pts.pop(k, None)
    return pts


def bayes_method_params(spec):
    """The core params of one method of the Bayesian fusion: DEFAULTS updated by the method's own params `spec`, so
    that the method runs exactly as it was trained."""
    q = {k: (dict(v) if isinstance(v, dict) else v) for k, v in DEFAULTS.items()}
    q["fiducial_source"] = "per_beat_median"
    q.update({k: (dict(v) if isinstance(v, dict) else v) for k, v in spec.items()})
    return q


def _effective(q):
    """`q` with the delineator settings completed by the delineator's defaults (for comparing params)."""
    from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS as DD
    out = dict(q)
    out["delineator"] = {**DD, **(q.get("delineator") or {})}
    return out


def _params_equal(a, b):
    """True when two param values are equal: None only to None, text only to the same text, dicts key by key,
    and lists, tuples and arrays element by element (a list, a tuple and an array of the same values are equal, in
    any array orientation; a number equals a one-element sequence of it), as the MATLAB version compares them."""
    if a is None or b is None:
        return a is None and b is None
    if isinstance(a, dict) or isinstance(b, dict):
        return (isinstance(a, dict) and isinstance(b, dict) and set(a) == set(b)
                and all(_params_equal(a[k], b[k]) for k in a))
    if isinstance(a, str) or isinstance(b, str):
        return isinstance(a, str) and isinstance(b, str) and a == b
    # Numbers and sequences: sequences as flat lists, compared element by element (elements may be text or None).
    def flat(v):
        if isinstance(v, np.ndarray):
            return list(np.ravel(v))
        return list(v) if isinstance(v, (list, tuple)) else None

    la, lb = flat(a), flat(b)
    if la is None and lb is None:
        return bool(a == b)
    la, lb = [a] if la is None else la, [b] if lb is None else lb
    return len(la) == len(lb) and all(_params_equal(u, v) for u, v in zip(la, lb))


def bayes_diff(p, spec):
    """The params in which `p` differs from those the fusion's "ours" was trained with (DEFAULTS plus `spec`),
    apart from the fusion's own keys, the wavedet-only keys (the caller's wavedet params never reach the fusion's
    components) and private keys. The values are compared by `_params_equal` (a setting given as a list, a tuple or
    a NumPy array is the same setting)."""
    a, b = _effective(p), _effective(bayes_method_params(spec))
    skip = set(_BAYES_KEYS) | set(_WAVEDET_ONLY_KEYS) | set(_UNCALIBRATED_KEYS)
    return sorted(k for k in set(a) | set(b)
                  if k not in skip and not k.startswith("_") and not _params_equal(a.get(k), b.get(k)))


def check_component_spec(m, spec):
    """The trained params of fusion component `m` (from the calibration) must be known params, with known
    delineator settings, and must not be the fusion itself (no recursion). ParamError otherwise."""
    from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS as DD
    if spec.get("fiducial_source") == "bayes":
        raise ParamError(f"bayes calibration: method {m!r} has fiducial_source 'bayes' (the fusion cannot be its own "
                         "component)")
    bad = sorted(set(spec) - set(DEFAULTS))
    bad_d = sorted(set(spec.get("delineator") or {}) - set(DD))
    if bad or bad_d:
        raise ParamError(f"bayes calibration: method {m!r} has unknown params {bad} / delineator settings {bad_d}")


def bayes_points(dl, ecg, fs, leads, p, center, width, ours=None):
    """Replace the final global points of `dl` point by point by the Bayesian fusion of the methods of the
    calibration of `bayes_reference` (ecg_delineate_fusion_bayes), in place. Returns the fusion's info dict.

    Each method other than ours runs on the same record with the params it was calibrated with, and gives its
    global points in ms from its own aligned R peak. `ours`: our points as the fusion's input, taken as in the
    calibration (after the P-synchrony check and the paced-onset clamp; default dl's). Only the P onset and end, the
    QRS onset and end and the T end are fused, and only where our delineator gives them: the wave's presence and
    every lead point stay ours (fusing lead points scatters the 12-lead extremes). A fused point outside the average
    beat's window is not used, and a fused wave that would be out of order with the points around it keeps ours.

    A method that raises on this record is kept in "failed" with its reason, and the fusion weights the methods
    left, point by point; only a ParamError is raised. When a point ours gives has no calibrated method left, the
    record keeps our points and the reason is "fallback". A point at which the outlier gate leaves out every method
    is not delineated, and neither is its wave (WAVE_POINTS): the wave's keys are left out of the global points
    (a left-out key is "not delineated", None is "absent"), and every such point is listed in "gated_out". The
    calibration holds only for the params it was fitted with: a change to ours' params raises ParamError here
    (ecg_delineate_12lead falls back before).

    The components whose calibrated fiducial_source is "wavedet" need the optional extra oset[wavedet]. With
    p["wavedet"] "required" a missing extra raises ModuleNotFoundError before any component runs (its message
    names the extra and the option below). With "exclude" they are not run, even when installed (the result does
    not depend on the install), the warning WavedetExcludedWarning is issued, and they are listed in "excluded":
    the fusion weights the methods left, point by point, as for a failed component."""
    from oset.ecg.delineation.ecg_delineate_fusion_bayes import (
        _calibrated_methods,
        _fuse_point,
        _load_calibration,
    )
    cal_all = _load_calibration(p["bayes_calibration"], p["bayes_reference"])
    ref = p["bayes_reference"]
    if ref not in cal_all["references"]:
        raise ParamError(f"bayes_reference: {ref!r} is not one of {sorted(cal_all['references'])}")
    cal = cal_all["references"][ref]
    # The biases and covariances hold only for ours as calibrated.
    diff = bayes_diff(p, cal["methods"]["ours"])
    if diff:
        raise ParamError("fiducial_source 'bayes': these params differ from the calibrated 'ours' "
                         f"(refit the calibration or leave them at their defaults): {diff}")
    # Our estimates, in ms from the aligned R peak of the average beat.
    gkey = "global" if p["global_points"] == "multilead" else "global_extremes"
    g = dl[gkey]
    o = g if ours is None else ours
    ms = 1000.0 / fs
    rel = {"ours": {k: (None if o.get(k) is None else (int(o[k]) - int(center)) * ms) for k in BAYES_POINTS}}
    # The calibration was fitted at fs_hz: at another rate its biases and covariances may not hold.
    fs_cal = cal_all.get("fs_hz")
    fs_mismatch = fs_cal is not None and float(fs) != float(fs_cal)
    if fs_mismatch:
        warnings.warn(f"the fusion's calibration was fitted at {fs_cal} Hz, the ECG is at {fs} Hz: its biases and "
                      "covariances may not hold", stacklevel=3)
    # The other methods, each run with its calibrated params; a data failure leaves the method out.
    need = sorted({m for c in cal["points"].values() for m in c["methods"]} - {"ours"})
    for m in need:
        check_component_spec(m, cal["methods"][m])
    # The wavedet-based components (optional extra): left out with "exclude", required otherwise.
    wd = [m for m in need if cal["methods"][m].get("fiducial_source") == "wavedet"]
    excluded = []
    if wd and p["wavedet"] == "exclude":
        excluded = wd
        need = [m for m in need if m not in wd]
        warnings.warn(f'wavedet="exclude": the fusion ran without its wavedet-based methods {wd} (reference {ref!r}); '
                      "its results differ from those of the full fusion", WavedetExcludedWarning, stacklevel=3)
    elif wd:
        from oset._optional import require_wavedet
        require_wavedet("ecg_delineate_12lead (fiducial_source 'bayes', the default)", WAVEDET_HINT)
    failed = {}
    for m in need:
        try:
            q2 = bayes_method_params(cal["methods"][m])
            q2.update({k: p[k] for k in _UNCALIBRATED_KEYS})   # not calibrated: the caller's value
            c2 = run(ecg, fs, leads, q2)
        except (ParamError, ImportError):
            raise               # a configuration error or a missing install (e.g. oset[wavedet]) is not a missing point
        except Exception as e:  # noqa: BLE001 - a method that fails on this record gives no points; recorded
            failed[m] = repr(e)[:ERROR_TEXT_CHARS]
            rel[m] = {}
            continue
        g2, r2 = c2.get("global_points") or {}, c2.get("avg_center")
        rel[m] = {k: (None if g2.get(k) is None or r2 is None else (int(g2[k]) - int(r2)) * ms) for k in BAYES_POINTS}
    # Every point ours gives needs a calibrated method among those that ran; otherwise our points stand.
    short = [k for k, c in cal["points"].items() if o.get(k) is not None
             and not _calibrated_methods({m: rel.get(m, {}).get(k) for m in c["methods"]}, c)]
    if short:
        return {"reference": ref, "weights": {}, "failed": failed, "gated_out": [], "excluded": excluded,
                "fallback": f"no calibrated method gives {short} (failed: {sorted(failed)}): per_beat_median",
                "calibration_fs_mismatch": fs_mismatch}
    # Fuse each point ours gives, back to samples on the average-beat axis.
    new, used, gated = {}, {}, []
    for k, c in cal["points"].items():
        if o.get(k) is None:
            continue
        ev = []
        v, w = _fuse_point({m: rel.get(m, {}).get(k) for m in c["methods"]}, c, p["bayes_gate_ms"], events=ev)
        if v is None:
            if ev:              # every method gated out: the point is not delineated (its wave is left out below)
                gated.append(k)
            continue
        q = int(center) + round(v / ms)
        if 0 <= q < int(width):
            new[k], used[k] = q, w
    # A wave's fused points are applied only when they keep the order of all points (a P or QRS of zero length is
    # out of order too); the waves are tried in time order, each against the points already applied.
    inside = {("p_onset", "p_offset"), ("qrs_onset", "qrs_offset")}

    def fits(pts, changed):
        seq = [(k, pts[k]) for k in POINT_ORDER if pts.get(k) is not None]
        for (ka, a), (kb, b) in itertools.pairwise(seq):
            if (ka in changed or kb in changed) and (b < a or ((ka, kb) in inside and b == a)):
                return False
        return True
    # Our points before the fusion are kept as the "own" points.
    dl["own_" + gkey] = dict(g)
    applied, dropped = {}, []
    for wave in (("p_onset", "p_offset"), ("qrs_onset", "qrs_offset"), ("t_offset",)):
        if any(k in gated for k in wave):
            dropped.append(wave)
            continue
        ch = {k: new[k] for k in wave if k in new}
        if ch and fits({**g, **applied, **ch}, set(ch)):
            applied.update(ch)
    g.update(applied)
    # A wave with a gated-out point is not delineated: its keys are left out (as a wave the template match rejects).
    for wave in dropped:
        for k in WAVE_POINTS[wave[0].split("_")[0]]:
            g.pop(k, None)
    return {"reference": ref, "weights": {k: used[k] for k in applied}, "failed": failed,
            "gated_out": list(gated), "excluded": excluded, "calibration_fs_mismatch": fs_mismatch}


def preceding_t_end(center, prev_rr, t_end_rel):
    """Sample, on a cluster's median-beat axis with its R peak at `center`, of the T end of the beat before: the
    median preceding RR (samples) before the R peak, plus the dominant beat's T end relative to its R peak
    (`t_end_rel`, samples). A half sample (even count of RRs) is rounded half away from zero (MATLAB round)."""
    return mround(center - np.median(prev_rr) + t_end_rel)


def clamp_onset(pts, s_end, lim):
    """Move a QRS onset lying at most `lim` samples before `s_end` (a pace spike's last sample) to `s_end`; a P wave
    ending after the new onset is left out. True when moved."""
    q = pts.get("qrs_onset")
    if q is None or not (q < s_end <= q + lim):
        return False
    if pts.get("qrs_offset") is not None and s_end >= pts["qrs_offset"]:
        return False
    pts["qrs_onset"] = int(s_end)
    if pts.get("p_offset") is not None and pts["p_offset"] > s_end:
        for k in ("p_onset", "p_peak", "p_offset"):
            pts.pop(k, None)
    return True


def paced_avg_spike(ends, r_peaks, pos, center, lim, fs, extra_ms):
    """Position of the pace spike on an average-beat axis, or None.

    For each averaged beat, the last spike end within 2 x `lim` (samples) + `extra_ms` (ms) before its R peak,
    relative to the beat's alignment sample; the position is `center` plus the median of these offsets when spikes
    precede at least half the beats. Half is the majority rule: a paced rhythm, not an occasional spike, and the
    breakdown point of the median taken over these beats. A half sample (even count) is rounded half away from zero
    (MATLAB round)."""
    rel = []
    for r, q in zip(r_peaks, pos):
        a = ends[(ends <= r) & (ends >= r - 2 * lim - extra_ms / 1000.0 * fs)]
        if a.size:
            rel.append(int(a[-1]) - int(q))
    # A spike must precede at least half of the averaged beats (majority rule)
    if not len(r_peaks) or len(rel) < 0.5 * len(r_peaks):
        return None
    return mround(int(center) + np.median(rel))


def paced_onsets(out, ends, pos, center, p, fs):
    """Move QRS onsets that lie before a removed pace spike to the spike's last sample, in place: each beat's onset
    (spike between the onset and the R peak, at most `paced_onset_max_ms` after the onset) and the average beat's
    global, own and lead onsets (spike position from paced_avg_spike). Returns {"beats": count moved,
    "avg_spike_ms": spike position in ms from the R peak, or None}."""
    lim = p["paced_onset_max_ms"] * fs / 1000.0
    moved = 0
    for b in out["beats"]:
        q = b["points"].get("qrs_onset")
        if q is None:
            continue
        cand = ends[(ends > q) & (ends <= min(b["r_peak"], q + lim))]
        if cand.size and clamp_onset(b["points"], int(cand[-1]), lim):
            moved += 1
    used = list(out["avg_beats_used"])
    s_end = paced_avg_spike(ends, [out["beats"][i]["r_peak"] for i in used], [pos[i] for i in used], center, lim, fs,
                            p["paced_spike_extra_ms"])
    avg_ms = None
    if s_end is not None:
        own = [out["own_points"]] if out["own_points"] else []
        for pts in [out["global_points"], out["global_multilead"], out["global_extremes"]] + own + \
                list(out["avg_points"]):
            if clamp_onset(pts, s_end, lim):
                avg_ms = 1000.0 * (s_end - center) / fs
    return {"beats": moved, "avg_spike_ms": avg_ms}


def run(ecg, fs, leads, p):
    """The chain on `ecg` (leads x samples, uV, finite, no flat lead) with lead names `leads` and full params `p`.
    Runs the stages of the module text, in order. Returns a dict of results in the delineator's naming (see
    ecg_delineate_12lead for the public layout); with no R peak, only the filtering results and "failure"."""
    from oset.ecg.beats.beat_clustering_correlation import beat_clustering_correlation
    from oset.ecg.delineation.ecg_beat_points_template import ecg_beat_points_template
    from oset.ecg.delineation.ecg_delineate_avg_beat import ecg_delineate_avg_beat
    from oset.ecg.denoising.ecg_prefilter_diagnostic import ecg_prefilter_diagnostic

    # Check the params that are read only later.
    p = dict(p)
    if p["global_points"] not in ("multilead", "extremes"):
        raise ParamError(f"global_points: {p['global_points']!r} is not 'multilead' or 'extremes'")
    if p["wavedet_params"] == {}:   # no wavedet params is None
        p["wavedet_params"] = None
    fs = float(fs)
    raw = np.asarray(ecg, dtype=float)
    leads = tuple(leads)
    if p["wavedet_slr_leads"] == "independent":
        p["wavedet_params"] = {**(p["wavedet_params"] or {}),
                               "slr_leads": [leads.index(lead) for lead in SV_LEADS if lead in leads]}
    elif p["wavedet_slr_leads"] is not None:
        raise ParamError(f"wavedet_slr_leads: {p['wavedet_slr_leads']!r} is not None or 'independent'")
    if p["t_end_global"] not in ("per_beat", "leads"):
        raise ParamError(f"t_end_global: {p['t_end_global']!r} is not 'per_beat' or 'leads'")
    if not isinstance(p["wavedet"], str) or p["wavedet"] not in WAVEDET_OPTIONS:
        raise ParamError(f"wavedet: {p['wavedet']!r} is not 'required' or 'exclude'")
    if p["wavedet"] == "exclude" and p["fiducial_source"] == "wavedet":
        raise ParamError("wavedet 'exclude' with fiducial_source 'wavedet': the wavedet marks cannot be excluded")
    # The fusion's outlier gate (ms), named as the caller passed it (fusion_blue would name its own "gate").
    g = p["bayes_gate_ms"]
    if g is not None and (isinstance(g, bool) or not isinstance(g, numbers.Real) or not (np.isfinite(g) and g > 0)):
        raise ParamError(f"bayes_gate_ms: {g!r} is not None or a finite number > 0 (ms)")
    n = raw.shape[1]
    # Pace spikes, detected on the independent leads, are removed before filtering (12SL removes them too, GE 12SL
    # Physician's Guide, p. 22); their ends are kept for the paced-onset clamp.
    spikes = np.zeros(0, dtype=int)
    x_in = raw
    if p["remove_pace_spikes"]:
        from oset.ecg.pacing.pace_spike_detect import pace_spike_detect
        from oset.ecg.pacing.pace_spike_remove import pace_spike_remove
        ind = [leads.index(lead) for lead in SV_LEADS if lead in leads] or list(range(len(leads)))
        spikes, _, extent, _ = pace_spike_detect(raw[ind], fs)
        extent = np.asarray(extent, dtype=int).reshape(2, -1)
        if len(spikes):
            x_in = pace_spike_remove(raw, spikes, fs, half_width_ms=p["pace_spike_half_width_ms"], extent=extent)
    # Diagnostic filtering: zero-phase high-pass and mains notch, or the notch and an OSET baseline subtracted.
    bm = p["baseline_method"]
    x, finfo = ecg_prefilter_diagnostic(x_in, fs, hp_cutoff=p["hp_cutoff_hz"] if bm == "highpass" else None,
                                        mains=p["mains"])
    if bm != "highpass":
        x = x - baseline(x, fs, bm, p)
        finfo["text"] = f"baseline: {bm} (OSET); " + finfo.get("text", "")
    if len(spikes):
        finfo["text"] = f"{len(spikes)} pace spike(s) removed (oset.ecg.pacing.pace_spike_remove, " \
                        f"±{p['pace_spike_half_width_ms']:g} ms); " + finfo["text"]

    # R peaks; without any, the record has no beats and no points.
    r = detect_r_peaks(x, fs, p)
    out = {"fs": fs, "leads": leads, "signals": x, "r_peaks": r, "params": p, "filters": finfo["text"],
           "filter_info": finfo, "mains_hz": finfo.get("mains"), "pace_spikes": np.asarray(spikes, dtype=int),
           "pace_spike_ends": np.asarray(extent[1] if len(spikes) else [], dtype=int),
           "failure": None, "bayes": None, "fallback": p.get("_bayes_fallback"), "partial_window": None,
           "per_beat_failed": None, "per_beat_points": None}
    if r.size == 0:
        out["failure"] = "no R peak found"
        return out

    # Beats grouped by QRS shape; cluster 0 is the dominant shape. A beat's alignment sample is its R peak moved by
    # its template lag.
    # A beat the record does not wholly contain (its window leaves the record or enters a flat run of all recorded
    # leads at the record's edge; the run is looked for on the recorded ECG, since the filters turn it into a
    # transient) is incomplete: no cluster (label -1), not dominant, no points. When no beat is complete, every beat
    # is clustered (a record of edge beats only is still delineated); "incomplete" reports the beats either way.
    ckw = {"corr_threshold": p["cluster_corr"], "amp_ratio": p["cluster_amp_ratio"],
           "width_tol_ms": p["cluster_width_tol_ms"], "tie_beats": p["cluster_tie_beats"], "edge_signal": raw,
           "return_incomplete": True}
    labels, lags, corr, incomplete = beat_clustering_correlation(
        x, fs, r, exclude_incomplete=bool(p["cluster_exclude_incomplete"]), **ckw)
    if not np.any(labels == 0):
        labels, lags, corr, incomplete = beat_clustering_correlation(x, fs, r, exclude_incomplete=False, **ckw)
    normal = labels == 0
    pos = r + lags
    sv = curve_leads(leads, p)
    rr, rr_next = rr_ms(r, normal, fs)

    # The dominant beats' average beat, delineated per lead and globally.
    avg_info, beat_fails = {}, []
    avg, center, used = average(x, fs, pos[normal], p, n, avg_info, rr_next)
    dl = ecg_delineate_avg_beat(avg, fs, center, rr, p["delineator"], sv, rr_next)
    # The points of the average beat are replaced by medians over the dominant beats, delineated one by one by ours
    # or by an external delineator ("bayes" starts from ours).
    fsrc = p["fiducial_source"]
    if fsrc == "average":
        pass
    elif fsrc in ("per_beat_median", "bayes"):
        beat_outs = per_beat_outs(x, fs, pos[normal], avg.shape[1], center, rr, rr_next, p["delineator"], sv,
                                  beat_fails)
        # The beats' own points are kept as they enter the merge (info["per_beat_points"]).
        out["per_beat_points"] = per_beat_points(dl, beat_outs, len(beat_fails), np.flatnonzero(normal))
        merge_beat_points(dl, list(beat_outs.values()), len(beat_fails))
    elif fsrc in ("wavedet", "lsim"):
        merge_beat_points(dl, list(external_outs(x, fs, pos[normal], center, avg.shape[1], p, fsrc, pos).values()))
    else:
        raise ParamError(f"fiducial_source: unknown {fsrc!r}")
    if p["t_end_global"] == "leads":
        global_t_end_from_leads(dl, p, fs)
    # P synchrony: the average beat's P wave is dropped when the dominant beats' P segments do not match it.
    p_sync = None
    gm = dl.get("own_global") or dl["global"]
    if gm.get("p_onset") is not None and p["p_sync_min"] is not None:
        from oset.ecg.beats.wave_synchrony_index import wave_synchrony_index
        p_sync, _, _ = wave_synchrony_index(x, pos[normal], avg, center, gm["p_onset"], gm["p_offset"])
        p_sync = None if not np.isfinite(p_sync) else p_sync
        if p_sync is not None and p_sync < p["p_sync_min"]:
            own = [dl[k] for k in ("own_global", "own_global_extremes") if k in dl]
            for pts in [dl["global"], dl["global_extremes"]] + own + dl["leads"]:
                for k in ("p_onset", "p_peak", "p_offset"):
                    pts[k] = None
    gkey = "global" if p["global_points"] == "multilead" else "global_extremes"
    used = {int(u) for u in used}
    ends = np.asarray(extent[1] if len(spikes) else [], dtype=int)
    if fsrc == "bayes":
        # Last, the fusion replaces the final global points. Ours enters it as in the calibration, which took our
        # final points: after the P-synchrony check above and with the paced-onset clamp applied to a copy (the
        # clamp of the fused points follows, in paced_onsets).
        ours = dict(dl[gkey])
        if ends.size and p["paced_onset_at_spike"]:
            lim = p["paced_onset_max_ms"] * fs / 1000.0
            um = [i for i in range(r.size) if normal[i] and int(pos[i]) in used]
            s_end = paced_avg_spike(ends, [int(r[i]) for i in um], [int(pos[i]) for i in um], center, lim, fs,
                                    p["paced_spike_extra_ms"])
            if s_end is not None:
                clamp_onset(ours, s_end, lim)
        out["bayes"] = bayes_points(dl, raw, fs, leads, p, center, avg.shape[1], ours)
    out.update({"avg": avg, "avg_center": int(center), "avg_points": [dict(d) for d in dl["leads"]],
                "global_points": dict(dl[gkey]), "own_points": dict(dl.get("own_" + gkey) or {}),
                "avg_beats_used": tuple(i for i in range(r.size) if normal[i] and int(pos[i]) in used),
                "labels": labels, "lags": lags, "cluster_corr": corr, "incomplete": incomplete, "rr_ms": rr,
                "rr_next_ms": rr_next,
                "p_sync": p_sync, "global_multilead": dl["global"], "global_extremes": dl["global_extremes"],
                "sv_leads": tuple(leads[i] for i in (sv or range(len(leads)))), "curves": dl["curves"]})

    # Points of every beat: each cluster's median beat is delineated (the dominant one is the average beat above)
    # and matched to the cluster's beats by template correlation.
    beats = [{"r_peak": int(r[i]), "normal": bool(normal[i]), "points": {}, "template": int(labels[i])}
             for i in range(r.size)]
    cluster_info = {}
    beat_corr = [{} for _ in range(r.size)]
    beat_p_corr = [None] * r.size
    g0 = dl["global"]
    t_end_rel = None if g0.get("t_offset") is None else int(g0["t_offset"]) - int(center)
    for k in np.unique(labels[labels >= 0]):    # an incomplete beat (label -1) has no cluster and gets no points
        members = np.flatnonzero(labels == k)
        p_note = None
        if k == 0:
            tpl, c, tp = avg, center, dl["global"]
        else:
            # The RR that follows the cluster's beats bounds its window and its T search.
            fol = [(r[i + 1] - r[i]) * 1000.0 / fs for i in members if i + 1 < r.size]
            rn = float(np.percentile(fol, RR_NEXT_PERCENTILE)) if fol else rr_next
            tpl, c, _ = average(x, fs, pos[members], p, n, rr_next=rn)
            tp = dict(ecg_delineate_avg_beat(tpl, fs, c, rr, p["delineator"], sv, rn)["global"])
            # A non-dominant cluster's P wave that starts before the preceding beat's T end (the median preceding RR
            # before the cluster's R peak, plus the dominant T end) is not delineated.
            prev = [int(r[i] - r[i - 1]) for i in members if i > 0]
            if tp.get("p_onset") is not None and t_end_rel is not None and prev:
                prev_t_end = preceding_t_end(c, prev, t_end_rel)
                if tp["p_onset"] <= prev_t_end:
                    for q in ("p_onset", "p_peak", "p_offset"):
                        tp.pop(q, None)
                    p_note = "P wave of the cluster's median beat before the preceding T end: not delineated"
        pts, cors = ecg_beat_points_template(x, fs, pos[members], tpl, c, tp, lag_ms=p["beat_lag_ms"],
                                             min_corr=p["beat_min_corr"])
        for j, i in enumerate(members):
            q = pts[j]
            # A non-dominant beat's P points need a close P match (beat_p_min_corr_other).
            pc = cors[j].get("p")
            beat_corr[i] = {w: (None if not np.isfinite(v) else float(v)) for w, v in cors[j].items()}
            beat_p_corr[i] = None if pc is None or not np.isfinite(pc) else float(pc)
            if k != 0 and q.get("p_onset") is not None and (beat_p_corr[i] is None or
                                                            beat_p_corr[i] < p["beat_p_min_corr_other"]):
                for nm in ("p_onset", "p_peak", "p_offset"):
                    q.pop(nm, None)
            beats[i]["points"] = beat_order(q)
        cluster_info[int(k)] = {"n": int(members.size), "points": tp, "p_note": p_note}
    # Count the per-beat delineations that raised, by reason.
    reasons = {}
    for t in beat_fails:
        reasons[t] = reasons.get(t, 0) + 1
    out.update({"beats": beats, "clusters": cluster_info, "beat_corr": beat_corr, "beat_p_corr": beat_p_corr,
                "paced_onsets": None, "partial_window": bool(avg_info.get("partial_window")),
                "per_beat_failed": {"n": len(beat_fails), "reasons": reasons}})
    # Paced beats: QRS onsets before a removed spike move to the spike.
    ends = out["pace_spike_ends"]
    if len(spikes) and p["paced_onset_at_spike"]:
        out["global_multilead"], out["global_extremes"] = dict(dl["global"]), dict(dl["global_extremes"])
        out["paced_onsets"] = paced_onsets(out, ends, pos, center, p, fs)
    return out
