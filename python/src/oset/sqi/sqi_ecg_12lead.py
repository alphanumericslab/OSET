"""
sqi_ecg_12lead - Signal and lead quality of a delineated 12-lead ECG: lead present or partial, artifact and baseline
wander grades, the ensemble SNR of every lead, identical first three channels, and whether technical problems
interfere with the reading.

- artifact: 'present when more than 16 up-and-down strokes exceeding 1mm in amplitude are detected within 1 second'
  (Philips DXL, AFACT): strokes of more than ``stroke_uv`` counted by oset.sqi.sqi_stroke_count in 1-s windows of the
  recorded ECG, its pace spikes removed and mains notched. Whether an 'up-and-down stroke' is one excursion or an up
  plus a down excursion is not printed (``stroke_counts_as``, default "cycle", the reading that flags fewer leads of
  clean records). Grade "moderate" when fewer than ``artifact_marked_frac`` of the windows have artifact, "marked"
  from that share (not printed in the cited source).
- wander: 'A steady baseline wander exceeding 10mm/sec' (Philips DXL, WANDER): the largest baseline slope over the
  1-s windows (oset.sqi.sqi_baseline_slope) above ``wander_uv_per_s``; "marked" above ``wander_marked_factor`` times
  that (not printed in the cited source).
- present / partial (the limits are not printed in the cited source): a lead is not present when at least
  ``absent_frac`` of its windows of ``flat_window_ms`` are flat (range at most ``flat_range_uv``,
  oset.sqi.sqi_flat_segments, on the recorded ECG with the mains notched: a disconnected lead that picks up only
  mains hum is flat); partial when at least ``partial_min_s`` seconds, but not all of it, are flat.
- signal_quality_index: the ensemble-average SNR of each present lead over the dominant beats
  (oset.sqi.sqi_beat_snr, dB, higher is better), clipped to ``sqi_clip_db``.
- channels_1_2_3_identical: the first three leads equal sample by sample within ``identical_tol_uv`` (a reading
  of Philips' 'channels 1, 2, 3').
- technical_problem (Minnesota Code rules 3 and 4): "interferes" when ``missing_leads_interfere`` or more leads other
  than aVR are missing ('3 or more missing leads, (except aVR)') or marked artifact is in ``marked_leads_interfere``
  or more leads (the count is not printed in the cited source); "does_not_interfere" when a lead has artifact, wander,
  a partial recording or is missing without reaching those counts ('Ignore individual leads with muscle tremor
  artifact or wandering baseline'); "none" otherwise.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/delineate/detections/quality.py); moved to OSET.
    2026: The flat time of a lead counts the window in whole samples, not flat_window_ms (299.26 ms, not 300 ms,
          at 257.3 Hz).
    2026: Flatness is measured with the mains notched, so a lead with only mains hum is flat (not present); it was
          measured on the recorded ECG as given.
    2026: The flat time per window uses the same window length as sqi_flat_segments (round half to even, at least
          2 samples); it rounded half away from zero.
    2026 (v5.1.0): ecg may be samples x leads, as ecg_delineate_12lead and the MATLAB version accept it (it raised
        ValueError).

Authors:
    Reza Sameni, 2026

References:
    Philips, DXL ECG Algorithm Physician's Guide, PN 453564106411, Revision J (PH110C), 12/2025 (AFACT and WANDER
    criteria; 'channels 1, 2, 3 identical').
    Atherosclerosis Risk in Communities (ARIC) Study, Protocol Manual 5: Electrocardiography, version 1.0, NHLBI,
    1987 (the Minnesota Code, rules 3 and 4 of technical problems).
    G. D. Clifford, J. Behar, Q. Li, I. Rezek, Signal quality indices and data fusion for determining clinical
    acceptability of electrocardiograms, Physiological Measurement 2012;33(9):1419-1433,
    doi:10.1088/0967-3334/33/9/1419 (the beat SNR).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.ecg._detections_12lead import MS_PER_S, DelineationView, artifact_windows, mains_notched
from oset.sqi.sqi_baseline_slope import sqi_baseline_slope
from oset.sqi.sqi_beat_snr import sqi_beat_snr
from oset.sqi.sqi_flat_segments import sqi_flat_segments

#: the channels compared by channels_1_2_3_identical
FIRST_CHANNELS = 3


def _grade(value, moderate, marked):
    """Grade of a value against a moderate and a marked limit: "none", "moderate" or "marked". Strictly above the
    limit, as the criterion prints 'exceeding'."""
    return "marked" if value > marked else ("moderate" if value > moderate else "none")


def _technical_problem(present, partial, artifact, wander, leads, missing_th, marked_th):
    """Minnesota Code technical problems from the lead status: "interferes" (rule 4: at least ``missing_th`` missing
    leads other than aVR, or at least ``marked_th`` leads of marked artifact), "does_not_interfere" (rule 3: any
    missing, partial, artifact or wander lead below those counts) or "none". Calibration and centering (rules 4c-d)
    cannot be judged from digital samples and are not tested."""
    missing = sum(1 for lead, ok in zip(leads, present) if lead != "aVR" and not ok)
    marked = sum(1 for a in artifact if a == "marked")
    if missing >= missing_th or marked >= marked_th:
        return "interferes"
    if missing or any(pa or (a is not None and a != "none") or (w is not None and w != "none") or not ok
                      for ok, pa, a, w in zip(present, partial, artifact, wander)):
        return "does_not_interfere"
    return "none"


def sqi_ecg_12lead(ecg, fs, delineation, lead_names=None, *, pacing=None, stroke_uv=100.0, strokes_per_s=16,
                   stroke_counts_as="cycle", artifact_marked_frac=0.5, mains_hz=(50.0, 60.0), mains_q=30.0,
                   wander_uv_per_s=1000.0, wander_marked_factor=2.0, flat_window_ms=300.0, flat_range_uv=10.0,
                   absent_frac=0.95, partial_min_s=1.0, identical_tol_uv=1e-6, sqi_pre_ms=250.0, sqi_post_ms=450.0,
                   sqi_clip_db=(-40.0, 100.0), missing_leads_interfere=3, marked_leads_interfere=3):
    """Lead status, quality index and technical problems of a delineated 12-lead ECG.

    Method. Each lead is graded on the recorded ECG (before the delineation's filters, which would hide the
    artifacts) by four signal-level measures, then the record is graded:

    1. presence: the share of flat windows (range at most ``flat_range_uv`` in windows of ``flat_window_ms``,
       oset.sqi.sqi_flat_segments; a disconnected electrode or missing channel), with the mains notched as for the
       strokes, so that a disconnected lead picking up only mains hum is flat; a lead nearly all flat is not
       present, one with some flat seconds is partial;
    2. artifact (muscle tremor): up-and-down strokes of more than ``stroke_uv`` per 1-s window
       (oset.sqi.sqi_stroke_count, a hysteresis zig-zag), counted after the pace spikes are removed and the mains
       notched (Philips grades AC noise apart, as LINE); the Philips criterion is more than 16 strokes in 1 s;
    3. baseline wander: the largest least-squares slope of the baseline (two cascaded medians) over 1-s windows
       (oset.sqi.sqi_baseline_slope), against Philips' 10 mm/s;
    4. signal quality index: the ensemble SNR (dB) of the beats of each lead, the mean beat as signal and the
       beat-to-beat deviations as noise (oset.sqi.sqi_beat_snr; Clifford et al. 2012), on the delineation's filtered
       signals over the dominant beats.

    The record grades follow: whether the first three channels are identical (Philips) and the Minnesota Code
    technical problem.

    Parameters
    ----------
    ecg : array_like
        The recorded ECG given to ecg_delineate_12lead (leads x samples, uV; samples x leads is accepted when its
        column count, and not its row count, is the number of lead names, or of delineated leads without
        ``lead_names``).
    fs : float
        Sampling frequency (Hz).
    delineation : dict
        The result of oset.ecg.delineation.ecg_delineate_12lead.
    lead_names : sequence of str, optional
        The lead names given with ``ecg``; without them ``ecg`` has one row per delineated lead, in the order of
        ``delineation["leads"]``.
    pacing : dict, optional
        The result of oset.ecg.pacing.pacing_analysis_12lead: its spikes are removed before the strokes are counted.
    stroke_uv : float, default 100.0
        Smallest stroke (uV; 1 mm at 10 mm/mV).
    strokes_per_s : int, default 16
        A 1-s window with more strokes than this has artifact (count).
    stroke_counts_as : {"cycle", "excursion"}, default "cycle"
        "cycle": an up and a down excursion are one stroke; "excursion": each is one.
    artifact_marked_frac : float, default 0.5
        Share of the windows with artifact from which the artifact is "marked" (unitless).
    mains_hz : tuple of float, default (50.0, 60.0)
        Mains frequencies notched before the strokes are counted and the flat windows tested (Hz).
    mains_q : float, default 30.0
        Quality factor of the notches (unitless).
    wander_uv_per_s : float, default 1000.0
        Baseline slope above which wander is present (uV/s; 10 mm/s).
    wander_marked_factor : float, default 2.0
        Marked wander above this many times ``wander_uv_per_s`` (unitless).
    flat_window_ms : float, default 300.0
        Window of the flat-segment test (ms).
    flat_range_uv : float, default 10.0
        A window whose peak-to-peak range is at most this is flat (uV).
    absent_frac : float, default 0.95
        A lead with at least this share of flat windows is not present (unitless).
    partial_min_s : float, default 1.0
        A present lead with at least this much flat signal is partial (s; the flat windows times the window in
        whole samples).
    identical_tol_uv : float, default 1e-6
        Largest difference of identical channels (uV).
    sqi_pre_ms, sqi_post_ms : float, default 250.0, 450.0
        Beat window of the SNR before and after the R peak (ms).
    sqi_clip_db : tuple of float, default (-40.0, 100.0)
        Bounds of the SNR (dB); infinite values are clipped to them.
    missing_leads_interfere : int, default 3
        Missing leads (other than aVR) that make technical problems interfere (count).
    marked_leads_interfere : int, default 3
        Leads with marked artifact that make technical problems interfere (count).

    Returns
    -------
    out : dict
        Always the same keys; per-lead entries are over ``delineation["leads"]``, None for a missing flag or grade,
        NaN for a missing number.

        ``leads`` : tuple of str
        ``present`` : list of bool
        ``partial`` : list of bool or None
            None for a lead not present.
        ``artifact_grade``, ``wander_grade`` : list of str or None
            "none", "moderate" or "marked"; None for a lead not present.
        ``flat_frac``, ``artifact_frac``, ``max_strokes``, ``max_baseline_slope_uv_s`` : 1-D float array
            The numbers behind the grades (NaN for a lead not present).
        ``signal_quality_index`` : 1-D float array
            Ensemble SNR (dB) of every present lead (NaN when not present or not measurable).
        ``sqi_beats`` : int
            Beats in the ensemble.
        ``channels_1_2_3_identical`` : bool or None
            None with fewer than three leads or no samples.
        ``technical_problem`` : str
            "none", "interferes" or "does_not_interfere".

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026
    """
    v = DelineationView(delineation, fs, ecg, lead_names)
    nl = len(v.leads)
    # The three window-wise measures on the recorded ECG; 1-s windows for strokes and slope, as the criteria count
    # 'within 1 second' and in mm/sec. Flatness with the mains notched (mains hum on a disconnected lead is no
    # signal); the strokes after the pace spikes are removed and the mains notched; the wander on the ECG as recorded
    # (a 50/60 Hz notch leaves the baseline, two cascaded medians and a 1-s slope, unchanged).
    flat, _ = sqi_flat_segments(mains_notched(v.raw, v.fs, mains_hz, mains_q), v.fs, flat_window_ms, flat_range_uv)
    art, counts, _ = artifact_windows(v.raw, v.fs, pacing, stroke_uv, strokes_per_s, stroke_counts_as, mains_hz,
                                      mains_q)
    slope, _, _ = sqi_baseline_slope(v.raw, v.fs, 1.0)
    # The flat time of a lead: its flat windows times the window sqi_flat_segments uses, a whole number of samples.
    win_s = max(2, int(np.round(flat_window_ms * v.fs / MS_PER_S))) / v.fs
    present, partial, agrade, wgrade = [], [], [], []
    num = {k: np.full(nl, np.nan) for k in ("flat_frac", "artifact_frac", "max_strokes", "max_baseline_slope_uv_s")}
    # Per-lead grades, of the present leads only: a lead nearly all flat is not present and gets no grades.
    for i in range(nl):
        flat_frac = float(flat[i].mean()) if flat.shape[1] else 0.0
        ok = flat_frac < absent_frac
        present.append(bool(ok))
        if not ok:
            partial.append(None)
            agrade.append(None)
            wgrade.append(None)
            continue
        partial.append(bool(flat[i].sum() * win_s >= partial_min_s))
        # Artifact grade from the share of 1-s windows with more than strokes_per_s strokes
        frac = float(art[i].mean()) if art[i].size else 0.0
        agrade.append("none" if frac == 0 else ("marked" if frac >= artifact_marked_frac else "moderate"))
        # Wander grade from the steepest 1-s baseline slope, of either sign
        smax = float(np.max(np.abs(slope[i]))) if slope.shape[1] else 0.0
        wgrade.append(_grade(smax, wander_uv_per_s, wander_uv_per_s * wander_marked_factor))
        num["flat_frac"][i], num["artifact_frac"][i] = flat_frac, frac
        num["max_strokes"][i] = float(counts[i].max()) if counts[i].size else np.nan  # no 1-s window
        num["max_baseline_slope_uv_s"][i] = smax
    # Ensemble SNR over the dominant beats (all beats when none is dominant), present leads only: the deviation from
    # the mean beat is the noise, so a beat of another shape would count its morphology as noise.
    beats = v.beats or [{"r_peak": r, "normal": True} for r in v.r_peaks]
    peaks = [b["r_peak"] for b in beats if b.get("normal", True)] or [b["r_peak"] for b in beats]
    snr, nb = sqi_beat_snr(v.signals, mround(np.asarray(peaks, float)).astype(int), v.fs, sqi_pre_ms, sqi_post_ms)
    # Infinite SNRs (identical beats, no signal above the noise) are clipped to the bounds.
    sqi = np.full(nl, np.nan)
    for i in range(nl):
        if present[i] and not np.isnan(snr[i]):
            sqi[i] = float(np.clip(snr[i], sqi_clip_db[0], sqi_clip_db[1]))
    # Record grades: identical first three channels (Philips), Minnesota technical problem.
    same = None
    if nl >= FIRST_CHANNELS and v.raw.shape[1]:     # an empty record has no samples to compare
        r = np.asarray(v.raw[:FIRST_CHANNELS], float)
        same = bool(np.max(np.abs(r[1] - r[0])) <= identical_tol_uv and np.max(np.abs(r[2] - r[0])) <= identical_tol_uv)
    return {"leads": v.leads, "present": present, "partial": partial, "artifact_grade": agrade,
            "wander_grade": wgrade, **num, "signal_quality_index": sqi, "sqi_beats": int(nb),
            "channels_1_2_3_identical": same,
            "technical_problem": _technical_problem(present, partial, agrade, wgrade, v.leads,
                                                    missing_leads_interfere, marked_leads_interfere)}
