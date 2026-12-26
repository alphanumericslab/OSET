"""
ecg_delineate_avg_beat - Fiducial points of multilead average (median) beats:
global points by multilead methods and the points of every lead, delineated on
the average beats themselves.

Average beats are nearly noise-free, so the points are located by simple,
documented rules on them:

* QRS onset and offset (global): the spatial velocity SV(n) = sqrt(sum_l
  (dx_l/dt)^2) of the 40 Hz low-passed beats rises above a fraction of its range
  around the R peak; the onset (offset) is the last (first) sample, going
  outward from the steepest part of the QRS, before a run of at least
  `iso_ms` below that threshold. Spatial-velocity boundaries are the classical
  multilead approach (e.g. van Bemmel, Kors, van Herpen, Methods Inf Med
  1990;29:346-353; Laguna et al., Comput Biomed Res
  1994;27:45-60, doi:10.1006/cbmr.1994.1006). Per lead, the same rule on |dx_l/dt|
  inside the global QRS. The offset threshold is counted from the lowest velocity
  after the QRS peak (`qrs_off_floor`): a steep ST segment (bundle branch block,
  paced beats) keeps the velocity above the beat's floor, and an offset counted from
  that floor runs into the ST segment. A late QRS component (e.g. the R' of a right
  bundle branch block, the second half of a left one) extends the QRS when the
  velocity rises again within `qrs_resume_ms` (to `qrs_resume_frac` of the range, or,
  still rising at the end of that time, to `qrs_resume_edge_frac`). A lead's QRS
  offset at the extremum of a wide terminal wave (the nadir of a wide S) moves on to
  where the lead returns to its baseline or flattens (`lead_off_return_uv`).
* T and P ends (and P onset, time reversed): the area indicator of Zhang et al.
  (IEEE Trans Biomed Eng 2006;53:2544-2552, doi:10.1109/TBME.2006.884644):
  A(t) = pol * sum_{tau=t-W+1..t} (s(tau) - s(t)); the end of the wave is the
  argmax of A after the wave's (last) peak of polarity pol. Globally on the RMS
  curve over leads of the baseline-referenced beats, per lead on the lead. By default
  (`t_end_rule` "fusion") the T end is the median of three estimators, the area
  indicator, the end of a half raised cosine fitted after the T peak and the tangent
  of a cubic fitted on the descending limb, as the QT of Li et al. 2026 (Physiol Meas,
  p. 4) is the median of independent estimators. The global T end is then the latest
  lead T end, stepping past a lead more than 40 ms later than the next (`t_off_lead_rule`
  "aha4": the lead with the longest QT, a measurement differing by more than 40 ms from
  the other leads possibly in error; AHA/ACCF/HRS recommendations, part IV, p. 5).
  A lead's T end is searched at most `t_lead_off_slack_ms` after the global T end (0 ms for a
  low T wave, below `t_lead_low_frac` of the largest lead's): a low, flat T wave has
  no sharp end and its indicator drifts into the following baseline (per-lead QT
  outliers of ~120 ms in aVL, III, V1 on PTB-XL). The 30 ms default is of the order
  of the CSE tolerance of the T end (2 SD of the differences between the median of the
  individual readers and the final referee estimates, 30.6 ms: Martinez et al. 2004,
  below, Table III, journal page 578, row 'Tolerances (2s_CSE)', taken from the CSE
  Working Party, Eur Heart J 1985;6:815-825, Table 2).
* The T search ends before the next QRS complex: a spatial velocity of
  `next_qrs_frac` of the QRS's range after the QRS end + `next_qrs_skip_ms` (0.5: the T wave of a
  slow, low-velocity QRS such as a left bundle branch block reaches a third of the
  QRS velocity).
* T onset (end of the ST segment): the point between the J point and the T peak
  farthest from the chord joining them (the knee of the ST-T curve).
* U wave (per lead): the largest deflection from the line joining the signal at T end
  + `u_gap_ms` and at the end of the search window (T end + `u_search_ms`, before the
  next P wave or QRS), when it reaches `u_min_uv` and `u_noise_k` times the beat's
  high-frequency noise (robust SD: 1.4826 x the median absolute deviation), with the
  T wave's polarity (`u_concordant`); onset
  and end by the Zhang indicator. Otherwise None (absent);
  left out when there is no room to look.
* P wave: searched before the QRS onset (back to `p_search_ms`, and not before the
  previous beat's T end when the RR interval is given). It is present when its
  largest amplitude over the leads reaches `p_min_uv`; otherwise all P points are
  None (absent). A T wave of a lead below `t_min_uv` is absent in that lead.
  The P peak is the latest local maximum of the RMS curve in the search window that reaches `p_hump_frac` of
  the largest there (the wave nearest the QRS: the end of the preceding T or U wave can be the larger hump; on
  PTB-XL, 250 records, seed 4104, the SD of PR against 12SL fell from 18.3 to 9.9 ms with 0.5 against the largest
  hump). Its bounds: the area indicator (`p_bound_rule` "zhang"), or optionally
  where the curve falls to `p_level_frac` of the hump ("level", "both"; not better on PTB-XL). The P end (and, with
  `p_slope_sides` "both", the onset) is then tightened on the slope curve (the RMS over leads of the derivative,
  which does not depend on the reference level): to where it falls to `p_slope_frac` of the steepest P slope within
  `p_slope_search_ms` of the P peak. A P end still at the QRS onset after that is no bound, and moves to the knee
  of the P curve (`p_end_edge_rule`).
  The defaults of these minimum amplitudes (20 uV, the CSE minimum wave: Willems
  JL et al., CSE Working Party, Eur Heart J 1985;6:815-825)
  are parameters.

All indices are 0-based samples of the average-beat axis; None = the wave is
absent; a key left out = not delineated.

Revision History:
    2026: First release (ecg-diagnosis project). Rules added during its evaluation rounds (PTB-XL against GE 12SL
          and cardiologists): the P peak as the latest hump reaching p_hump_frac of the largest; zhang_clip,
          t_peak_max_corr_ms and t_next_p_zone_ms (a T-peak candidate in the next P-wave zone is the next P wave);
          the P end tightened on the slope curve (p_slope_*); the optional T-window and per-lead T-end rules
          (t_window_rr_exp, t_tail_rr_scaled, t_lead_window_ms, t_off_lead_k, p_onset_max_before_peak_ms; off by
          default); t_off_lead_rule "aha4" as the default (was the end of the RMS curve); the half-Gaussian,
          half-raised-cosine and tangent bounds (hg_*, tan_*) and t_end_rule "fusion" as the default (was
          "zhang"); p_end_edge_rule "knee" as the default (was the window edge); p_curve_leads and t_curve_leads;
          curve_stat "std" and "std_signal" (the spread across leads grows when a wave starts and returns to zero
          at the baseline); p_reference "tp_pr_line"; lead_off_return_uv and lead_off_return_global;
          p_onset_edge_rule (off by default) and t_lead_edge_rule ("window": a lead T end at its own window end
          is not found); lead P and U peaks strictly inside their bounds; the P amplitude gate on the P curve's
          leads; the U onset after its search start and the U search within the next-QRS limit; the SD curves
          need two leads; with "std_signal" the next-QRS test on the velocity; the
          windows and counts formerly written inline named in DEFAULTS (values unchanged, including
          qrs_peak_search_ms and next_qrs_skip_ms). The QRS-offset floor, the late QRS component, the lead T-end
          bound, the next-QRS limit, the T-onset knee, the U-wave rule, the P hump, the P slope tightening and the
          P edge rules were added by interpretation (no printed source).
    2026: Moved to OSET. Review fixes: a sample index 0 is no longer replaced by a default (`x or y` became
          `x if x is not None else y`: the envelope-polynomial peak and a lead's QRS offset); the t_off_lead_k rule
          compares with the current global T end, after the aha4 rule; the half-Gaussian levels are NaN when a
          side is not fitted; comments and help text
    2026 (v5.1.0): a single lead given as a column (n x 1) array is one lead (it raised); next_ms bounds the T
          search also when rr_ms is not given (it was ignored); an unknown key of params and an unknown value of a
          rule parameter (t_end_rule, p_bound_rule, p_end_edge_rule, p_reference, p_slope_sides, qrs_off_floor,
          t_off_lead_rule, tan_slope, tan_baseline, hg_peak_rule, t_lead_edge_rule, p_onset_edge_rule) raise
          ValueError at the start (they were accepted silently); half_gaussian_bounds called in its new order

Authors:
    Reza Sameni, 2026

References:
    Zhang Q, Manriquez AI, Medigue C, Papelier Y, Sorine M. An algorithm for robust
    and efficient location of T-wave ends in electrocardiograms. IEEE Trans Biomed
    Eng 2006;53(12):2544-2552. doi:10.1109/TBME.2006.884644
    Laguna P, Jane R, Caminal P. Automatic detection of wave boundaries in multilead
    ECG signals: validation with the CSE database. Comput Biomed Res 1994;27(1):45-60.
    doi:10.1006/cbmr.1994.1006
    Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
    delineator: evaluation on standard databases. IEEE Trans Biomed Eng
    2004;51(4):570-581. doi:10.1109/TBME.2003.821031 (search windows; Table III,
    journal page 578: the CSE tolerances, 2s_CSE)
    Rautaharju PM, Surawicz B, Gettes LS. AHA/ACCF/HRS recommendations for the
    standardization and interpretation of the electrocardiogram, part IV: the ST
    segment, T and U waves, and the QT interval. Circulation 2009;119:e241-e250.
    doi:10.1161/CIRCULATIONAHA.108.191096 (p. 5: the lead with the longest QT, the 40 ms outlier rule, the tangent method;
    p. 6: Bazett's correction)
    GE Marquette 12SL ECG Analysis Program, Physician's Guide, 2056246-002C (12SL v23,
    2019), p. 27: onsets the earliest and offsets the latest deflection in any lead
    Fattahi D, Sameni R. Cramer-Rao lower bounds of model-based electrocardiogram
    parameter estimation. IEEE Trans Signal Process 2022;70:3181-3192.
    doi:10.1109/TSP.2022.3182113 (p. 7: onset and offset at the Gaussian centre minus
    and plus beta = 3 widths)
    Li Q, Barnett K, Xue J, Albert DE, Deepanshi, Bahrami Rad A, Sameni R, Clifford GD.
    Fusion-based QT interval estimation for enhanced long QT detection on a South
    African population using mobile ECG. Physiol Meas 2026;47:025011.
    doi:10.1088/1361-6579/ae3fe4 (p. 4: the QT as the median of independent estimators)
    Welch Allyn MEANS ECG Physicians' Manual, DIR 80011564 Ver F, 2016, p. 4:
    straight-line baselines between isoelectric points
    Philips DXL ECG Algorithm Physician's Guide, 453564106411 Rev E, 2016, p. 33
    (Figure 1-19: the reference line from the P onset)
    Kalyakulina AI et al. LUDB: a new open-access validation tool for electrocardiogram
    delineation algorithms. IEEE Access 2020;8:186181-186190.
    doi:10.1109/ACCESS.2020.3029211
    Pages cited as "p. N" are PDF page indices of the documents.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import butter, sosfiltfilt

from oset.ecg.delineation.envelope_poly_peak import envelope_poly_peak
from oset.ecg.delineation.half_gaussian_bounds import half_gaussian_bounds
from oset.ecg.delineation.model_curve import model_curve
from oset.ecg.delineation.segment_line import segment_line
from oset.ecg.delineation.tangent_baseline_bound import tangent_baseline_bound

DEFAULTS = {
    "lp_qrs_hz": 40.0,          # low-pass of the slope signals (QRS)
    "lp_wave_hz": 25.0,         # low-pass of the P and T signals
    "qrs_on_frac": 0.02,        # SV threshold, fraction of its range (onset)
    "qrs_off_frac": 0.035,       # SV threshold, fraction of its range (offset)
    "lead_on_frac": 0.03,       # per-lead |slope| threshold, fraction of its range
    "lead_off_frac": 0.025,
    "qrs_off_floor": "after_min",   # the offset threshold is counted from the lowest velocity after the QRS peak (up
    #                                 to the search limit; a steep ST segment keeps the velocity up), or "percentile"
    #                                 (the 10th percentile of the whole beat, like the onset)
    "qrs_valley_frac": 0.12,    # ... or ends at the first SV valley below this fraction (steep ST-T)
    "lead_valley_frac": 0.12,
    "qrs_resume_frac": 0.10,    # a QRS component resuming after the offset (fraction of the SV range) ...
    "qrs_resume_ms": 40.0,      # ... within this time extends the QRS
    "qrs_resume_edge_frac": 0.2,   # ... and one still rising at the end of that time when its peak reaches this
    #                                 fraction (None: such a component is ignored)
    "valley_min_after_peak_ms": 20.0,
    "valley_rise_ms": 40.0,     # a valley: the velocity rises to 1.5 times its value within this time
    "lead_off_ext_ms": 40.0,    # a lead's QRS offset may lie this far beyond the SV offset
    "global_lead_off_frac": 0.10,   # ... using lead offsets at this |slope| fraction
    "qrs_off_lead_k": 2,        # the global offset reaches the k-th latest lead offset (0: SV offset only)
    # uV; a lead's QRS offset at a turning point of the lead that lies more than this from the lead's
    # level at the QRS onset, while the lead moves back toward that level by more than this before the global QRS
    # offset, is the extremum of a terminal wave (the nadir of a wide S), not its end: the search goes on
    # (_lead_off_past_turn). 20 uV: the CSE minimum wave (as p_min_uv, t_min_uv). None: the slope rule alone
    "lead_off_return_uv": 20.0,
    "lead_off_return_global": False,    # ... also for the lead offsets that extend the global offset (qrs_off_lead_k)
    "iso_ms": 8.0,              # a boundary needs this long a run below the threshold
    "qrs_peak_search_ms": 60.0,     # ms: the QRS velocity peak is searched within this of the R peak (empirical,
    #                                 no record)
    "qrs_max_before_r_ms": 160.0,
    "qrs_max_after_r_ms": 220.0,
    "st_min_ms": 40.0,          # T peak searched from J + st_min_ms
    "t_end_max_ms": 650.0,      # T search ends at R + t_end_max_ms, and before the next QRS onset:
    "t_end_before_next_ms": 20.0,
    "next_qrs_frac": 0.5,       # a spatial velocity above this fraction of the QRS's after QRS end + 100 ms: next QRS
    "next_qrs_skip_ms": 100.0,  # ms: ... searched from this after the QRS offset, past the QRS's own terminal slope
    #                             (empirical, no record)
    "t_window_ms": 160.0,       # Zhang window W of the T end
    # Two options, off by default, for a QT that is 4 ms short of 12SL's in the median with a shortfall that grows
    # with the QT (+2 ms below 360 ms, -14 ms above 440 ms; PTB-XL); this global T end is early against 12SL, Uni-G,
    # LUDB and QTDB alike. (1) `t_window_rr_exp`: the T-end geometry, the Zhang window and (`t_tail_rr_scaled`) the
    # search range after the T peak, scaled by (RR / 1000 ms) ** exp, Bazett's 0.5 (AHA/ACCF/HRS recommendations,
    # part IV, p. 6): removes the dependence on
    # the QT and lowers the spread (trimmed SD 8.9 -> 8.3 ms on 500 held-out records), but leaves a constant -8 ms. A
    # wider base window (200 ms) only seemed to remove the bias: with the search range fixed at 120 ms the indicator
    # rose to the end of the range, pinning the T end there; the window must not outgrow the search range. (2)
    # `t_off_lead_k`: GE's definition, 'offsets are defined as the latest deflection in any lead' (GE 12SL
    # Physician's Guide, p. 27), the global
    # T end at the k-th latest lead T end; it overshoots (+6 ms with k = 2) because the lead T ends are themselves
    # 12 ms late against the LUDB experts' lead-level marks, which have to be right first.
    "t_window_rr_exp": None,
    "t_tail_rr_scaled": True,   # with t_window_rr_exp: the search range after the T peak scaled alike
    "t_lead_window_ms": None,   # Zhang window of a lead's own T end (None: the global window)
    "t_off_lead_k": 0,          # the global T end reaches the k-th latest lead T end (GE 12SL guide, p. 27; 0: the RMS
    #                             curve only)
    # The global T end is the latest lead T end, stepping past outliers (AHA/ACCF/HRS recommendations, part IV, p. 5:
    # 'the lead showing the longest QT should be used ... if this measurement differs by more than 40 ms from that in
    # other leads, the measurement may be in error'; GE likewise ends the QT at 'the latest detection of
    # repolarization in any lead', GE 12SL Physician's Guide, p. 27). Against the cardiologists (the first reference),
    # held-out halves: LUDB T end record medians bias -8 -> +4 ms, SD 20.7 -> 18.6, RMS 24.2 -> 19.1 against the end of
    # the RMS curve; QTDB (two leads) RMS 37.4 -> 37.6; against 12SL (second reference) QT bias -4 -> +14 ms (the lead
    # T ends are 12 ms late against LUDB). None: the end of the RMS curve over leads.
    "t_off_lead_rule": "aha4",
    "t_off_lead_outlier_ms": 40.0,  # ... a lead T end more than this after the next latest is an outlier (AHA/ACCF/HRS
    #                                 recommendations, part IV, p. 5)
    # Wave boundaries from half-Gaussians fitted on either side of the wave's peak (half_gaussian_bounds;
    # Fattahi and Sameni 2022, p. 7): `p_bound_rule` "half_gaussian", `t_end_rule` "half_gaussian"; the boundary at
    # the peak minus / plus hg_k times the fitted width (beta = 3, Fattahi and Sameni 2022, p. 7)
    "t_end_rule": "fusion",     # default "fusion", the median of the estimators `t_end_fusion` (Li et al. 2026,
    #                             p. 4: the QT as the median of independent estimators; the area indicator, the end
    #                             of a fitted half raised cosine and the tangent of a cubic fitted on the descending
    #                             limb); also
    #                             "zhang" (the area indicator alone), "half_gaussian", "tangent"
    "t_end_fusion": ("zhang", "hann", "tan_poly"),
    "hg_k": 3.0,
    "hg_shape": "gauss",        # the model of each half: "gauss" (half-Gaussian) or "hann" (half raised cosine,
    #                             boundary at the end of its fitted support; half_gaussian_bounds)
    "tan_slope": "raw",         # where the tangent is taken: "raw" (the steepest sample of the beat),
    #                             "half_gaussian" (the inflection point of the fitted half-Gaussian), "poly3" (the
    #                             steepest point of a cubic fitted on the wave's limb, from the peak to the Zhang
    #                             boundary): a smooth model, since the derivative of the recorded beat is noisy
    "tan_baseline": "hg_level",  # the baseline the tangent ("tangent" rules) is intersected with: "hg_level" (the
    #                             level fitted with the half-Gaussian on that side), "reference" (the curve's reference
    #                             level, 0: the beats are referred to the level before the QRS onset), "segment_line"
    #                             (a straight line fitted on the isoelectric segment beside the wave: after the T wave
    #                             from the Zhang T end to the end of the T search, the TP segment of AHA/ACCF/HRS
    #                             recommendations, part IV, p. 5; before the
    #                             P wave from the search start to the Zhang P onset; after it from the Zhang P end to
    #                             the QRS onset, the PR segment)
    "hg_fit": "grid",           # half_gaussian_bounds "fit": "grid" or "nls"
    "hg_segment": "range",      # half_gaussian_bounds "segment": "range" or "to_minimum"
    # the center of the half-Gaussians: "detected" (the delineator's P / T peak) or "envelope_poly" (the largest value
    # of an even-order polynomial fitted on the wave's power envelope over its expected segment: the T search window, or
    # hg_p_half_ms either side of the P peak; meant for biphasic waves)
    "hg_peak_rule": "detected",
    "hg_poly_order": 4,
    "hg_p_half_ms": 80.0,       # ms: with hg_peak_rule "envelope_poly", the P wave's segment, this either side of the
    #                             P peak
    "t_min_uv": 20.0,
    # The statistic across leads of the global curves. "rms": the RMS over leads of the P and T curves and of the
    # P slope curve, and the root sum of squares of the lead derivatives for the QRS (the spatial velocity; default).
    # "std": the standard deviation across leads at each sample instead (each sample's mean over the leads removed),
    # each curve on its own input (the signal for P and T, the derivative for the QRS and the P slope). "std_signal":
    # as "std", and the QRS boundaries on the standard deviation of the (low-passed) signal itself. The idea: when a
    # wave starts, the variance across leads increases, and back at the baseline it goes down to zero. Every
    # threshold on these curves is a fraction of the curve's range, so no rescaling.
    "curve_stat": "rms",
    "p_curve_leads": None,      # leads of the global P curve (None: sv_leads)
    "t_curve_leads": None,      # leads of the global T curve and of the latest-lead T end (None: sv_leads)
    "t_tail_ms": 120.0,         # the T end is searched at most this long after the (last) T peak
    "t_lead_slack_ms": 60.0,    # a lead's T peak is searched up to the global T end plus this
    "t_lead_off_slack_ms": 30.0,    # a lead's T end lies at most this long after the global T end (None: no bound)
    "t_lead_low_frac": 0.2,     # a lead whose T peak is below this fraction of the largest lead's T peak ...
    "t_lead_low_slack_ms": 0.0,     # ... ends its T wave at most this long after the global T end
    # where a lead T end at the end of its search counts as "not found": "window" only at the end of the lead's own
    # window; "bound" also at the global-T-end bound (this loses the T end of low T waves, which end at that bound by
    # design; kept only to reproduce earlier results)
    "t_lead_edge_rule": "window",
    "t2_max_ms": 100.0,         # ... and lies at most this long after it
    "t2_frac": 0.3,             # a later T component counts when >= t2_frac of the largest
    "u_gap_ms": 20.0,           # U wave searched from T end + u_gap_ms ...
    "u_search_ms": 250.0,       # ... to T end + u_search_ms (and before the next P wave / QRS)
    "u_min_uv": 25.0,           # a U wave reaches this amplitude above the line T end - window end ...
    "u_noise_k": 4.0,           # ... and this many times the beat's high-frequency noise SD
    "u_window_ms": 60.0,        # Zhang window of the U onset and end
    "u_concordant": True,       # only a U wave of the T wave's polarity (an inverted U is not looked for)
    "p_search_ms": 300.0,       # P searched up to this long before the QRS onset
    "p_onset_max_before_peak_ms": None,     # ms: the P onset at most this long before the P peak (None: no bound)
    "p_reference": "qrs_onset",     # the P curve's reference: "qrs_onset" (the level at the QRS onset) or "tp_pr_line"
    "next_p_min_rr_ms": 600.0,  # the next-P test of the T search only at RR >= this (at faster rates the wave
    #                             before the QRS may be the previous T wave)
    "p_rr_frac": 0.5,           # first pass: the P wave lies in the last p_rr_frac of the RR before the QRS
    "p_gap_ms": 10.0,           # ... and not closer than this to the QRS onset (peak)
    "p_window_ms": 80.0,        # Zhang window W for the P onset
    "p_off_window_ms": 60.0,    # Zhang window W for the P end
    "p_min_uv": 20.0,
    "p_lead_min_uv": 30.0,      # a lead's own P bounds are used when its P reaches this
    "p_bound_rule": "zhang",    # global P onset / end on the RMS curve: "zhang" (area indicator), "level" (where the
    #                             curve falls to p_level_frac of the hump above the lowest value between the hump and
    #                             the search limit), or "both" (the bound closer to the P peak of the two)
    "p_level_frac": 0.2,
    # The P bounds are tightened to where the slope curve (RMS over leads of the derivative, independent of the
    # reference level) falls to this fraction of the steepest P slope on that side. The P curve is referred to the
    # QRS-onset level, so a PR segment or baseline that is not flat at that level drew the P end to the QRS onset (or
    # the P onset to the search start). PTB-XL, 500 records (seed 31, not the tuning sample), P duration against
    # 12SL: SD 27.7 -> 21.0 ms, bias +2.3 -> -0.4, more than 60 ms too long 17 -> 9, more than 40 ms too short 3 -> 6;
    # PR SD 19.8 -> 16.0 ms (0.15: SD 25.3; 0.25: 20.8, 12 too short; 0.3: 19.5, 19 too short). None: no tightening.
    "p_slope_frac": 0.2,
    "p_slope_search_ms": 60.0,
    # which P bounds the slope curve tightens: "end" (default), "both" or "onset". On 500 tuning records against 12SL
    # "both" is better (P duration SD 21.0 against 26.3 ms), but on the evaluation sample (seed 2028) it moved the P
    # onset 40-50 ms late in first-degree AV block (PR 244 -> 200 ms against 12SL's 244), and against the LUDB
    # experts' boundaries (doi:10.1109/ACCESS.2020.3029211) the onset part makes the P onset later (it is already
    # 12 ms later than theirs) while the end part changes nothing: "end" tightens the P end only
    "p_slope_sides": "end",  # ... the steepest P slope searched within this of the P peak
    # A P end that, after the slope tightening, lies within `p_gap_ms` of the QRS onset was not found: the P curve
    # (referred to the QRS-onset level) falls all the way to the QRS onset when the PR segment slopes toward that
    # level, the area indicator then returns the edge of its window, and the slope curve does not fall to
    # `p_slope_frac` (the PR segment has a slope of its own). The P end is then where the wave meets the sloping PR
    # segment: "knee", the sample of the P curve farthest below the chord between the P peak and `p_gap_ms` before the
    # QRS onset (the reference window, where the curve is forced to zero, left out); or "slope_min", the minimum of
    # the slope curve between the steepest P downstroke and that point. None: the
    # edge is kept. The reason: a bound at its search limit is no bound. Default "knee":
    # LUDB lead-by-lead P end RMS 17.0 -> 16.4 ms, QTDB 23.1 -> 22.4, P duration against 12SL SD 22.9 -> 18.7 ms (both
    # halves; "slope_min" 16.8, 22.8, 19.0)
    "p_end_edge_rule": "knee",
    # A P onset found at the start of its search (the previous T end + 20 ms, the RR fraction or
    # p_search_ms before the QRS onset) is no bound either: the P curve, referred to the QRS-onset level, rises
    # all the way back to the search start when a drifting TP baseline or the previous T or U tail lies there. "knee":
    # the mirror of the P-end rule, the sample of the P curve farthest below the chord between the search start and
    # the P peak (where the rising wave leaves the TP line; a curve still rising at the search start, a P wave that
    # begins before it, has no corner below the chord and keeps the edge); "not_found": that beat's P wave is not
    # delineated; None: the edge is kept. The reason is that of the P-end rule: a bound at its search limit is no
    # bound.
    "p_onset_edge_rule": None,
    "p_hump_frac": 0.5,         # P peak: the latest local maximum of the RMS curve reaching this fraction of the
    #                             largest in the window (None: the largest)
    # The Zhang window of the T end starts no earlier than the QRS offset, so that an early T peak within
    # t_window_ms of the QRS is not pinned by the QRS samples (AF records: T end = T peak, QT 100-145 ms short).
    # False: the window is not clipped.
    "zhang_clip": True,
    # A T-peak candidate that lies in the next beat's P-wave zone (within t_next_p_zone_ms before the next QRS
    # onset) and later than t_peak_max_corr_ms x sqrt(RR / 1 s) after the QRS onset (a rate-corrected T-peak time
    # above 480 ms, about a QTc of 580 ms) is not the T peak but the next P wave (sinus tachycardia whose P waves the
    # P search did not find: QT +190-240 ms). None disables.
    "t_peak_max_corr_ms": 480.0,
    "t_next_p_zone_ms": 300.0,  # ms: the next beat's P-wave zone, this long before the next QRS onset (see above)
    # Windows and counts of the steps in the body
    "qrs_resume_max_count": 3,  # count: late QRS components appended after the offset at most this many times
    "ref_level_ms": 10.0,       # ms: the reference level is the mean of the low-passed signal over this window
    #                             before the global QRS onset
    "p_min_search_ms": 40.0,    # ms: a P search window shorter than this finds no P wave
    "next_p_tol_ms": 40.0,      # ms: the largest wave after the QRS within +/- this of the next P peak (P peak + RR)
    #                             is the next P wave
    "t_min_search_ms": 40.0,    # ms: a T search window shorter than this finds no T wave
    "t_lead_min_search_ms": 20.0,   # ms: a lead T search window shorter than this finds no lead T wave
    "p_after_t_ms": 20.0,       # ms: the final P search starts this long after the previous beat's T end
    "p_lead_slack_ms": 20.0,    # ms: a lead's own P bounds are searched this far outside the global P bounds
    "u_before_next_p_ms": 10.0,     # ms: the U search ends this long before the next P onset (P onset + RR)
    "u_min_search_ms": 40.0,    # ms: a U search window shorter than this finds no U wave
    "floor_pct": 10,            # percent: the floor of a velocity curve (global and per lead) is this percentile
    #                             of the whole beat
    "p_line_level_ms": 10,      # ms: with p_reference "tp_pr_line", the levels at the two ends of the P search are
    #                             means over this long a window
}

#: the values each rule parameter of DEFAULTS accepts (None where the rule can be switched off); checked at the
#: start of ecg_delineate_avg_beat, so that a misspelt rule is an error and not another rule
RULE_VALUES = dict(
    curve_stat=("rms", "std", "std_signal"),
    qrs_off_floor=("after_min", "percentile"),
    t_end_rule=("fusion", "zhang", "tangent", "half_gaussian"),
    t_off_lead_rule=("aha4", None),
    t_lead_edge_rule=("window", "bound"),
    tan_slope=("raw", "half_gaussian", "poly3"),
    tan_baseline=("hg_level", "reference", "segment_line"),
    hg_peak_rule=("detected", "envelope_poly"),
    p_reference=("qrs_onset", "tp_pr_line"),
    p_bound_rule=("zhang", "level", "both", "half_gaussian", "tangent"),
    p_slope_sides=("end", "both", "onset"),
    p_end_edge_rule=("knee", "slope_min", None),
    p_onset_edge_rule=(None, "knee", "not_found"),
)

#: unitless: the consistency factor of the median absolute deviation for a Gaussian SD (1 / Phi^-1(3/4))
MAD_TO_SD = 1.4826


def _lp(x, fs, fc, pad_periods=3):
    """Zero-phase 2nd-order Butterworth low-pass at `fc` (Hz) along the last axis.

    Forward-backward filtering keeps the waves in place (no phase shift of the boundaries). The signal is padded (odd
    extension) by `pad_periods` (count, default 3) periods of the cut-off, at most its length less one sample, so the
    filter's edge transients are reduced at the ends of the beat. `x` (leads x samples or samples,) and `fs` (Hz);
    returns an array of the shape of `x`, a copy of `x` when `fc` is None or not below the Nyquist frequency.
    """
    # No low-pass to apply: a cut-off at or above Nyquist leaves the signal unchanged.
    if fc is None or fc >= fs / 2:
        return x.copy()
    # Second-order sections, run forward and backward; the pad length is whole periods of the cut-off in samples
    # (1e-9 keeps an exact ratio fs / fc from rounding down).
    sos = butter(2, fc / (fs / 2), output="sos")
    return sosfiltfilt(sos, x, axis=-1, padtype="odd", padlen=min(x.shape[-1] - 1, pad_periods * int(np.floor(fs / fc + 1e-9))))


def _runs_below(v, th, start, step, stop, k):
    """First sample of the first run of `k` samples below a threshold, walking from `start` toward `stop`.

    Walk from `start` by `step` (+1 or -1) toward `stop` (inclusive): the first sample i where v stays < th for k
    samples (i, i+step, ...). A wave boundary needs such a run (`iso_ms`) so that a single low sample inside the wave
    does not end it; the caller takes i - step (the last sample above) as the boundary. Indices are 0-based; None when
    no run is found before `stop`.
    """
    # n counts the current run below the threshold; first is where that run started.
    i, n = start, 0
    first = None
    while (step < 0 and i >= stop) or (step > 0 and i <= stop):
        if v[i] < th:
            if n == 0:
                first = i
            n += 1
            if n >= k:
                return first
        else:
            n = 0
        i += step
    return None


def _first_valley(v, a, b, th, rise=10, rise_ratio=1.5):
    """First valley of a velocity curve `v` below `th` in the samples [a, b] (0-based, inclusive).

    A valley is a local minimum below `th` after which v rises to `rise_ratio` (unitless, default 1.5) times its
    value within `rise` samples (default 10): a valley, not a shoulder of a slowly falling curve. Used to end the QRS
    at the deep velocity minimum before a steep ST-T segment, which keeps the velocity above the run-below threshold.
    Returns the sample index, or None.
    """
    # The first and last samples have no two neighbors and cannot be a local minimum.
    for j in range(max(1, a), min(len(v) - 1, b + 1)):
        # Local minimum below th, then a rise (1e-9 so that a zero minimum on a flat curve does not count).
        if v[j] < th and v[j] <= v[j - 1] and v[j] <= v[j + 1] and \
                np.max(v[j:min(len(v), j + rise + 1)]) >= rise_ratio * v[j] + 1e-9:
            return j
    return None


def _lead_off_past_turn(xl, al, off, g_end, stop, th, k, base, return_uv):
    """Move a lead's QRS offset past the extremum of a terminal deflection that is still returning to the baseline.

    A lead's QRS offset is where its terminal deflection returns to the baseline or flattens, not
    the extremum of that deflection. The slope rule (`_runs_below`) also stops at the broad nadir of a wide S wave
    (complete RBBB, lead I: |slope| below its threshold for `iso_ms` at the bottom of the S), and the S then lost its
    duration. A candidate `off` is kept when the lead lies within `return_uv` of its level at the QRS onset `base`
    (back at the baseline), or when, up to the global QRS offset `g_end`, the lead does not move back toward that
    level by more than `return_uv` (flattened: a plateau, an elevated J point); otherwise the deflection is still
    returning, and the offset moves to the earlier of where the lead is back within `return_uv` of `base` and where,
    after the slope `al` has risen above `th` again, it next stays below `th` for `k` samples (up to `stop`; kept when
    neither is found). `xl` the lead (low-passed, uV), `al` its |slope| (uV/ms), `th` the slope threshold (uV/ms),
    `k` the run length (samples), `base` the lead's level at the QRS onset (uV); `off`, `g_end`, `stop` 0-based
    samples. Returns the offset (0-based sample).
    """
    # Each pass moves the offset forward; the bound on the passes only guards the loop.
    for _ in range(len(xl)):
        dev = xl[off] - base
        # Back at the baseline, or past the global QRS offset: the offset stands.
        if abs(dev) <= return_uv or off >= g_end:
            return off
        back = np.sign(dev) * (dev - (xl[off + 1:g_end + 1] - base))    # uV: movement toward the base level
        # The lead does not move back toward the baseline before the global offset: flattened, the offset stands.
        if back.size == 0 or float(np.max(back)) <= return_uv:
            return off
        # The deflection is still returning: candidates after the slope has risen above the threshold again.
        up = np.flatnonzero(al[off + 1:stop + 1] >= th)
        if up.size == 0:
            return off
        f = _runs_below(al, th, off + 1 + int(up[0]), +1, stop, k)
        flat = (f - 1) if f is not None else None                  # where the slope flattens again
        near = np.flatnonzero(np.abs(xl[off + 1:stop + 1] - base) <= return_uv)
        at_base = off + 1 + int(near[0]) if near.size else None    # where the lead is back at its base level
        # The earlier of the two candidates; none later than the current offset: it stands.
        ends = [e for e in (flat, at_base) if e is not None and e > off]
        if not ends:
            return off
        off = min(ends)
    return off


def _t_end_estimate(rule, x, fs, last, end, zt, pol, p):
    """One T-end estimator on curve x, for `t_end_rule` "fusion".

    `rule`: "zhang" (the area indicator, given as zt), "hg" (half-Gaussian, center + hg_k widths; Fattahi and Sameni
    2022, p. 7), "hann" (end of the fitted half raised cosine's support), "sigmoid" (partial sigmoid, t0 + 2 tau),
    "tan_poly" (tangent of a cubic fitted from the peak to zt, meeting the half-Gaussian's fitted level). `last` is
    the (last) T peak and `end` the end of the search (0-based samples), `pol` the T wave's polarity (+1 or -1), `p`
    the parameters. Returns a float sample (0-based) or None (no estimate).
    """
    if rule == "zhang":
        return None if zt is None else float(zt)
    opts = {"fit": p["hg_fit"], "segment": p["hg_segment"]}
    # Model-based ends: a one-sided model fitted after the peak, its end read from the fitted parameters.
    if rule in ("hg", "hann", "sigmoid"):
        opts["shape"] = {"hg": "gauss", "hann": "hann", "sigmoid": "sigmoid"}[rule]
        hg = half_gaussian_bounds(x, fs, last, last, end, opts, pol, p["hg_k"])
        return hg["offset"]
    # Tangent of a smooth cubic on the descending limb (peak to the area-indicator end), met with the baseline level
    # fitted by the half-Gaussian on that side.
    if rule == "tan_poly":
        if zt is None:
            return None
        hg = half_gaussian_bounds(x, fs, last, last, end, dict(opts, shape="gauss"), pol, p["hg_k"])
        cv = model_curve(x, len(x), poly=(last, zt, 3))
        if cv is None:          # a limb too short for the cubic: no model tangent (not the noisy sample tangent)
            return None
        return tangent_baseline_bound(x, fs, last, last, end, pol, "right", _finite_or_none(hg["level_right"]), None, cv)
    raise ValueError("unknown T-end estimator " + repr(rule))


def _t_end_fused(x, fs, last, end, zt, pol, p, drop_past_end=False):
    """Fused T end: the median of the T-end estimators that give a value.

    The median of the estimators `t_end_fusion` that give a value (Li et al. 2026, p. 4: the QT as the median of
    independent estimators), clipped to [last + 1, end]. None (not delineated) when the area indicator finds no end
    in the search range (zt None): the wave runs past the window, and a model fitted to its truncated limb would only
    be clipped to the window's end. With `drop_past_end` (the lead T ends), an estimate at or beyond
    `end` gives no value: clipping it to `end` pinned the lead's point at the window's edge, where the latest-lead
    rule could take it. The global T end keeps the clipped estimates (dropping them lost the T wave of fast rhythms
    whose window ends at the next beat, e.g. 2:1 atrial flutter). `last`, `end`, `zt` and the result are 0-based
    samples; the result is an int or None.
    """
    if zt is None:
        return None
    v = [e for e in (_t_end_estimate(r, x, fs, last, end, zt, pol, p) for r in p["t_end_fusion"])
         if e is not None and not (drop_past_end and e >= end)]
    if not v:
        return None
    return int(np.round(min(end, max(last + 1, float(np.median(v))))))


def _finite_or_none(v):
    """A fit field of half_gaussian_bounds (NaN when the side is not fitted) as a float, or None when missing."""
    return None if v is None or not np.isfinite(v) else float(v)


def _first_set(x, default):
    """`x` unless it is None, else `default` (a sample index 0 is a set index; `x or default` dropped it)."""
    return x if x is not None else default


def _zhang_end(s, a, b, w, pol, floor=None, edge_none=False):
    """End of a wave by the area indicator of Zhang et al. (2006).

    argmax over t in [a, b] of pol * sum_{tau=t-w+1..t} (s(tau) - s(t)): the area between the curve over the last
    `w` samples and its value at t is largest where the wave has just ended. `pol` (+1 or -1) is the wave's polarity,
    `w` the window (samples). With `floor` (a sample index) the window starts no earlier than it (the T end: the QRS
    offset, so that an early T peak within w of the QRS is not dominated by the QRS samples). With `edge_none`, an
    argmax at b, the search's last sample, is no end found: the wave runs past the window (None). Indices are 0-based;
    None when the range is empty.
    """
    if b <= a:
        return None
    # Cumulative sum with a leading zero: the window sum over [lo, t] is c[t + 1] - c[lo].
    c = np.concatenate([[0.0], np.cumsum(s)])
    best, arg = -np.inf, None
    for t in range(a, b + 1):
        lo = max(0 if floor is None else int(floor), t - w + 1)
        val = pol * ((c[t + 1] - c[lo]) - (t + 1 - lo) * s[t])
        if val > best:
            best, arg = val, t
    if edge_none and arg == b:
        return None
    return arg


def _zhang_start(s, a, b, w, pol):
    """Onset of a wave by the time-reversed area indicator.

    The onset of a wave whose (first) peak is at b, searched in [a, b] (0-based samples): the end found by
    `_zhang_end` on the reversed curve, mapped back to the forward axis. `w` the window (samples), `pol` the wave's
    polarity. Returns a sample index or None.
    """
    # Reverse the curve: the onset becomes an end, sample t maps to n - 1 - t.
    r = s[::-1]
    n = len(s)
    e = _zhang_end(r, n - 1 - b, n - 1 - a, w, pol)
    return None if e is None else n - 1 - e


def _level_bounds(c, a, pk, b, frac):
    """Onset and end of a hump by a level fraction of its height above each side's minimum.

    The hump of curve `c` peaks at `pk`: the onset is the last sample before `pk` (from `a`) and the end the first
    after it (up to `b`) where `c` is at most its lowest value on that side plus `frac` (unitless) of the hump above
    it. Each side has its own floor, so a baseline at different levels before and after the wave does not shift the
    other bound. Returns (onset, end), 0-based samples, each None when the curve does not fall that low.
    """
    # Each side's floor and threshold.
    lo_l = float(np.min(c[a:pk + 1]))
    lo_r = float(np.min(c[pk:b + 1]))
    th_l = lo_l + frac * (c[pk] - lo_l)
    th_r = lo_r + frac * (c[pk] - lo_r)
    left = np.flatnonzero(c[a:pk] <= th_l)
    right = np.flatnonzero(c[pk:b + 1] <= th_r)
    on = a + int(left[-1]) if left.size else None
    off = pk + int(right[0]) if right.size else None
    return on, off


def _slope_bounds(c, a, pk, b, frac, w):
    """Onset and end of a wave peaking at `pk` on the slope curve `c` (the RMS over leads of the signal's
    derivative): the last sample before the steepest point of the upstroke (within `w` samples before `pk`, from
    `a`) and the first after the steepest point of the downstroke (within `w` samples after `pk`, up to `b`) where
    `c` falls to `frac` of that steepest slope. The slope curve does not depend on the reference level, so a sloping
    PR segment or baseline is not part of the wave; the `w` limit keeps the upstroke of the QRS (and the end of the
    T wave) out of the wave's own slopes. `frac` is unitless; indices 0-based; returns (onset, end), each None when
    not found (both None when either side of the peak is shorter than two samples).
    """
    if pk - a < 2 or b - pk < 2:
        return None, None
    # Steepest upstroke and downstroke within w of the peak; the slices are half-open, so both searches stay fewer
    # than w samples from the peak and the upstroke search [lo, pk) leaves out the peak itself.
    lo, hi = max(a, pk - w), min(b, pk + w)
    iu = lo + int(np.argmax(c[lo:pk]))
    idn = pk + int(np.argmax(c[pk:hi]))
    left = np.flatnonzero(c[a:iu] <= frac * c[iu])
    right = np.flatnonzero(c[idn:b + 1] <= frac * c[idn])
    # Outward from the steepest points: the last low slope before the upstroke, the first after the downstroke.
    on = a + int(left[-1]) if left.size else None
    off = idn + int(right[0]) if right.size else None
    return on, off


def _knee(s, a, b):
    """Knee of a curve: the sample in [a, b] farthest from the chord s[a]-s[b].

    Used for the T onset (end of the ST segment): between the J point and the T peak, the point where the ST-T curve
    turns from the segment into the wave. Indices are 0-based; returns `a` when the range has no interior sample.
    """
    if b - a < 2:
        return a
    # Absolute distance, so a knee above or below the chord counts (ST-T curves of either sign).
    t = np.arange(a, b + 1)
    chord = s[a] + (s[b] - s[a]) * (t - a) / (b - a)
    return int(a + np.argmax(np.abs(s[a:b + 1] - chord)))


def _t_last_peak(y, a, b, frac, span):
    """Peaks of a lead's T wave, including a second component of opposite sign (a biphasic T wave).

    The largest |y| in [a, b] is the first peak; the last peak is the largest later local extreme within `span`
    samples, with |y| >= frac * max and the sign opposite to the largest (a second component), else the largest
    itself. The T end is searched after the last peak, with its polarity. Indices 0-based; returns (first_peak,
    last_peak, polarity_of_last), the polarity +1.0 or -1.0.
    """
    seg = y[a:b + 1]
    k = int(np.argmax(np.abs(seg)))
    big = abs(seg[k])
    first, pol = a + k, np.sign(seg[k]) or 1.0  # a flat segment (zero peak) counts as positive
    last, lpol = first, pol
    # A later local extreme of opposite sign, large enough, within span: the latest largest such one is the last peak.
    for j in range(k + 1, min(len(seg) - 1, k + span)):  # j + 1 must lie in the segment
        if np.sign(seg[j]) == -pol and abs(seg[j]) >= frac * big and abs(seg[j]) >= abs(seg[j - 1]) \
                and abs(seg[j]) >= abs(seg[j + 1]) and (last == first or abs(seg[j]) > abs(y[last])):
            last, lpol = a + j, -pol
    return first, last, lpol


def ecg_delineate_avg_beat(avg, fs, r_index, rr_ms=None, params=None, sv_leads=None, next_ms=None):
    """Points of multilead average beats: global points on multilead curves and the points of every lead.

    The QRS is bounded on the spatial velocity of the 40 Hz low-passed beats (per lead on |slope| inside the global
    QRS); the beats are then referred to their level just before the QRS onset and low-passed at 25 Hz, and the P and
    T waves are found on the RMS curve over leads (globally) and on each lead, their ends by the area indicator of
    Zhang et al. (2006) and, for the T end, by default the median of three estimators (Li et al. 2026, p. 4). A first
    P pass bounds the T search before the next P wave; the final P pass starts after the previous beat's T end. U
    waves are looked for per lead after the T end. The rules and the defaults are listed in the module text and in
    ``DEFAULTS``.

    Parameters
    ----------
    avg : array_like
        Average beats, leads x samples (uV), one common time axis (a vector, 1-D, 1 x n or n x 1, is one lead).
    fs : float
        Sampling frequency (Hz).
    r_index : int
        Alignment sample (R peak) of the average beats, 0-based.
    rr_ms : float, optional
        Median RR interval of the averaged beats (ms); bounds the T search and the start of
        the P search. None: only the absolute limits apply.
    params : dict, optional
        Overrides of ``DEFAULTS`` (see the module text;
        ``from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS, RULE_VALUES``). A key that is not in
        ``DEFAULTS``, or a rule parameter whose value is not one of ``RULE_VALUES``, raises ValueError.
    sv_leads : sequence of int, optional
        Leads entering the multilead (global) curves; default all. For 12 leads, the 8
        independent ones (I, II, V1-V6) avoid weighting the limb leads twice.
    next_ms : float, optional
        Time from the R peak of the averaged beats to the next beat (ms), e.g. a low
        percentile of the following RR intervals; bounds the T search, with or without ``rr_ms``. Default
        ``rr_ms``. (The rule that drops a T-peak candidate in the next beat's P-wave zone, ``t_peak_max_corr_ms``,
        needs ``rr_ms``.)

    Returns
    -------
    out : dict
        ``global``: {name: index or None} (qrs_onset, qrs_offset, p_onset, p_peak, p_offset,
        t_onset, t_peak, t_offset) from the multilead curves; ``global_extremes``: the
        earliest onset and latest offset over the per-lead points; ``leads``: one dict of
        points per lead (same names, plus u_onset, u_peak, u_offset); ``curves``: sv (spatial
        velocity, uV/ms with "rms"), t_rms, p_rms (uV) and t_search_end (the last sample of the
        T search). All points are 0-based samples of the average-beat axis.
        The outer key set is fixed. The point dicts follow the delineation interface: None is an
        absent wave, a left-out name a wave not delineated (a wave out of order is left out); the
        two are kept distinct on purpose.

    Raises
    ------
    ValueError
        For an unknown key of ``params``, a rule parameter with an unknown value, and ``curve_stat`` "std" or
        "std_signal" with fewer than two curve leads.
    """
    p = dict(DEFAULTS)
    # A misspelt parameter or rule name would silently run the defaults (or another rule): both are errors.
    unknown = sorted(str(k) for k in (params or {}) if k not in DEFAULTS)
    if unknown:
        raise ValueError(f"params: unknown parameter(s) {unknown} (the names are those of DEFAULTS)")
    p.update(params or {})
    for name, allowed in RULE_VALUES.items():
        v = p[name]
        if not ((v is None or isinstance(v, str)) and v in allowed):
            raise ValueError(f"param {name}: {v!r} is not one of {list(allowed)}")
    zc = bool(p["zhang_clip"])
    # A vector (1-D, 1 x n or n x 1) is one lead, as in the MATLAB version.
    x = np.asarray(avg, dtype=float)
    x = x.reshape(1, -1) if x.ndim == 1 or x.shape[1] == 1 else x
    nl, n = x.shape
    ms = lambda v: int(np.round(v * fs / 1000.0))     # ms -> samples
    r = int(r_index)
    idx = list(range(nl)) if sv_leads is None else list(sv_leads)
    # The leads of the global P and T curves (default: those of the QRS's spatial velocity); e.g. a wave's own
    # NSCA component (oset.ecg.delineation.ecg_wave_components_nsca)
    p_idx = idx if p["p_curve_leads"] is None else list(p["p_curve_leads"])
    t_idx = idx if p["t_curve_leads"] is None else list(p["t_curve_leads"])

    # Slopes of the QRS-band beats: low-pass (40 Hz default), then the derivative per lead.
    xq = _lp(x, fs, p["lp_qrs_hz"])
    d = np.gradient(xq, axis=1) * fs / 1000.0          # uV/ms
    stat = p["curve_stat"]

    def across(v, rows):
        """The curve over leads `rows` of v (leads x samples): RMS, or the standard deviation across the leads."""
        if stat != "rms" and len(rows) < 2:     # the SD across one lead is zero
            raise ValueError("curve_stat 'std' / 'std_signal' needs at least two curve leads")
        return np.sqrt(np.mean(v[rows] ** 2, axis=0)) if stat == "rms" else np.std(v[rows], axis=0)

    # The global QRS curve: the spatial velocity (root sum of squares of the lead slopes), or the SD across leads
    # of the slopes ("std") or of the low-passed signal ("std_signal").
    if stat == "rms":
        sv = np.sqrt(np.sum(d[idx] ** 2, axis=0))
    elif stat == "std":
        sv = across(d, idx)
    else:
        sv = across(xq, idx)
    # the next-QRS test always on a velocity curve (with "std_signal" a tall T wave reaches the signal
    # SD's QRS fraction); for "rms" and "std" this is sv itself
    sv_next = sv if stat != "std_signal" else across(d, idx)
    k_iso = max(1, ms(p["iso_ms"]))     # samples: the run below threshold that ends a QRS boundary

    # Global QRS. The steepest point of the QRS: the velocity peak within qrs_peak_search_ms of the R peak. One
    # sample is kept off each end of the beat (samples 1 to n - 2): there the velocity is a central difference, at
    # the ends np.gradient's one-sided one.
    lo_r, hi_r = max(1, r - ms(p["qrs_peak_search_ms"])), min(n - 2, r + ms(p["qrs_peak_search_ms"]))
    pk = lo_r + int(np.argmax(sv[lo_r:hi_r + 1]))
    # Thresholds are fractions of the velocity range above the beat's floor (a low percentile of the whole beat).
    floor = float(np.percentile(sv, p["floor_pct"]))
    rng = sv[pk] - floor
    lim_on, lim_off = max(0, r - ms(p["qrs_max_before_r_ms"])), min(n - 1, r + ms(p["qrs_max_after_r_ms"]))
    # Onset: walking back from the peak, the last sample before a run below the threshold (the search limit when
    # there is none).
    f = _runs_below(sv, floor + p["qrs_on_frac"] * rng, pk, -1, lim_on, k_iso)
    g_on = (f + 1) if f is not None else lim_on
    # Offset: the same walking forward, its threshold counted from the lowest velocity after the peak (a steep ST
    # segment keeps the velocity above the beat's floor).
    floor_off = floor
    if p["qrs_off_floor"] == "after_min":
        floor_off = max(floor, float(np.min(sv[pk:lim_off + 1])))
    f = _runs_below(sv, floor_off + p["qrs_off_frac"] * rng, pk, +1, lim_off, k_iso)
    g_off = (f - 1) if f is not None else lim_off
    v = _first_valley(sv, pk + ms(p["valley_min_after_peak_ms"]), g_off, floor + p["qrs_valley_frac"] * rng,
                      ms(p["valley_rise_ms"]))
    if v is not None:       # a steep ST-T keeps the velocity up: the QRS ends at the deep valley before it
        g_off = v
    # a late QRS component after a short pause (e.g. the terminal R' of a right bundle branch block): when the
    # velocity rises again to `qrs_resume_frac` of its range within `qrs_resume_ms`, the QRS continues
    for _ in range(p["qrs_resume_max_count"]):
        # The largest velocity within qrs_resume_ms after the current offset.
        a_, b_ = g_off + 1, min(lim_off, g_off + ms(p["qrs_resume_ms"]))
        if b_ <= a_:  # no samples left before the QRS search limit
            break
        j = a_ + int(np.argmax(sv[a_:b_ + 1]))
        if j == b_ and p["qrs_resume_edge_frac"] is not None:
            # still rising at the end of the window: a late QRS component when its own peak is large enough
            j_max = min(lim_off, b_ + ms(p["qrs_resume_ms"]))
            # follow the rise to its peak, for at most another qrs_resume_ms
            while j < j_max and sv[j + 1] >= sv[j]:
                j += 1
            if sv[j] < floor + p["qrs_resume_edge_frac"] * rng or j >= j_max:
                break
        elif sv[j] < floor + p["qrs_resume_frac"] * rng or j == b_:
            break
        # The component's own end, by the offset rule (run below the threshold, or an earlier valley).
        f = _runs_below(sv, floor_off + p["qrs_off_frac"] * rng, j, +1, lim_off, k_iso)
        nxt = (f - 1) if f is not None else lim_off
        v = _first_valley(sv, j + 1, nxt, floor + p["qrs_valley_frac"] * rng, ms(p["valley_rise_ms"]))
        g_off = max(g_off, v if v is not None else nxt)
    g_off = max(g_off, g_on + 1)        # at least one sample of QRS

    # QRS per lead: the same rule on the lead's |slope|, inside the global QRS (the offset up to lead_off_ext_ms
    # beyond it).
    leads, lead_off_g = [], []
    ret_uv = p["lead_off_return_uv"]
    if ret_uv is not None:      # each lead's level at the global QRS onset (as the reference level)
        base_q = np.mean(xq[:, max(0, g_on - ms(p["ref_level_ms"])):g_on + 1], axis=1)
    for l in range(nl):
        # The lead's steepest QRS sample, its floor and range.
        a = np.abs(d[l])
        seg = a[g_on:g_off + 1]
        lp_ = g_on + int(np.argmax(seg))
        fl = float(np.percentile(a, p["floor_pct"]))
        rg = a[lp_] - fl
        f1 = _runs_below(a, fl + p["lead_on_frac"] * rg, lp_, -1, g_on, k_iso)
        on = (f1 + 1) if f1 is not None else g_on
        stop = min(n - 1, g_off + ms(p["lead_off_ext_ms"]))
        fl_off = fl
        if p["qrs_off_floor"] == "after_min":
            fl_off = max(fl, float(np.min(a[lp_:stop + 1])))
        # Two offsets: the lead's own (lead_off_frac) and the one that may extend the global offset
        # (global_lead_off_frac); each past a still-returning terminal wave and to a valley at or after the global
        # offset.
        offs_ = []
        for frac, turn in ((p["lead_off_frac"], True), (p["global_lead_off_frac"], p["lead_off_return_global"])):
            f2 = _runs_below(a, fl_off + frac * rg, lp_, +1, stop, k_iso)
            off = (f2 - 1) if f2 is not None else g_off
            if ret_uv is not None and turn and f2 is not None:
                off = _lead_off_past_turn(xq[l], a, off, g_off, stop, fl_off + frac * rg, k_iso, base_q[l], ret_uv)
            v = _first_valley(a, lp_ + ms(p["valley_min_after_peak_ms"]), off, fl + p["lead_valley_frac"] * rg,
                              ms(p["valley_rise_ms"]))
            if v is not None and v >= g_off:
                off = v
            offs_.append(min(off, stop))
        off, off_g = offs_
        on = max(on, g_on)
        # An empty lead QRS falls back to the global bounds.
        if off <= on:
            on, off = g_on, g_off
        leads.append({"qrs_onset": int(on), "qrs_offset": int(off)})
        lead_off_g.append(int(off_g))
    # the global offset reaches the k-th latest lead offset (slow terminal waves, e.g. the R' of a bundle branch
    # block, have little spatial velocity); the lead offsets stay within the global QRS
    k = int(p["qrs_off_lead_k"])
    if k > 0:
        offs = sorted((lead_off_g[i] for i in idx), reverse=True)
        if len(offs) >= k:
            g_off = max(g_off, offs[k - 1])  # k counts from 1
    for pt in leads:
        pt["qrs_offset"] = min(pt["qrs_offset"], g_off)
        if pt["qrs_offset"] <= pt["qrs_onset"]:
            pt["qrs_onset"], pt["qrs_offset"] = g_on, g_off

    # Reference level: the signal just before the global QRS onset (the PR segment); the P and T curves are the
    # 25 Hz low-passed beats referred to it.
    xw = _lp(x, fs, p["lp_wave_hz"])
    k0 = max(0, g_on - ms(p["ref_level_ms"]))
    ref = np.mean(xw[:, k0:g_on + 1], axis=1, keepdims=True)
    y = xw - ref

    # P wave, first pass (bounded by the RR only): bounds the T search before the next P wave. The P search ends
    # p_gap_ms before the QRS onset.
    p_b = g_on - ms(p["p_gap_ms"])
    wP = max(2, ms(p["p_window_ms"]))  # w = 1 gives a zero area indicator at every sample
    wPo = max(2, ms(p["p_off_window_ms"]))  # w = 1 gives a zero area indicator at every sample
    p_rms0 = across(y, p_idx)
    p_slope = across(np.gradient(xw, axis=1), p_idx)     # the P slope curve, free of the reference level

    def find_p(p_a):
        """The global P wave in the samples [p_a, p_b] before the QRS onset.

        The P peak is the latest hump of the P curve reaching p_hump_frac of the largest; it must reach p_min_uv in
        one of the P curve's leads. Its onset and end come from the rule `p_bound_rule`, tightened on the slope curve
        and corrected when they sit at the edge of the search. Returns {"p_onset", "p_peak", "p_offset"} (0-based
        samples), or None when no P wave is found.
        """
        if p_b - p_a < ms(p["p_min_search_ms"]):
            return None
        p_rms = p_rms0
        if p["p_reference"] == "tp_pr_line":
            # the P curve referred to the straight line between the isoelectric levels at the two ends of the
            # search (the TP segment at its start, the PR segment at the QRS onset; straight-line baselines between
            # isoelectric points, MEANS Physicians' Manual, p. 4; Philips' reference line from P onset, Philips DXL
            # Physician's Guide, p. 33), not to the QRS-onset level alone: a baseline that is not at the QRS-onset
            # level at the start of the search otherwise makes the search start the largest 'hump' and hides the P
            # wave (LUDB, BUT PDB)
            k0 = max(1, ms(p["p_line_level_ms"]))  # at least one sample at low fs
            lv0 = np.mean(xw[p_idx, p_a:p_a + k0], axis=1, keepdims=True)
            lv1 = np.mean(xw[p_idx, max(0, g_on - k0):g_on + 1], axis=1, keepdims=True)
            tt = (np.arange(xw.shape[1]) - p_a) / float(max(1, g_on - p_a))  # no division by zero when p_a = g_on
            line = lv0 + (lv1 - lv0) * tt[None, :]
            p_rms = p_rms0.copy()
            dv = xw[p_idx, p_a:g_on + 1] - line[:, p_a:g_on + 1]
            p_rms[p_a:g_on + 1] = across(dv, list(range(dv.shape[0])))
        # P peak: the latest local maximum reaching p_hump_frac of the largest (the wave nearest the QRS; the
        # preceding T or U tail can be the larger hump), else the largest.
        seg = p_rms[p_a:p_b + 1]
        ppk = p_a + int(np.argmax(seg))
        if p["p_hump_frac"] is not None:
            loc = [j for j in range(1, len(seg) - 1) if seg[j] >= seg[j - 1] and seg[j] >= seg[j + 1]
                   and seg[j] >= p["p_hump_frac"] * seg.max()]
            if loc:
                ppk = p_a + loc[-1]
        # Present: an interior peak reaching p_min_uv in one of the P curve's leads.
        if np.max(np.abs(y[p_idx, ppk])) >= p["p_min_uv"] and p_a < ppk < p_b:
            # the P onset is searched no earlier than `p_onset_max_before_peak_ms` before the P peak (None: back
            # to the search start); with a long search window the onset otherwise runs into a drifting baseline
            on_a = p_a if p["p_onset_max_before_peak_ms"] is None else max(p_a, ppk - ms(p["p_onset_max_before_peak_ms"]))
            # Default bounds: the area indicator on the P curve (positive: an RMS or SD curve).
            pon = _zhang_start(p_rms, on_a, ppk, wP, +1.0)
            poff = _zhang_end(p_rms, ppk, g_on, wPo, +1.0)
            if p["p_bound_rule"] == "half_gaussian":
                # two half-Gaussians fitted on the P curve, one on either side of the P peak (Fattahi and Sameni
                # 2022, p. 7)
                c = ppk
                if p["hg_peak_rule"] == "envelope_poly":
                    c = envelope_poly_peak(p_rms, max(p_a, ppk - ms(p["hg_p_half_ms"])),
                                           min(g_on, ppk + ms(p["hg_p_half_ms"])), p["hg_poly_order"])
                    c = ppk if c is None else c  # segment too short for the polynomial: the P peak
                hg = half_gaussian_bounds(p_rms, fs, c, p_a, g_on, {"fit": p["hg_fit"], "segment": p["hg_segment"], "shape": p["hg_shape"]}, +1, p["hg_k"])
                pon = None if hg["onset"] is None else int(np.round(max(p_a, hg["onset"])))
                poff = None if hg["offset"] is None else int(np.round(min(g_on, hg["offset"])))
            if p["p_bound_rule"] == "tangent":
                # P onset and end where the tangents at the steepest rise and fall meet the baselines fitted on
                # either side of the P wave (the half-Gaussian levels)
                hg = half_gaussian_bounds(p_rms, fs, ppk, p_a, g_on, {"fit": p["hg_fit"], "segment": p["hg_segment"], "shape": p["hg_shape"]}, +1, p["hg_k"])
                lv0, lv1, ln0, ln1 = _finite_or_none(hg["level_left"]), _finite_or_none(hg["level_right"]), None, None
                if p["tan_baseline"] == "reference":
                    lv0 = lv1 = 0.0
                elif p["tan_baseline"] == "segment_line":
                    ln0 = segment_line(p_rms, p_a, pon) if pon is not None else None
                    ln1 = segment_line(p_rms, poff, g_on) if poff is not None else None
                cv0 = cv1 = None
                if p["tan_slope"] == "half_gaussian":
                    cv0 = model_curve(p_rms, len(p_rms), hg=hg, side="left")
                    cv1 = model_curve(p_rms, len(p_rms), hg=hg, side="right")
                elif p["tan_slope"] == "poly3":
                    cv0 = None if pon is None else model_curve(p_rms, len(p_rms), poly=(pon, ppk, 3))
                    cv1 = None if poff is None else model_curve(p_rms, len(p_rms), poly=(ppk, poff, 3))
                l0 = tangent_baseline_bound(p_rms, fs, ppk, p_a, g_on, +1, "left", lv0, ln0, cv0)
                l1 = tangent_baseline_bound(p_rms, fs, ppk, p_a, g_on, +1, "right", lv1, ln1, cv1)
                # clipped to the search, and at least one sample from the peak
                pon = None if l0 is None else int(np.round(min(ppk - 1, max(p_a, l0))))
                poff = None if l1 is None else int(np.round(max(ppk + 1, min(g_on, l1))))
            if p["p_bound_rule"] in ("level", "both"):
                lon, loff = _level_bounds(p_rms, p_a, ppk, g_on, p["p_level_frac"])
                if p["p_bound_rule"] == "level":
                    pon, poff = lon, loff
                else:
                    # "both": the bound closer to the peak of the two
                    pon = lon if pon is None else (pon if lon is None else max(pon, lon))
                    poff = loff if poff is None else (poff if loff is None else min(poff, loff))
            # Tighten on the slope curve: a bound only moves toward the peak.
            if p["p_slope_frac"] is not None:
                son, soff = _slope_bounds(p_slope, p_a, ppk, g_on, p["p_slope_frac"], ms(p["p_slope_search_ms"]))
                if p["p_slope_sides"] in ("both", "onset"):
                    pon = son if pon is None else (pon if son is None else max(pon, son))
                if p["p_slope_sides"] in ("both", "end"):
                    poff = soff if poff is None else (poff if soff is None else min(poff, soff))
            # A P end at the end of the search (p_b or later) is no bound: the edge rule replaces it.
            if p["p_end_edge_rule"] is not None and poff is not None and poff >= p_b and p_b - ppk >= 2:
                # the last p_gap_ms before the QRS onset hold the reference level (the curve is forced to zero
                # there), so the P curve is read up to p_b, where the P-peak search also stops
                if p["p_end_edge_rule"] == "knee":
                    # the corner below the chord: where the falling wave meets the PR line (the rounded top of the
                    # wave lies above the chord and is not a corner)
                    t_ = np.arange(ppk, p_b + 1)
                    chord = p_rms[ppk] + (p_rms[p_b] - p_rms[ppk]) * (t_ - ppk) / float(p_b - ppk)
                    below = chord - p_rms[ppk:p_b + 1]
                    if below.max() > 0:
                        poff = ppk + int(np.argmax(below))
                elif p["p_end_edge_rule"] == "slope_min":
                    # the least slope between the steepest P downstroke and p_b
                    hi = min(p_b, ppk + ms(p["p_slope_search_ms"]))
                    idn = ppk + int(np.argmax(p_slope[ppk:hi])) if hi > ppk else ppk
                    if p_b - idn >= 2:  # a least-slope point needs three samples, as _slope_bounds' guard
                        poff = idn + int(np.argmin(p_slope[idn:p_b + 1]))
            # A P onset at the start of its search is no bound either.
            if p["p_onset_edge_rule"] is not None and pon is not None and pon <= on_a and ppk - on_a >= 2:
                if p["p_onset_edge_rule"] == "knee":
                    # the corner below the chord, mirrored from the P end: where the TP line meets the rising wave
                    t_ = np.arange(on_a, ppk + 1)
                    chord = p_rms[on_a] + (p_rms[ppk] - p_rms[on_a]) * (t_ - on_a) / float(ppk - on_a)
                    below = chord - p_rms[on_a:ppk + 1]
                    if below.max() > 0:
                        pon = on_a + int(np.argmax(below))
                elif p["p_onset_edge_rule"] == "not_found":
                    return None
                else:
                    raise ValueError(f"unknown p_onset_edge_rule {p['p_onset_edge_rule']!r}")
            # A P wave needs both bounds, in order, ending by the QRS onset.
            if pon is not None and poff is not None and pon < ppk < poff <= g_on:
                return {"p_onset": int(pon), "p_peak": int(ppk), "p_offset": int(poff)}
        return None

    # First-pass search start: p_search_ms before the QRS onset, and within the last p_rr_frac of the RR.
    p_a0 = max(0, g_on - ms(p["p_search_ms"]))
    if rr_ms:
        p_a0 = max(p_a0, g_on - ms(p["p_rr_frac"] * rr_ms))
    p1 = find_p(p_a0)

    # T wave. End of the T search: R + t_end_max_ms, and t_end_before_next_ms before the next QRS onset when the
    # RR (or next_ms) is known.
    t_end = min(n - 1, r + ms(p["t_end_max_ms"]))
    # The time to the next beat: next_ms when given (also without rr_ms), else the median RR.
    nxt = next_ms if next_ms else rr_ms
    if nxt:
        t_end = min(t_end, g_on + ms(nxt - p["t_end_before_next_ms"]))
    # ... and before another QRS complex inside the window (a premature beat that follows most averaged beats)
    # The next QRS: the velocity above next_qrs_frac of the QRS's range, from next_qrs_skip_ms after the QRS offset.
    if sv_next is sv:
        after = np.flatnonzero(sv[g_off + ms(p["next_qrs_skip_ms"]):] > floor + p["next_qrs_frac"] * rng)
    else:
        # floor and range of the velocity curve itself, its range over the global QRS
        fl_n = float(np.percentile(sv_next, p["floor_pct"]))
        rg_n = float(np.max(sv_next[max(0, g_on):g_off + 1])) - fl_n if g_off >= g_on else 0.0
        after = np.flatnonzero(sv_next[g_off + ms(p["next_qrs_skip_ms"]):] > fl_n + p["next_qrs_frac"] * rg_n)
    if after.size:
        t_end = min(t_end, g_off + ms(p["next_qrs_skip_ms"]) + int(after[0]) - ms(p["t_end_before_next_ms"]))
    # The T search starts st_min_ms after the QRS offset (J point), on the T curve over leads.
    t_a = g_off + ms(p["st_min_ms"])
    t_rms = across(y, t_idx)
    if p1 is not None and rr_ms and rr_ms >= p["next_p_min_rr_ms"]:
        # when the largest wave after the QRS lies where the next sinus beat's P wave is (P peak + normal-to-normal
        # RR, +/- 40 ms, after its onset), it is that P wave (a T wave smaller than the P): the T search ends before it
        nxt_p = p1["p_onset"] + ms(rr_ms) - ms(p["t_end_before_next_ms"])
        seg = t_rms[t_a:t_end + 1]
        loc = [j for j in range(1, len(seg) - 1) if seg[j] >= seg[j - 1] and seg[j] >= seg[j + 1]]
        if loc:
            cand = t_a + max(loc, key=lambda j: seg[j])
            if cand > nxt_p and abs(cand - (p1["p_peak"] + ms(rr_ms))) <= ms(p["next_p_tol_ms"]):
                t_end = min(t_end, nxt_p)
    t_w, t_tail = p["t_window_ms"], p["t_tail_ms"]
    if p["t_window_rr_exp"] and rr_ms:
        # the T-end geometry scaled with the cycle, the Zhang window and (with `t_tail_rr_scaled`) the search
        # range after the T peak alike, by (RR / 1000 ms) ** t_window_rr_exp; the window must not outgrow the search
        # range, or the indicator rises to the end of the range and the T end is pinned there
        f = (rr_ms / 1000.0) ** p["t_window_rr_exp"]
        t_w = t_w * f
        if p["t_tail_rr_scaled"]:
            t_tail = t_tail * f
    wT = max(2, ms(t_w))  # w = 1 gives a zero area indicator at every sample
    # a lead's own T end may use its own window (`t_lead_window_ms`; None: the global window)
    wTl = wT if p["t_lead_window_ms"] is None else max(2, ms(p["t_lead_window_ms"]))  # w = 1: a zero area indicator
    glob = {"qrs_onset": int(g_on), "qrs_offset": int(g_off)}
    # T peak candidates: the interior local maxima of the T curve in the search window.
    seg = t_rms[t_a:t_end + 1]
    loc = [j for j in range(1, len(seg) - 1) if seg[j] >= seg[j - 1] and seg[j] >= seg[j + 1]]
    if t_end - t_a >= ms(p["t_min_search_ms"]) and loc:
        # the T peak is the largest interior local maximum of the RMS curve (not the decaying end of the QRS)
        # Drop a candidate in the next beat's P-wave zone that is too late for a T peak (it is the next P wave);
        # all candidates dropped: keep them.
        if rr_ms and p["t_peak_max_corr_ms"] is not None:
            nq = g_on + ms(next_ms if next_ms else rr_ms)
            cap = g_on + ms(p["t_peak_max_corr_ms"] * np.sqrt(rr_ms / 1000.0))
            keep = [j for j in loc if not (t_a + j > cap and nq - (t_a + j) <= ms(p["t_next_p_zone_ms"]))]
            loc = keep if keep else loc
        tp = t_a + max(loc, key=lambda j: seg[j])
        # Present: the T peak reaches t_min_uv in one of the T curve's leads.
        if np.max(np.abs(y[t_idx, tp])) >= p["t_min_uv"]:
            # the global end follows the last lobe of the RMS curve that is >= t2_frac of the largest
            last = tp
            for j in range(tp + 1, min(t_end, tp + ms(p["t2_max_ms"]))):  # j + 1 stays inside the T search
                if t_rms[j] >= p["t2_frac"] * t_rms[tp] and t_rms[j] >= t_rms[j - 1] and t_rms[j] >= t_rms[j + 1]:
                    last = j
            if p["t_end_rule"] == "fusion":
                f_end = min(t_end, last + ms(t_tail))      # the area indicator's range, as for the lead T ends
                zt = _zhang_end(t_rms, last, f_end, wT, +1.0, g_off if zc else None)
                te = _t_end_fused(t_rms, fs, last, f_end, zt, +1, p)
            elif p["t_end_rule"] == "tangent":
                # the tangent at the steepest descent after the (last) T peak, intersected with the baseline fitted
                # on that side (the half-Gaussian's level; the tangent method of AHA/ACCF/HRS recommendations, part
                # IV, p. 5)
                hg = half_gaussian_bounds(t_rms, fs, last, last, t_end, {"fit": p["hg_fit"], "segment": p["hg_segment"], "shape": p["hg_shape"]}, +1, p["hg_k"])
                lv, ln = _finite_or_none(hg["level_right"]), None
                zt = _zhang_end(t_rms, last, min(t_end, last + ms(t_tail)), wT, +1.0, g_off if zc else None)
                if p["tan_baseline"] == "reference":
                    lv = 0.0
                elif p["tan_baseline"] == "segment_line":
                    ln = None if zt is None else segment_line(t_rms, zt, t_end)
                cv = None
                if p["tan_slope"] == "half_gaussian":
                    cv = model_curve(t_rms, len(t_rms), hg=hg, side="right")
                elif p["tan_slope"] == "poly3" and zt is not None:
                    cv = model_curve(t_rms, len(t_rms), poly=(last, zt, 3))
                tb = tangent_baseline_bound(t_rms, fs, last, last, t_end, +1, "right", lv, ln, cv)
                te = None if tb is None else int(np.round(min(t_end, max(last + 1, tb))))
            elif p["t_end_rule"] == "half_gaussian":
                # a half-Gaussian fitted on the T curve after its (last) peak, up to the end of the T search
                c = last
                if p["hg_peak_rule"] == "envelope_poly":
                    c = envelope_poly_peak(t_rms, t_a, t_end, p["hg_poly_order"])
                    c = last if c is None else c  # segment too short for the polynomial: the last T peak
                hg = half_gaussian_bounds(t_rms, fs, c, c, t_end, {"fit": p["hg_fit"], "segment": p["hg_segment"], "shape": p["hg_shape"]}, +1, p["hg_k"])
                te = None if hg["offset"] is None else int(np.round(min(t_end, hg["offset"])))
            else:
                te = _zhang_end(t_rms, last, min(t_end, last + ms(t_tail)), wT, +1.0, g_off if zc else None)
            # T onset: the knee of the T curve between the QRS offset and the T peak. No T end: not delineated.
            if te is not None:
                ton = _knee(t_rms, g_off, tp)
                glob.update({"t_onset": int(ton), "t_peak": int(tp), "t_offset": int(te)})
        else:
            # below t_min_uv: the T wave is absent
            glob.update({"t_onset": None, "t_peak": None, "t_offset": None})
        g_te = glob.get("t_offset")
        # a lead's T wave lies in the global T wave (up to `t_lead_slack_ms` beyond its end)
        l_end = t_end if g_te is None else min(t_end, g_te + ms(p["t_lead_slack_ms"]))
        # The largest T amplitude over the T curve's leads: the scale of a "low" lead T wave.
        t_big = 0.0
        if l_end - t_a >= ms(p["t_lead_min_search_ms"]):
            t_big = float(np.max(np.abs(y[t_idx, t_a:l_end + 1])))
        for l in range(nl):
            pt = leads[l]
            if l_end - t_a < ms(p["t_lead_min_search_ms"]):
                continue
            # The lead's T peak (largest |y|) and its last component, with the polarity the T end is searched with.
            first, last, pol = _t_last_peak(y[l], t_a, l_end, p["t2_frac"], ms(p["t2_max_ms"]))
            if abs(y[l, first]) < p["t_min_uv"]:
                pt.update({"t_onset": None, "t_peak": None, "t_offset": None})
                continue
            if first in (t_a, l_end) or last == l_end:      # no extreme inside the window: not delineated
                continue
            e_end = min(t_end, last + ms(t_tail))
            w_end = e_end           # the end of the lead's own search window (before the global-T-end bound)
            if g_te is not None and p["t_lead_off_slack_ms"] is not None:
                # the lead's T end is bounded by the global (multilead) T end: a low, flat T wave has no sharp end
                # and the indicator drifts into the following baseline
                slack = p["t_lead_off_slack_ms"]
                if p["t_lead_low_frac"] and abs(y[l, first]) < p["t_lead_low_frac"] * t_big:
                    slack = min(slack, p["t_lead_low_slack_ms"])
                e_end = min(e_end, g_te + ms(slack))
            if e_end <= last:  # no samples after the last T peak to search
                continue
            # a T end at the end of the lead's own window is no end (the wave runs past it); at the bound
            # set by the global T end it is that bound (a low, flat T wave ends there by design)
            if p["t_lead_edge_rule"] not in ("window", "bound"):
                raise ValueError(f"unknown t_lead_edge_rule {p['t_lead_edge_rule']!r}")
            at_window = e_end == w_end or p["t_lead_edge_rule"] == "bound"
            # The lead's T end by the same rule as the global one, on the lead with the T wave's polarity; the Zhang
            # window starts no earlier than the lead's QRS offset.
            if p["t_end_rule"] == "fusion":
                zt = _zhang_end(y[l], last, e_end, wTl, pol, (_first_set(pt.get("qrs_offset"), g_off)) if zc else None,
                                edge_none=at_window)
                te = _t_end_fused(y[l], fs, last, e_end, zt, pol, p, drop_past_end=at_window)
            elif p["t_end_rule"] == "tangent":
                hg = half_gaussian_bounds(y[l], fs, last, last, e_end, {"fit": p["hg_fit"], "segment": p["hg_segment"], "shape": p["hg_shape"]}, pol, p["hg_k"])
                lv, ln = _finite_or_none(hg["level_right"]), None
                zt = _zhang_end(y[l], last, e_end, wTl, pol, (_first_set(pt.get("qrs_offset"), g_off)) if zc else None,
                                edge_none=at_window)
                if p["tan_baseline"] == "reference":
                    lv = 0.0
                elif p["tan_baseline"] == "segment_line":
                    ln = None if zt is None else segment_line(y[l], zt, t_end)
                cv = None
                if p["tan_slope"] == "half_gaussian":
                    cv = model_curve(y[l], len(y[l]), hg=hg, side="right")
                elif p["tan_slope"] == "poly3" and zt is not None:
                    cv = model_curve(y[l], len(y[l]), poly=(last, zt, 3))
                tb = tangent_baseline_bound(y[l], fs, last, last, e_end, pol, "right", lv, ln, cv)
                te = None if tb is None else int(np.round(min(e_end, max(last + 1, tb))))
            elif p["t_end_rule"] == "half_gaussian":
                if p["hg_peak_rule"] == "envelope_poly":
                    # fitted on the lead's envelope |y|, positive whatever the T polarity
                    env_l = np.abs(y[l])
                    c = envelope_poly_peak(env_l, t_a, e_end, p["hg_poly_order"])
                    c = last if c is None else c  # segment too short for the polynomial: the last T peak
                    hg = half_gaussian_bounds(env_l, fs, c, c, e_end, {"fit": p["hg_fit"], "segment": p["hg_segment"], "shape": p["hg_shape"]}, +1, p["hg_k"])
                else:
                    hg = half_gaussian_bounds(y[l], fs, last, last, e_end, {"fit": p["hg_fit"], "segment": p["hg_segment"], "shape": p["hg_shape"]}, pol, p["hg_k"])
                te = None if hg["offset"] is None else int(np.round(min(e_end, hg["offset"])))
            else:
                te = _zhang_end(y[l], last, e_end, wTl, pol, (_first_set(pt.get("qrs_offset"), g_off)) if zc else None,
                                edge_none=at_window)
            if te is None:          # the wave reaches the end of the search window: not delineated
                continue
            # lead T onset: the knee between the lead's QRS offset and its T peak
            ton = _knee(y[l], pt["qrs_offset"], first)
            pt.update({"t_onset": int(ton), "t_peak": int(first), "t_offset": int(te)})
        # 'offsets are defined as the latest deflection in any lead ... the QT interval is measured from the
        # earliest detection of depolarization in any lead to the latest detection of repolarization in any lead'
        # (GE 12SL Physician's Guide, p. 27): with `t_off_lead_k`, the global T end reaches the k-th latest lead T end
        # (as the QRS offset, `qrs_off_lead_k`), over the leads whose T wave is not low (`t_lead_low_frac` of the
        # largest; a low, flat T wave has no sharp end)
        if p["t_off_lead_rule"] == "aha4" and g_te is not None:
            # AHA/ACCF/HRS recommendations, part IV, p. 5: 'When the QT interval is measured in individual leads, the
            # lead showing the longest QT should be used ... if this measurement differs by more than 40 ms from that in
            # other leads, the measurement may be in error, and measurements from adjacent leads should be considered':
            # the latest lead T end, stepping down past any that lies more than t_off_lead_outlier_ms after the next
            # latest (read as the next one in order); the global T end is that lead's (later or earlier than the RMS
            # curve's)
            ends = sorted((leads[l]["t_offset"] for l in t_idx if leads[l].get("t_offset") is not None
                           and leads[l].get("t_peak") is not None
                           and not (p["t_lead_low_frac"] and abs(y[l, leads[l]["t_peak"]]) < p["t_lead_low_frac"] * t_big)),
                          reverse=True)
            # Step down from the latest lead T end while it is an outlier against the next one.
            gap = ms(p["t_off_lead_outlier_ms"])
            i = 0
            while i + 1 < len(ends) and ends[i] - ends[i + 1] > gap:
                i += 1
            if ends:
                glob["t_offset"] = int(ends[i])
        kt = int(p["t_off_lead_k"] or 0)
        if kt > 0 and g_te is not None:
            ends = sorted((leads[l]["t_offset"] for l in t_idx if leads[l].get("t_offset") is not None
                           and leads[l].get("t_peak") is not None
                           and not (p["t_lead_low_frac"] and abs(y[l, leads[l]["t_peak"]]) < p["t_lead_low_frac"] * t_big)),
                          reverse=True)
            # against the current global T end, which the aha4 rule above may have set: the two rules compose in
            # order
            if len(ends) >= kt and ends[kt - 1] > glob["t_offset"]:  # k counts from 1
                glob["t_offset"] = int(ends[kt - 1])

    # P wave, final pass: not before the previous beat's T end (this T end one RR earlier, plus p_after_t_ms).
    p_a = max(0, g_on - ms(p["p_search_ms"]))
    if rr_ms and glob.get("t_offset") is not None:
        p_a = max(p_a, int(glob["t_offset"]) - ms(rr_ms) + ms(p["p_after_t_ms"]))
    gp = find_p(p_a) or {"p_onset": None, "p_peak": None, "p_offset": None}
    glob.update(gp)
    # Lead P points: inside the global P wave; a lead whose P wave is large enough gets its own bounds by the area
    # indicator (within p_lead_slack_ms of the global bounds), the global bounds when its peak is not inside them.
    for l in range(nl):
        pt = leads[l]
        if gp["p_onset"] is None:
            pt.update({"p_onset": None, "p_peak": None, "p_offset": None})
            continue
        on, off = gp["p_onset"], gp["p_offset"]
        seg = y[l, on:off + 1]
        kk = on + int(np.argmax(np.abs(seg)))
        if abs(y[l, kk]) >= p["p_lead_min_uv"]:
            pol = np.sign(y[l, kk]) or 1.0  # a zero peak (p_lead_min_uv 0) counts as positive
            lon = _zhang_start(y[l], max(p_a, on - ms(p["p_lead_slack_ms"])), kk, wP, pol)
            loff = _zhang_end(y[l], kk, min(pt["qrs_onset"], off + ms(p["p_lead_slack_ms"])), wPo, pol)
            on = max(on, lon) if lon is not None else on
            off = min(off, loff) if loff is not None else off
            if not on < kk < off:
                on, off = gp["p_onset"], gp["p_offset"]
        # the lead P peak is the largest interior local extremum of |y| between the bounds (an argmax on
        # a monotone lead fell on the onset or the end); none: the global P peak when it lies inside the bounds, else
        # the lead's P wave is not delineated
        off = int(min(off, pt["qrs_onset"]))  # the lead's P wave ends by its QRS onset
        av = np.abs(y[l, on:off + 1])
        loc = [j for j in range(1, len(av) - 1) if av[j] >= av[j - 1] and av[j] >= av[j + 1]]
        if loc:
            kk = on + max(loc, key=lambda j: av[j])
        elif on < gp["p_peak"] < off:
            kk = gp["p_peak"]
        else:
            pt.update({"p_onset": None, "p_peak": None, "p_offset": None})
            continue
        pt.update({"p_onset": int(on), "p_peak": int(kk), "p_offset": off})

    # U wave per lead (after the T end, before the next P wave or QRS).
    u_lim = min(n - 1, t_end)          # t_end holds the next-QRS limit even without RR
    if rr_ms and gp.get("p_onset") is not None:
        u_lim = min(u_lim, gp["p_onset"] + ms(rr_ms) - ms(p["u_before_next_p_ms"]))
    hf = x - xw                         # what the 25 Hz low-pass removed: the beat's own noise level
    wU = max(2, ms(p["u_window_ms"]))  # w = 1 gives a zero area indicator at every sample
    for l in range(nl):
        pt = leads[l]
        if pt.get("t_offset") is None:
            if "t_offset" in pt:        # no T wave: no U wave either
                pt.update({"u_onset": None, "u_peak": None, "u_offset": None})
            continue
        # Search window: u_gap_ms to u_search_ms after the lead's T end, within the limit above.
        a = pt["t_offset"] + ms(p["u_gap_ms"])
        b = min(u_lim, pt["t_offset"] + ms(p["u_search_ms"]))
        if b - a < ms(p["u_min_search_ms"]):
            continue                    # no room to look: not delineated
        # Deflection from the line joining the two ends of the window (removes the T tail's slope and the baseline).
        line = y[l, a] + (y[l, b] - y[l, a]) * (np.arange(a, b + 1) - a) / (b - a)
        us = y[l, a:b + 1] - line
        tpol = np.sign(y[l, pt["t_peak"]]) or 1.0  # a zero T peak counts as positive
        k = int(np.argmax(tpol * us)) if p["u_concordant"] else int(np.argmax(np.abs(us)))
        noise = MAD_TO_SD * float(np.median(np.abs(hf[l] - np.median(hf[l]))))     # robust SD (MAD)
        # A U wave of the wrong polarity has no amplitude when only concordant U waves are looked for.
        amp = abs(us[k])
        if p["u_concordant"] and np.sign(us[k]) != tpol:
            amp = 0.0
        # Present: an interior peak above both the absolute and the noise-relative thresholds.
        if 0 < k < len(us) - 1 and amp >= max(p["u_min_uv"], p["u_noise_k"] * noise):
            pol = np.sign(us[k])
            # the detrended window in place on the beat axis, zero outside, for the area indicator
            sig = np.concatenate([np.zeros(a), us, np.zeros(n - b - 1)])
            uon = _zhang_start(sig, a, a + k, wU, pol)
            uoff = _zhang_end(sig, a + k, b, wU, pol)
            if uon is not None and uoff is not None and a < uon < a + k < uoff:     # onset not at the search start
                pt.update({"u_onset": int(uon), "u_peak": int(a + k), "u_offset": int(uoff)})
                continue
        pt.update({"u_onset": None, "u_peak": None, "u_offset": None})

    # Order check per lead and globally (a wave out of order is left out: not delineated).
    for pt in leads + [glob]:
        _order(pt)
    # Global extremes over the leads: the earliest onsets and the latest offsets.
    ext = {"qrs_onset": min(pt["qrs_onset"] for pt in leads), "qrs_offset": max(pt["qrs_offset"] for pt in leads)}
    for k, fn in (("p_onset", min), ("p_offset", max), ("t_offset", max)):
        v = [pt[k] for pt in leads if pt.get(k) is not None]
        ext[k] = fn(v) if v else None
    return {"global": glob, "global_extremes": ext, "leads": leads,
            "curves": {"sv": sv, "t_rms": t_rms, "p_rms": p_rms0, "t_search_end": int(t_end)}}


def _order(pt):
    """Remove, in place, the waves of a point dict `pt` that are out of order.

    A P wave must satisfy p_onset < p_peak < p_offset <= qrs_onset; a T wave qrs_offset <= t_onset <= t_peak <=
    t_offset (a T wave out of order takes its U wave with it); a U wave t_offset <= u_onset < u_peak < u_offset.
    Absent waves (None) are kept. Returns the names among the P, QRS and T points left in `pt`.
    """
    names = ("p_onset", "p_peak", "p_offset", "qrs_onset", "qrs_offset", "t_onset", "t_peak", "t_offset")
    if pt.get("p_onset") is not None and not (pt["p_onset"] < pt["p_peak"] < pt["p_offset"] <= pt["qrs_onset"]):
        for k in ("p_onset", "p_peak", "p_offset"):
            pt.pop(k, None)
    if pt.get("t_peak") is not None and not (pt["qrs_offset"] <= pt["t_onset"] <= pt["t_peak"] <= pt["t_offset"]):
        for k in ("t_onset", "t_peak", "t_offset", "u_onset", "u_peak", "u_offset"):
            pt.pop(k, None)
    if pt.get("u_peak") is not None and not (pt.get("t_offset") is not None and
                                             pt["t_offset"] <= pt["u_onset"] < pt["u_peak"] < pt["u_offset"]):
        for k in ("u_onset", "u_peak", "u_offset"):
            pt.pop(k, None)
    return [k for k in names if k in pt]
