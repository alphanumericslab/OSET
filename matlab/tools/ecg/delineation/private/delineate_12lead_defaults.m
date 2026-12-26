function [p, c] = delineate_12lead_defaults()
% delineate_12lead_defaults - Default parameters and constants of the 12-lead
%   delineation chain (ecg_delineate_12lead and its stages).
%
%   The parameters have the internal names of the chain (delineator is the public
%   delineator_params); a Python None is [] here. The values and their comments are
%   the same as the DEFAULTS and module constants of the Python
%   oset.ecg.delineation._delineate_12lead. The public interface, with units and
%   defaults, is ecg_delineate_12lead.
%
% Syntax:
%   [p, c] = delineate_12lead_defaults()
%
% Outputs:
%   p: Struct of the default parameters (the Python DEFAULTS)
%   c: Struct of the constants: sv_leads (the eight independent leads),
%       error_text_chars, rr_next_percentile, long_record_s,
%       bayes_points, wave_points, bayes_keys, wavedet_only_keys, point_order,
%       ext_names ({external name, our name; ...})
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: paced_spike_extra_ms moved into the defaults (was the constant paced_extra_s, default unchanged);
%         avg_post_rr_margin_ms added (the window after the R peak capped by the RR)
%   2026: wavedet ('required', 'exclude') added, a key of the fusion (not compared with the calibrated params)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

p = struct();
% Hz: at most 0.67 Hz for zero-phase linear filters (AHA/ACCF/HRS recommendations, part I, p. 4)
p.hp_cutoff_hz = 0.5;
% or 'lp', 'median_200_600', 'mdmn', 'md_md_mn': an OSET baseline subtracted instead of the high-pass
p.baseline_method = 'highpass';
p.baseline_lp_hz = 0.5;          % Hz: the 'lp' baseline's cut-off (the high-pass cut-off above)
% ms: the first (median) and second stages of the median baselines (de Chazal et al. 2004)
p.baseline_median_ms = 200;
p.baseline_median2_ms = 600;
p.mains = 'auto';                % 'auto' (when a 50/60 Hz line stands out), 50, 60 (Hz) or []
p.remove_pace_spikes = true;     % before filtering and R-peak detection, as 12SL does
p.pace_spike_half_width_ms = 10.0;   % ms
% A QRS onset found before a removed pace spike, at most paced_onset_max_ms before it, moves to the spike:
% ventricular activation cannot start before its stimulus, and the blanking ramp of the spike removal leans the
% signal early (QRS onsets 10-24 ms before the spike on PTB-XL paced records). Added by interpretation.
p.paced_onset_at_spike = true;
p.paced_onset_max_ms = 40.0;     % ms
% ms: the pace spike of an averaged beat is searched up to 2 x paced_onset_max_ms + this before its R peak
% (180 ms by default), which covers the stimulus-to-R-peak delay of a paced QRS
p.paced_spike_extra_ms = 100.0;
p.rpeak_search_ms = 100.0;       % ms: half-window of the multilead refinement to the main QRS peak
p.rpeak_refractory_ms = 200.0;   % ms
% unitless: candidates below this fraction of the 75th-percentile QRS-band energy are T or P waves taken for
% beats; 0: off (Added by interpretation)
p.rpeak_min_energy_frac = 0.02;
p.rpeak_gap_factor = 1.6;        % unitless, x median RR: search back for missed beats in longer gaps; 0: off
p.cluster_corr = 0.9;            % unitless correlation (Added by interpretation)
p.cluster_amp_ratio = 2.0;       % unitless amplitude ratio (Added by interpretation)
p.cluster_width_tol_ms = [];     % ms or [] (off): QRS-width condition of a cluster's members
% count: cluster sizes this close are near ties, given to the not premature, narrower cluster (bigeminy; GE's
% primary beat type is the one of highest origin, GE 12SL Physician's Guide, p. 25). Added by interpretation.
p.cluster_tie_beats = 1;
% true: a beat the record does not wholly contain (clustering window outside the record, or in a flat run of all
% recorded leads at the record's edge) gets no cluster, no template share and no points; false: every beat is
% clustered (OSET 5.0.0)
p.cluster_exclude_incomplete = true;
p.avg_kind = 'median';           % GE prescribes a median beat (GE 12SL Physician's Guide, pp. 24-26)
% 'per_beat_median' (each dominant beat delineated on its own, each point the median over the beats), 'average'
% (the median beat's own points), 'wavedet', 'lsim' or 'bayes' (the fusion of several delineators)
p.fiducial_source = 'bayes';
% params of the caller's wavedet; the fusion's components always run with their calibrated params
p.wavedet_params = [];
p.bayes_reference = '12sl';      % the reference of the fusion's calibration: '12sl' or 'cardiologists'
p.bayes_calibration = [];        % []: the calibration shipped in python/src/oset/data for bayes_reference
p.bayes_gate_ms = 40.0;          % ms: a method this far from the median of the corrected estimates is left out
% 'required': the fusion runs its wavedet-based components (the optional package third_party/wavedet;
% OSET:missingDependency without it); 'exclude': they are left out, even when present (warning: the results differ)
p.wavedet = 'required';
% 'per_beat': the median over the beats of each beat's latest lead T end; 'leads': the latest merged lead T end.
% The latest of 12 noisy lead values is biased late; the median over the beats first removes the noise before
% the extreme is taken.
p.t_end_global = 'per_beat';
% 'independent': I, II, V1-V6 (III, aVR, aVL and aVF are combinations of I and II; with 'all' these two leads
% weigh twice in the global curves)
p.global_curve_leads = 'independent';
p.wavedet_slr_leads = [];        % 'independent': wavedet's multilead rules over I, II, V1-V6 only (same reason)
p.avg_pre_ms = 500.0;            % ms: average-beat window before the R peak
p.avg_post_ms = 700.0;           % ms: ... and after it, at most (see avg_post_rr_margin_ms)
% ms; []: off. The window after the R peak ends this long before the next beat's R peak, at the RR that follows
% the averaged beats (their 25th percentile, the bound of the delineator's T search): the next QRS onset precedes
% its R peak by up to half a wide QRS (120 ms, the lower limit of complete bundle branch block, Surawicz et al.
% 2009), so the window holds no part of the next QRS. The capped window is at least the delineator's
% qrs_peak_search_ms (60 ms by default), so that it always holds the QRS.
p.avg_post_rr_margin_ms = 60.0;
p.delineator = struct();         % overrides of the ecg_delineate_avg_beat defaults
p.global_points = 'multilead';   % 'multilead' (spatial velocity / RMS curves) or 'extremes' (over the leads)
p.beat_min_corr = 0.6;           % unitless: template correlation a beat's points need (Added by interpretation)
% ms: lag ranges of the template matching per wave. The P lag is narrow: the PR interval of conducted beats
% changes little from beat to beat, and a wide lag lets the match follow a P wave not locked to the QRS
% (dissociation) and fake a constant PR (Added by interpretation).
p.beat_lag_ms = struct('p', 20.0, 'qrs', 10.0, 't', 50.0);
p.beat_p_min_corr_other = 0.8;   % unitless: P match needed by the P points of a non-dominant cluster's beats
% unitless median correlation; []: off. The median beat's P wave counts only when the dominant beats' P
% segments match it: a P wave not time-locked to the QRS (fibrillation, dissociation) is no P wave of the
% average beat (Added by interpretation).
p.p_sync_min = 0.5;

c = struct();
% the eight independent leads of the 12-lead ECG (the leads of the global, multilead curves)
c.sv_leads = {'I', 'II', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
c.error_text_chars = 200;        % characters: length of an error's text kept when a fusion method fails
c.rr_next_percentile = 25;       % percentile: the RR that follows a beat of a cluster (the shortest usual RR)
c.long_record_s = 60.0;          % s: records longer than this use peak_det_likelihood_long_recs
% the points the Bayesian fusion replaces
c.bayes_points = {'p_onset', 'p_offset', 'qrs_onset', 'qrs_offset', 't_offset'};
% the global points of each wave: a wave is delineated or left out as a whole
c.wave_points = struct('p', {{'p_onset', 'p_peak', 'p_offset'}}, 'qrs', {{'qrs_onset', 'qrs_offset'}}, ...
    't', {{'t_onset', 't_peak', 't_offset'}});
c.bayes_keys = {'fiducial_source', 'bayes_reference', 'bayes_calibration', 'bayes_gate_ms', 'wavedet'};
% params of the caller's wavedet only: the fusion's components run with their calibrated params
c.wavedet_only_keys = {'wavedet_params', 'wavedet_slr_leads'};
% params that are not part of the fusion's calibration: either value keeps the fusion, and its components run with
% the caller's value (the calibrations were fitted before the param existed; it changes at most the edge beats)
c.uncalibrated_keys = {'cluster_exclude_incomplete'};
c.point_order = {'p_onset', 'p_peak', 'p_offset', 'qrs_onset', 'qrs_offset', 't_onset', 't_peak', 't_offset'};
% names of the per-beat points of the external delineators (OSET's LSIM; the wavedet port) in ours
c.ext_names = {'Pon', 'p_onset'; 'P', 'p_peak'; 'Poff', 'p_offset'; 'QRSon', 'qrs_onset'; ...
    'QRSoff', 'qrs_offset'; 'Ton', 't_onset'; 'T', 't_peak'; 'Toff', 't_offset'};
end
