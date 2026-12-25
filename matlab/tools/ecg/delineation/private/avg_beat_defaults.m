function p = avg_beat_defaults()
% avg_beat_defaults - The default parameters of ecg_delineate_avg_beat (the Python
%   ecg_delineate_avg_beat.DEFAULTS; None is [], a tuple a cell array of strings).
%
%   Shared by ecg_delineate_avg_beat and the 12-lead chain (which completes and
%   checks its delineator settings with them), so that the two read one list.
%
% Syntax:
%   p = avg_beat_defaults()
%
% Outputs:
%   p: Struct of the default parameters, with a comment per field below
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); moved out
%       of ecg_delineate_avg_beat.m to be shared with the 12-lead chain;
%       qrs_peak_search_ms and next_qrs_skip_ms made parameters (formerly
%       fixed at 60 and 100 ms; values unchanged)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

p = struct();
p.lp_qrs_hz = 40.0;          % low-pass of the slope signals (QRS)
p.lp_wave_hz = 25.0;         % low-pass of the P and T signals
p.qrs_on_frac = 0.02;        % SV threshold, fraction of its range (onset)
p.qrs_off_frac = 0.035;      % SV threshold, fraction of its range (offset)
p.lead_on_frac = 0.03;       % per-lead |slope| threshold, fraction of its range
p.lead_off_frac = 0.025;
p.qrs_off_floor = 'after_min';  % the offset threshold is counted from the lowest velocity after the QRS peak (up
%                                 to the search limit; a steep ST segment keeps the velocity up), or 'percentile'
%                                 (the 10th percentile of the whole beat, like the onset)
p.qrs_valley_frac = 0.12;    % ... or ends at the first SV valley below this fraction (steep ST-T)
p.lead_valley_frac = 0.12;
p.qrs_resume_frac = 0.10;    % a QRS component resuming after the offset (fraction of the SV range) ...
p.qrs_resume_ms = 40.0;      % ... within this time extends the QRS
p.qrs_resume_edge_frac = 0.2;   % ... and one still rising at the end of that time when its peak reaches this
%                                 fraction ([]: such a component is ignored)
p.valley_min_after_peak_ms = 20.0;
p.valley_rise_ms = 40.0;     % a valley: the velocity rises to 1.5 times its value within this time
p.lead_off_ext_ms = 40.0;    % a lead's QRS offset may lie this far beyond the SV offset
p.global_lead_off_frac = 0.10;  % ... using lead offsets at this |slope| fraction
p.qrs_off_lead_k = 2;        % the global offset reaches the k-th latest lead offset (0: SV offset only)
% uV; a lead's QRS offset at a turning point of the lead that lies more than this from the lead's
% level at the QRS onset, while the lead moves back toward that level by more than this before the global QRS
% offset, is the extremum of a terminal wave (the nadir of a wide S), not its end: the search goes on
% (lead_off_past_turn). 20 uV: the CSE minimum wave (as p_min_uv, t_min_uv). []: the slope rule alone
p.lead_off_return_uv = 20.0;
p.lead_off_return_global = false;   % ... also for the lead offsets that extend the global offset (qrs_off_lead_k)
p.iso_ms = 8.0;              % a boundary needs this long a run below the threshold
p.qrs_peak_search_ms = 60.0;     % ms: the QRS velocity peak is searched within this of the R peak (empirical,
%                                  no record)
p.qrs_max_before_r_ms = 160.0;
p.qrs_max_after_r_ms = 220.0;
p.st_min_ms = 40.0;          % T peak searched from J + st_min_ms
p.t_end_max_ms = 650.0;      % T search ends at R + t_end_max_ms, and before the next QRS onset:
p.t_end_before_next_ms = 20.0;
p.next_qrs_frac = 0.5;       % a spatial velocity above this fraction of the QRS's after QRS end + 100 ms: next QRS
p.next_qrs_skip_ms = 100.0;  % ms: ... searched from this after the QRS offset, past the QRS's own terminal slope
%                              (empirical, no record)
p.t_window_ms = 160.0;       % Zhang window W of the T end
% Two options, off by default, for a QT that is 4 ms short of 12SL's in the median with a shortfall that grows
% with the QT (+2 ms below 360 ms, -14 ms above 440 ms; PTB-XL); this global T end is early against 12SL, Uni-G,
% LUDB and QTDB alike. (1) t_window_rr_exp: the T-end geometry, the Zhang window and (t_tail_rr_scaled) the
% search range after the T peak, scaled by (RR / 1000 ms) ^ exp, Bazett's 0.5 (AHA/ACCF/HRS recommendations,
% part IV, p. 6): removes the dependence on the QT and lowers the spread (trimmed SD 8.9 -> 8.3 ms on 500
% held-out records), but leaves a constant -8 ms. A wider base window (200 ms) only seemed to remove the bias:
% with the search range fixed at 120 ms the indicator rose to the end of the range, pinning the T end there; the
% window must not outgrow the search range. (2) t_off_lead_k: GE's definition, 'offsets are defined as the
% latest deflection in any lead' (GE 12SL Physician's Guide, p. 27), the global T end at the k-th latest lead T
% end; it overshoots (+6 ms with k = 2) because the lead T ends are themselves 12 ms late against the LUDB
% experts' lead-level marks, which have to be right first.
p.t_window_rr_exp = [];
p.t_tail_rr_scaled = true;   % with t_window_rr_exp: the search range after the T peak scaled alike
p.t_lead_window_ms = [];     % Zhang window of a lead's own T end ([]: the global window)
p.t_off_lead_k = 0;          % the global T end reaches the k-th latest lead T end (GE 12SL guide, p. 27; 0: the RMS
%                              curve only)
% The global T end is the latest lead T end, stepping past outliers (AHA/ACCF/HRS recommendations, part IV, p. 5:
% 'the lead showing the longest QT should be used ... if this measurement differs by more than 40 ms from that in
% other leads, the measurement may be in error'; GE likewise ends the QT at 'the latest detection of
% repolarization in any lead', GE 12SL Physician's Guide, p. 27). Against the cardiologists (the first reference),
% held-out halves: LUDB T end record medians bias -8 -> +4 ms, SD 20.7 -> 18.6, RMS 24.2 -> 19.1 against the end of
% the RMS curve; QTDB (two leads) RMS 37.4 -> 37.6; against 12SL (second reference) QT bias -4 -> +14 ms (the lead
% T ends are 12 ms late against LUDB). []: the end of the RMS curve over leads.
p.t_off_lead_rule = 'aha4';
p.t_off_lead_outlier_ms = 40.0;  % ... a lead T end more than this after the next latest is an outlier (AHA/ACCF/HRS
%                                  recommendations, part IV, p. 5)
% Wave boundaries from half-Gaussians fitted on either side of the wave's peak (half_gaussian_bounds;
% Fattahi and Sameni 2022, p. 7): p_bound_rule 'half_gaussian', t_end_rule 'half_gaussian'; the boundary at
% the peak minus / plus hg_k times the fitted width (beta = 3, Fattahi and Sameni 2022, p. 7)
p.t_end_rule = 'fusion';     % default 'fusion', the median of the estimators t_end_fusion (Li et al. 2026,
%                              p. 4: the QT as the median of independent estimators; the area indicator, the end
%                              of a fitted half raised cosine and the tangent of a cubic fitted on the descending
%                              limb); also 'zhang' (the area indicator alone), 'half_gaussian', 'tangent'
p.t_end_fusion = {'zhang', 'hann', 'tan_poly'};
p.hg_k = 3.0;
p.hg_shape = 'gauss';        % the model of each half: 'gauss' (half-Gaussian) or 'hann' (half raised cosine,
%                              boundary at the end of its fitted support; half_gaussian_bounds)
p.tan_slope = 'raw';         % where the tangent is taken: 'raw' (the steepest sample of the beat),
%                              'half_gaussian' (the inflection point of the fitted half-Gaussian), 'poly3' (the
%                              steepest point of a cubic fitted on the wave's limb, from the peak to the Zhang
%                              boundary): a smooth model, since the derivative of the recorded beat is noisy
p.tan_baseline = 'hg_level'; % the baseline the tangent ('tangent' rules) is intersected with: 'hg_level' (the
%                              level fitted with the half-Gaussian on that side), 'reference' (the curve's reference
%                              level, 0: the beats are referred to the level before the QRS onset), 'segment_line'
%                              (a straight line fitted on the isoelectric segment beside the wave: after the T wave
%                              from the Zhang T end to the end of the T search, the TP segment of AHA/ACCF/HRS
%                              recommendations, part IV, p. 5; before the P wave from the search start to the
%                              Zhang P onset; after it from the Zhang P end to the QRS onset, the PR segment)
p.hg_fit = 'grid';           % half_gaussian_bounds fit: 'grid' or 'nls'
p.hg_segment = 'range';      % half_gaussian_bounds segment: 'range' or 'to_minimum'
% the centre of the half-Gaussians: 'detected' (the delineator's P / T peak) or 'envelope_poly' (the largest value
% of an even-order polynomial fitted on the wave's power envelope over its expected segment: the T search window, or
% hg_p_half_ms either side of the P peak; meant for biphasic waves)
p.hg_peak_rule = 'detected';
p.hg_poly_order = 4;
p.hg_p_half_ms = 80.0;       % ms: with hg_peak_rule 'envelope_poly', the P wave's segment, this either side of the
%                              P peak
p.t_min_uv = 20.0;
% The statistic across leads of the global curves. 'rms': the RMS over leads of the P and T curves and of the
% P slope curve, and the root sum of squares of the lead derivatives for the QRS (the spatial velocity; default).
% 'std': the standard deviation across leads at each sample instead (each sample's mean over the leads removed),
% each curve on its own input (the signal for P and T, the derivative for the QRS and the P slope). 'std_signal':
% as 'std', and the QRS boundaries on the standard deviation of the (low-passed) signal itself. The idea: when a
% wave starts, the variance across leads increases, and back at the baseline it goes down to zero. Every
% threshold on these curves is a fraction of the curve's range, so no rescaling.
p.curve_stat = 'rms';
p.p_curve_leads = [];        % leads of the global P curve (1-based; []: sv_leads)
p.t_curve_leads = [];        % leads of the global T curve and of the latest-lead T end (1-based; []: sv_leads)
p.t_tail_ms = 120.0;         % the T end is searched at most this long after the (last) T peak
p.t_lead_slack_ms = 60.0;    % a lead's T peak is searched up to the global T end plus this
p.t_lead_off_slack_ms = 30.0;    % a lead's T end lies at most this long after the global T end ([]: no bound)
p.t_lead_low_frac = 0.2;     % a lead whose T peak is below this fraction of the largest lead's T peak ...
p.t_lead_low_slack_ms = 0.0; % ... ends its T wave at most this long after the global T end
% where a lead T end at the end of its search counts as "not found": 'window' only at the end of the lead's own
% window; 'bound' also at the global-T-end bound (this loses the T end of low T waves, which end at that bound by
% design; kept only to reproduce earlier results)
p.t_lead_edge_rule = 'window';
p.t2_max_ms = 100.0;         % a later T component (second lobe) is searched at most this long after the T peak ...
p.t2_frac = 0.3;             % ... and counts when >= t2_frac of the largest
p.u_gap_ms = 20.0;           % U wave searched from T end + u_gap_ms ...
p.u_search_ms = 250.0;       % ... to T end + u_search_ms (and before the next P wave / QRS)
p.u_min_uv = 25.0;           % a U wave reaches this amplitude above the line T end - window end ...
p.u_noise_k = 4.0;           % ... and this many times the beat's high-frequency noise SD
p.u_window_ms = 60.0;        % Zhang window of the U onset and end
p.u_concordant = true;       % only a U wave of the T wave's polarity (an inverted U is not looked for)
p.p_search_ms = 300.0;       % P searched up to this long before the QRS onset
p.p_onset_max_before_peak_ms = [];  % ms: the P onset at most this long before the P peak ([]: no bound)
p.p_reference = 'qrs_onset'; % the P curve's reference: 'qrs_onset' (the level at the QRS onset) or 'tp_pr_line'
p.next_p_min_rr_ms = 600.0;  % the next-P test of the T search only at RR >= this (at faster rates the wave
%                              before the QRS may be the previous T wave)
p.p_rr_frac = 0.5;           % first pass: the P wave lies in the last p_rr_frac of the RR before the QRS
p.p_gap_ms = 10.0;           % ... and not closer than this to the QRS onset (peak)
p.p_window_ms = 80.0;        % Zhang window W for the P onset
p.p_off_window_ms = 60.0;    % Zhang window W for the P end
p.p_min_uv = 20.0;
p.p_lead_min_uv = 30.0;      % a lead's own P bounds are used when its P reaches this
p.p_bound_rule = 'zhang';    % global P onset / end on the RMS curve: 'zhang' (area indicator), 'level' (where the
%                              curve falls to p_level_frac of the hump above the lowest value between the hump and
%                              the search limit), or 'both' (the bound closer to the P peak of the two); also
%                              'half_gaussian' and 'tangent'
p.p_level_frac = 0.2;
% The P bounds are tightened to where the slope curve (RMS over leads of the derivative, independent of the
% reference level) falls to this fraction of the steepest P slope on that side. The P curve is referred to the
% QRS-onset level, so a PR segment or baseline that is not flat at that level drew the P end to the QRS onset (or
% the P onset to the search start). PTB-XL, 500 records (seed 31, not the tuning sample), P duration against
% 12SL: SD 27.7 -> 21.0 ms, bias +2.3 -> -0.4, more than 60 ms too long 17 -> 9, more than 40 ms too short 3 -> 6;
% PR SD 19.8 -> 16.0 ms (0.15: SD 25.3; 0.25: 20.8, 12 too short; 0.3: 19.5, 19 too short). []: no tightening.
p.p_slope_frac = 0.2;
p.p_slope_search_ms = 60.0;  % ms: the steepest P slope is searched within this of the P peak
% which P bounds the slope curve tightens: 'end' (default), 'both' or 'onset'. On 500 tuning records against 12SL
% 'both' is better (P duration SD 21.0 against 26.3 ms), but on the evaluation sample (seed 2028) it moved the P
% onset 40-50 ms late in first-degree AV block (PR 244 -> 200 ms against 12SL's 244), and against the LUDB
% experts' boundaries (doi:10.1109/ACCESS.2020.3029211) the onset part makes the P onset later (it is already
% 12 ms later than theirs) while the end part changes nothing: 'end' tightens the P end only
p.p_slope_sides = 'end';
% A P end that, after the slope tightening, lies within p_gap_ms of the QRS onset was not found: the P curve
% (referred to the QRS-onset level) falls all the way to the QRS onset when the PR segment slopes towards that
% level, the area indicator then returns the edge of its window, and the slope curve does not fall to
% p_slope_frac (the PR segment has a slope of its own). The P end is then where the wave meets the sloping PR
% segment: 'knee', the sample of the P curve farthest below the chord between the P peak and p_gap_ms before the
% QRS onset (the reference window, where the curve is forced to zero, left out); or 'slope_min', the minimum of
% the slope curve between the steepest P downstroke and that point. []: the edge is kept. The reason: a bound at
% its search limit is no bound. Default 'knee': LUDB lead-by-lead P end RMS 17.0 -> 16.4 ms, QTDB 23.1 -> 22.4,
% P duration against 12SL SD 22.9 -> 18.7 ms (both halves; 'slope_min' 16.8, 22.8, 19.0)
p.p_end_edge_rule = 'knee';
% A P onset found at the start of its search (the previous T end + 20 ms, the RR fraction or
% p_search_ms before the QRS onset) is no bound either: the P curve, referred to the QRS-onset level, rises
% all the way back to the search start when a drifting TP baseline or the previous T or U tail lies there. 'knee':
% the mirror of the P-end rule, the sample of the P curve farthest below the chord between the search start and
% the P peak (where the rising wave leaves the TP line; a curve still rising at the search start, a P wave that
% begins before it, has no corner below the chord and keeps the edge); 'not_found': that beat's P wave is not
% delineated; []: the edge is kept. The reason is that of the P-end rule: a bound at its search limit is no
% bound.
p.p_onset_edge_rule = [];
p.p_hump_frac = 0.5;         % P peak: the latest local maximum of the RMS curve reaching this fraction of the
%                              largest in the window ([]: the largest)
% The Zhang window of the T end starts no earlier than the QRS offset, so that an early T peak within
% t_window_ms of the QRS is not pinned by the QRS samples (AF records: T end = T peak, QT 100-145 ms short).
% false: the window is not clipped.
p.zhang_clip = true;
% A T-peak candidate that lies in the next beat's P-wave zone (within t_next_p_zone_ms before the next QRS
% onset) and later than t_peak_max_corr_ms x sqrt(RR / 1 s) after the QRS onset (a rate-corrected T-peak time
% above 480 ms, about a QTc of 580 ms) is not the T peak but the next P wave (sinus tachycardia whose P waves the
% P search did not find: QT +190-240 ms). [] disables.
p.t_peak_max_corr_ms = 480.0;
p.t_next_p_zone_ms = 300.0;  % ms: the next beat's P-wave zone, this long before the next QRS onset (see above)
% Windows and counts of the steps in the body
p.qrs_resume_max_count = 3;  % count: late QRS components appended after the offset at most this many times
p.ref_level_ms = 10.0;       % ms: the reference level is the mean of the low-passed signal over this window
%                              before the global QRS onset
p.p_min_search_ms = 40.0;    % ms: a P search window shorter than this finds no P wave
p.next_p_tol_ms = 40.0;      % ms: the largest wave after the QRS within +/- this of the next P peak (P peak + RR)
%                              is the next P wave
p.t_min_search_ms = 40.0;    % ms: a T search window shorter than this finds no T wave
p.t_lead_min_search_ms = 20.0;   % ms: a lead T search window shorter than this finds no lead T wave
p.p_after_t_ms = 20.0;       % ms: the final P search starts this long after the previous beat's T end
p.p_lead_slack_ms = 20.0;    % ms: a lead's own P bounds are searched this far outside the global P bounds
p.u_before_next_p_ms = 10.0; % ms: the U search ends this long before the next P onset (P onset + RR)
p.u_min_search_ms = 40.0;    % ms: a U search window shorter than this finds no U wave
p.floor_pct = 10;            % percent: the floor of a velocity curve (global and per lead) is this percentile
%                              of the whole beat
p.p_line_level_ms = 10;      % ms: with p_reference 'tp_pr_line', the levels at the two ends of the P search are
%                              means over this long a window
end
