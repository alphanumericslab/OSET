function out = sqi_ecg_12lead(ecg, fs, delineation, lead_names, opts)
% sqi_ecg_12lead - Signal and lead quality of a delineated 12-lead ECG: lead presence, artifact and
%   baseline wander grades, ensemble SNR per lead, identical first channels and Minnesota Code
%   technical problems.
%
%   Each lead is graded on the recorded ECG (before the delineation's
%   filters, which would hide the artifacts) by four signal-level measures,
%   then the record is graded:
%   1. Presence (the limits are not printed in the cited sources): the share
%      of flat windows of flat_window_ms (range at most flat_range_uv,
%      sqi_flat_segments; a disconnected electrode or missing channel),
%      measured with the mains notched, so that a disconnected lead that picks
%      up only mains hum is flat. A lead with at least absent_frac flat
%      windows is not present; a present lead with at least partial_min_s
%      seconds of flat signal is partial.
%   2. Artifact (muscle tremor): Philips DXL (AFACT) calls artifact 'present
%      when more than 16 up-and-down strokes exceeding 1mm in amplitude are
%      detected within 1 second'. Strokes of more than stroke_uv are counted
%      in 1-s windows (sqi_stroke_count, a hysteresis zig-zag) after the pace
%      spikes are removed and the mains notched (Philips grades AC noise
%      apart, as LINE); a window with more than strokes_per_s strokes has
%      artifact. Whether an 'up-and-down stroke' is one excursion or an up
%      plus a down excursion is not printed (stroke_counts_as; the default
%      'cycle' is the reading that flags fewer leads of clean records). The
%      grade is 'moderate' when fewer than artifact_marked_frac of the windows
%      have artifact and 'marked' from that share on (not printed in the
%      cited source).
%   3. Baseline wander: Philips DXL (WANDER) flags 'A steady baseline wander
%      exceeding 10mm/sec'. The largest least-squares slope of the baseline
%      (two cascaded medians) over 1-s windows (sqi_baseline_slope) is
%      compared with wander_uv_per_s; 'marked' above wander_marked_factor
%      times that (not printed in the cited source). The wander is measured
%      on the ECG as recorded: a 50/60 Hz notch leaves the baseline unchanged.
%   4. Signal quality index: the ensemble-average SNR (dB, higher is better)
%      of each present lead over the dominant beats (sqi_beat_snr; Clifford et
%      al. 2012), the mean beat as signal and the beat-to-beat deviations as
%      noise, on the delineation's filtered signals, clipped to sqi_clip_db.
%   The record grades follow:
%   - channels_1_2_3_identical: the first three leads equal sample by sample
%     within identical_tol_uv (a reading of Philips' 'channels 1, 2, 3').
%   - technical_problem (Minnesota Code rules 3 and 4): 'interferes' when
%     missing_leads_interfere or more leads other than aVR are missing ('3 or
%     more missing leads, (except aVR)') or marked artifact is in
%     marked_leads_interfere or more leads (that count is not printed in the
%     cited source); 'does_not_interfere' when a lead has artifact, wander, a
%     partial recording or is missing without reaching those counts ('Ignore
%     individual leads with muscle tremor artifact or wandering baseline');
%     'none' otherwise.
%
% Syntax:
%   out = sqi_ecg_12lead(ecg, fs, delineation)
%   out = sqi_ecg_12lead(ecg, fs, delineation, lead_names)
%   out = sqi_ecg_12lead(ecg, fs, delineation, lead_names, Name=Value)
%
% Inputs:
%   ecg: The recorded ECG given to ecg_delineate_12lead
%       (leads x samples, uV; samples x leads is accepted when its column
%       count, and not its row count, is the number of lead names, or of
%       delineated leads without lead_names)
%   fs: Sampling frequency (Hz)
%   delineation: The output struct of ecg_delineate_12lead
%   lead_names: The lead names given with ecg (cell or string array); []
%       (default): ecg has one row per delineated lead, in the order of
%       delineation.leads
%   Name-Value options:
%   pacing: The output struct of pacing_analysis_12lead: its spikes are
%       removed before the strokes are counted. Default: [] (none)
%   stroke_uv: Smallest stroke (uV; 1 mm at 10 mm/mV). Default: 100
%   strokes_per_s: A 1-s window with more strokes than this has artifact
%       (count). Default: 16
%   stroke_counts_as: 'cycle' (an up and a down excursion are one stroke) or
%       'excursion' (each is one). Default: 'cycle'
%   artifact_marked_frac: Share of the windows with artifact from which the
%       artifact is 'marked' (unitless). Default: 0.5
%   mains_hz: Mains frequencies notched before the strokes are counted and
%       the flat windows tested (Hz). Default: [50, 60]
%   mains_q: Quality factor of the notches (unitless). Default: 30
%   wander_uv_per_s: Baseline slope above which wander is present (uV/s;
%       10 mm/s). Default: 1000
%   wander_marked_factor: Marked wander above this many times
%       wander_uv_per_s (unitless). Default: 2
%   flat_window_ms: Window of the flat-segment test (ms). Default: 300
%   flat_range_uv: A window whose range is at most this is flat (uV).
%       Default: 10
%   absent_frac: A lead with at least this share of flat windows is not
%       present (unitless). Default: 0.95
%   partial_min_s: A present lead with at least this much flat signal is
%       partial (s; the flat windows times the window in whole samples).
%       Default: 1
%   identical_tol_uv: Largest difference of identical channels (uV).
%       Default: 1e-6
%   sqi_pre_ms, sqi_post_ms: Beat window of the SNR before and after the R
%       peak (ms). Default: 250, 450
%   sqi_clip_db: Bounds of the SNR (dB); infinite values are clipped to them.
%       Default: [-40, 100]
%   missing_leads_interfere: Missing leads (other than aVR) that make
%       technical problems interfere (count). Default: 3
%   marked_leads_interfere: Leads with marked artifact that make technical
%       problems interfere (count). Default: 3
%
% Outputs:
%   out: Struct, always the same fields; per-lead entries are 1 x leads over
%       delineation.leads, [] for a missing flag or grade, NaN for a missing
%       number:
%       leads: 1 x leads cell array of the lead names
%       present: 1 x leads logical
%       partial: 1 x leads cell array of logical, [] for a lead not present
%       artifact_grade, wander_grade: 1 x leads cell arrays of 'none',
%           'moderate' or 'marked'; [] for a lead not present
%       flat_frac, artifact_frac, max_strokes, max_baseline_slope_uv_s: 1 x
%           leads, the numbers behind the grades (NaN for a lead not present;
%           max_strokes NaN without a 1-s window)
%       signal_quality_index: 1 x leads ensemble SNR (dB) of every present lead
%           (NaN when not present or not measurable)
%       sqi_beats: Beats in the ensemble (count)
%       channels_1_2_3_identical: true, false, or [] with fewer than three
%           leads or no samples
%       technical_problem: 'none', 'interferes' or 'does_not_interfere'
%
%   Errors: detections_12lead_artifact_windows:stroke_counts_as (another
%   stroke_counts_as); the errors of detections_12lead_view (the recorded ECG
%   does not match the delineation).
%
% References:
%   Philips, DXL ECG Algorithm Physician's Guide, 453564106411 Rev J, 2025
%   (AFACT and WANDER criteria; 'channels 1, 2, 3 identical').
%   Atherosclerosis Risk in Communities (ARIC) Study, Protocol Manual 5:
%   Electrocardiography, version 1.0, NHLBI, 1987 (the Minnesota Code, rules 3
%   and 4 of technical problems).
%   G. D. Clifford, J. Behar, Q. Li, I. Rezek, Signal quality indices and data
%   fusion for determining clinical acceptability of electrocardiograms,
%   Physiol Meas 2012;33:1419-1433. doi:10.1088/0967-3334/33/9/1419 (the beat
%   SNR).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: The flat time of a lead counts the window in whole samples, not
%       flat_window_ms (299.26 ms, not 300 ms, at 257.3 Hz)
%   2026: Flatness is measured with the mains notched, so a lead with only
%       mains hum is flat (not present); it was measured on the recorded ECG
%   2026: The flat time per window uses the same window length as
%       sqi_flat_segments (round half to even, at least 2 samples); it
%       rounded half away from zero
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    ecg
    fs (1,1) double
    delineation (1,1) struct
    lead_names = []
    opts.pacing = []
    opts.stroke_uv (1,1) double = 100.0
    opts.strokes_per_s (1,1) double = 16
    opts.stroke_counts_as = 'cycle'
    opts.artifact_marked_frac (1,1) double = 0.5
    opts.mains_hz double = [50.0, 60.0]
    opts.mains_q (1,1) double = 30.0
    opts.wander_uv_per_s (1,1) double = 1000.0
    opts.wander_marked_factor (1,1) double = 2.0
    opts.flat_window_ms (1,1) double = 300.0
    opts.flat_range_uv (1,1) double = 10.0
    opts.absent_frac (1,1) double = 0.95
    opts.partial_min_s (1,1) double = 1.0
    opts.identical_tol_uv (1,1) double = 1e-6
    opts.sqi_pre_ms (1,1) double = 250.0
    opts.sqi_post_ms (1,1) double = 450.0
    opts.sqi_clip_db (1,2) double = [-40.0, 100.0]
    opts.missing_leads_interfere (1,1) double = 3
    opts.marked_leads_interfere (1,1) double = 3
end
FIRST_CHANNELS = 3; % the channels compared by channels_1_2_3_identical
c = detections_12lead_constants();
v = detections_12lead_view(delineation, fs, ecg, lead_names);
nl = numel(v.leads);
% The three window-wise measures on the recorded ECG; 1-s windows for strokes and slope, as the criteria count
% 'within 1 second' and in mm/sec. Flatness with the mains notched (mains hum on a disconnected lead is no
% signal); the strokes after the pace spikes are removed and the mains notched; the wander on the ECG as recorded
% (a 50/60 Hz notch leaves the baseline, two cascaded medians and a 1-s slope, unchanged).
flat = sqi_flat_segments(detections_12lead_mains_notched(v.raw, v.fs, opts.mains_hz, opts.mains_q), v.fs, ...
    window_ms=opts.flat_window_ms, flat_range=opts.flat_range_uv);
[art, counts] = detections_12lead_artifact_windows(v.raw, v.fs, opts.pacing, opts.stroke_uv, opts.strokes_per_s, ...
    opts.stroke_counts_as, opts.mains_hz, opts.mains_q);
slope = sqi_baseline_slope(v.raw, v.fs, window_s=1.0);
% The flat time of a lead: its flat windows times the window sqi_flat_segments uses, a whole number of samples
win_s = max(2, np_round(opts.flat_window_ms * v.fs / c.ms_per_s)) / v.fs;
present = false(1, nl);
partial = cell(1, nl);
agrade = cell(1, nl);
wgrade = cell(1, nl);
num = struct('flat_frac', nan(1, nl), 'artifact_frac', nan(1, nl), 'max_strokes', nan(1, nl), ...
    'max_baseline_slope_uv_s', nan(1, nl));
% Per-lead grades, of the present leads only
for i = 1 : nl
    if size(flat, 2), flat_frac = mean(flat(i, :)); else, flat_frac = 0.0; end
    ok = flat_frac < opts.absent_frac;
    present(i) = ok;
    if ~ok
        continue
    end
    partial{i} = sum(flat(i, :)) * win_s >= opts.partial_min_s;
    if size(art, 2), frac = mean(art(i, :)); else, frac = 0.0; end
    if frac == 0
        agrade{i} = 'none';
    elseif frac >= opts.artifact_marked_frac
        agrade{i} = 'marked';
    else
        agrade{i} = 'moderate';
    end
    if size(slope, 2), smax = max(abs(slope(i, :)), [], 'includenan'); else, smax = 0.0; end
    wgrade{i} = grade(smax, opts.wander_uv_per_s, opts.wander_uv_per_s * opts.wander_marked_factor);
    num.flat_frac(i) = flat_frac;
    num.artifact_frac(i) = frac;
    if size(counts, 2)
        num.max_strokes(i) = max(counts(i, :));
    end                                          % else NaN: no 1-s window
    num.max_baseline_slope_uv_s(i) = smax;
end
% Ensemble SNR over the dominant beats (all beats when none is dominant), present leads only: the deviation from
% the mean beat is the noise, so a beat of another shape would count its morphology as noise.
if isempty(v.beats)
    peaks_all = v.r_peaks;
    normal = true(size(peaks_all));
else
    peaks_all = [v.beats.r_peak];
    normal = [v.beats.normal];
end
peaks = peaks_all(normal);
if isempty(peaks)
    peaks = peaks_all;
end
[snr, nb] = sqi_beat_snr(v.signals, round(peaks), v.fs, pre_ms=opts.sqi_pre_ms, post_ms=opts.sqi_post_ms);
sqi = nan(1, nl);
for i = 1 : nl
    if present(i) && ~isnan(snr(i))
        sqi(i) = min(max(snr(i), opts.sqi_clip_db(1)), opts.sqi_clip_db(2));
    end
end
% Record grades: identical first three channels (Philips), Minnesota technical problem
same = [];
if nl >= FIRST_CHANNELS && size(v.raw, 2)         % an empty record has no samples to compare
    r = double(v.raw(1 : FIRST_CHANNELS, :));
    same = max(abs(r(2, :) - r(1, :)), [], 'includenan') <= opts.identical_tol_uv && ...
        max(abs(r(3, :) - r(1, :)), [], 'includenan') <= opts.identical_tol_uv;
end
out = struct('leads', {v.leads}, 'present', present, 'partial', {partial}, 'artifact_grade', {agrade}, ...
    'wander_grade', {wgrade}, 'flat_frac', num.flat_frac, 'artifact_frac', num.artifact_frac, ...
    'max_strokes', num.max_strokes, 'max_baseline_slope_uv_s', num.max_baseline_slope_uv_s, ...
    'signal_quality_index', sqi, 'sqi_beats', nb, 'channels_1_2_3_identical', same, ...
    'technical_problem', technical_problem(present, partial, agrade, wgrade, v.leads, ...
    opts.missing_leads_interfere, opts.marked_leads_interfere));
end

function g = grade(value, moderate, marked)
% Grade of a value against a moderate and a marked limit: 'none', 'moderate' or 'marked'. Strictly above the
% limit, as the criterion prints 'exceeding'.
if value > marked
    g = 'marked';
elseif value > moderate
    g = 'moderate';
else
    g = 'none';
end
end

function t = technical_problem(present, partial, artifact, wander, leads, missing_th, marked_th)
% Minnesota Code technical problems from the lead status: 'interferes' (rule 4: at least missing_th missing
% leads other than aVR, or at least marked_th leads of marked artifact), 'does_not_interfere' (rule 3: any
% missing, partial, artifact or wander lead below those counts) or 'none'. Calibration and centering (rules 4c-d)
% cannot be judged from digital samples and are not tested.
missing = sum(~strcmp(leads, 'aVR') & ~present);
marked = sum(strcmp(artifact, 'marked'));
if missing >= missing_th || marked >= marked_th
    t = 'interferes';
    return
end
flagged = false;
for i = 1 : numel(present)
    pa = ~isempty(partial{i}) && partial{i};
    a = ~isempty(artifact{i}) && ~strcmp(artifact{i}, 'none');
    w = ~isempty(wander{i}) && ~strcmp(wander{i}, 'none');
    flagged = flagged || pa || a || w || ~present(i);
end
if missing || flagged
    t = 'does_not_interfere';
else
    t = 'none';
end
end
