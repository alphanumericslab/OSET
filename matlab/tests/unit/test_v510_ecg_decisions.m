function tests = test_v510_ecg_decisions
% Tests of the six decisions taken for OSET 5.1.0 on the questions raised by the ecg-diagnosis review. Each default
% is the standard reading; the value that reproduces OSET 5.0.0 is tested next to it. Mirrors
% python/tests/unit/test_v510_ecg_decisions.py (samples and cluster labels 1-based here).
%
% - st_segment_shape: 'coved' is a shape. Its J elevation floor coved_min_elev_uV defaults to brugada_min_elev_uV
%   (50 uV; 200 uV in 5.0.0); the 200 uV of the type 1 pattern is a test on j_uV made by the caller.
%   saddleback_needs_positive_t (true) lets a saddle-back be followed by a T wave that is not positive.
% - beat_clustering_correlation, ecg_delineate_12lead: a beat whose clustering window leaves the record, or runs
%   into a constant run of all leads that reaches the record's edge, is incomplete: in no cluster, in no template,
%   and reported; its R peak is kept (exclude_incomplete / cluster_exclude_incomplete false: 5.0.0).
% - pacing_analysis_12lead: a spike inside a QRS complex belongs to no beat (spike_in_qrs: 'unknown',
%   'ventricular', or 'next_beat' as in 5.0.0); in_qrs_chamber of pace_spike_classify.
% - atrial_activity_12lead: the event selection tests the marched atrial rhythm against the mean RR interval
%   (march_select_rr_stat; 'median': 5.0.0).
% - beat_class_rhythm: the beat after a premature beat is exempt from the lateness test only when the two RR
%   intervals around the premature beat span at most 2 x the reference RR x compensatory_pause_tol (1.2).
% - ecg_features_12lead: ptf_monophasic ('whole_p', or 'zero') for the P terminal force of an entirely negative P.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));     % the repository root
d = load(fullfile(root, 'datasets', 'sample-data', 'ecg_0006.mat'), 'data');
tc.TestData.x = double(d.data);                 % uV, 12 leads x 5000 samples
tc.TestData.y = tc.TestData.x;                  % held constant from the 0-based sample 4814 on: 11 ms after the last R
tc.TestData.y(:, 4815 : end) = repmat(tc.TestData.y(:, 4815), 1, size(tc.TestData.y, 2) - 4814);
tc.TestData.FS = 500;                           % Hz: ecg_0006 and the synthetic records, unless stated
tc.TestData.LEADS = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
tc.TestData.TYPE1_J_UV = 200;                   % uV: J elevation of the Brugada type 1 pattern (the caller's test)
tc.TestData.CL_FS = 500;                        % Hz: the synthetic clustering record
tc.TestData.CL_N = 3000;                        % samples
tc.TestData.CL_PEAKS = (300 : 400 : 2799) + 1;  % its R peaks (7 beats)
tc.TestData.PACE_R = [300, 500, 700, 900, 1100] + 1;   % R peaks of the paced record (fs 500 Hz: RR 400 ms)
tc.TestData.PACE_SPIKE = 330 + 1;               % 60 ms after the first R peak, inside its QRS (R - 60 .. R + 100 ms)
end

% ------------------------------------------------------------------------------------------ 1. st_segment_shape
function x = coved(j_uv, n)
% J point (0-based sample 100) at j_uv, a convex descending ST into a negative T peak (-200 uV) at sample 180
if nargin < 2, n = 300; end
j = 100; tp = 180;
x = j_uv * ones(1, n);
u = (0 : tp - j) / (tp - j);
x(j + 1 : tp + 1) = j_uv - (j_uv + 200) * u .^ 2;
x(tp + 2 : n) = -200 * exp(-(0 : n - tp - 2) / 20);
end

function x = saddle(t_uv)
% J point (0-based sample 100) at 250 uV, a trough at 120 uV, a rise to 200 uV, then the T peak (t_uv) at 200
n = 300; j = 100; tp = 200;
x = interp1([0, 20, 50, tp - j, n - j], [250, 120, 200, t_uv, 0], (0 : n - 1) - j, 'linear');
x((0 : n - 1) - j < 0) = 250;                   % as numpy.interp: the first value before the first knot
end

function b = brugada(x, params, tp)
r = st_segment_shape(x, 500, 101, params, t_peak=tp);
b = r.brugada;
end

function test_coved_is_a_shape_from_brugada_min_elev_uv(tc)
for j_uv = [60, 150, 199, 260]
    r = st_segment_shape(coved(j_uv), 500, 101, [], t_peak=181);
    tc.verifyEqual(r.brugada, 'coved');
    % the type 1 pattern is the caller's test on the J elevation
    tc.verifyEqual(strcmp(r.brugada, 'coved') && r.j_uV >= tc.TestData.TYPE1_J_UV, j_uv >= tc.TestData.TYPE1_J_UV);
end
tc.verifyEqual(brugada(coved(40), [], 181), 'other');     % below brugada_min_elev_uV
% the floor follows brugada_min_elev_uV when not given
tc.verifyEqual(brugada(coved(60), struct('brugada_min_elev_uV', 100), 181), 'other');
% OSET 5.0.0: coved_min_elev_uV = 200
v500 = struct('coved_min_elev_uV', 200);
got = arrayfun(@(j) {brugada(coved(j), v500, 181)}, [60, 150, 199, 260]);
tc.verifyEqual(got, {'other', 'other', 'other', 'coved'});
end

function test_saddleback_needs_positive_t_option(tc)
tc.verifyEqual(brugada(saddle(300), [], 201), 'saddleback');
opt = struct('saddleback_needs_positive_t', false);
for t_uv = [-200, 0]
    tc.verifyEqual(brugada(saddle(t_uv), [], 201), 'other');          % default, as 5.0.0
    tc.verifyEqual(brugada(saddle(t_uv), opt, 201), 'saddleback');
end
tc.verifyEqual(brugada(saddle(300), opt, 201), 'saddleback');
% the option changes nothing of a coved or a flat segment
tc.verifyEqual(brugada(coved(150), opt, 181), 'coved');
tc.verifyEqual(brugada(150 * ones(1, 300), opt, 201), 'other');
end

function test_st_morphology_of_the_12lead_function_follows_the_default(tc)
% ecg_morphology_st_t_12lead is the caller of st_segment_shape: ST_morphology is the shape; st_params restores the
% 200 uV floor of 5.0.0
n = 300;
beat = coved(150, n) + 1000 * exp(-0.5 * (((0 : n - 1) - 85) / 4) .^ 2);
beat(1 : 75) = 0;                               % the isoelectric level (that of the QRS onset) is 0: J is at 150 uV
pts = struct('qrs_onset', 71, 'qrs_offset', 101, 't_onset', 141, 't_peak', 181, 't_offset', 261);
d = struct('leads', {{'V1', 'V2'}}, 'ecg_filtered', zeros(2, 2000), 'r_peaks', [501 1001 1501], ...
    'dominant', true(1, 3), 'avg_beat', repmat(beat, 2, 1), 'beat_labels', ones(1, 3), 'beat_lags', zeros(1, 3), ...
    'cluster_corr', ones(1, 3), 'info', struct('p_sync', NaN), ...
    'named_points', struct('beats', {{struct(), struct(), struct()}}, 'leads', {{pts, pts}}, ...
    'global_points', struct(), 'own', struct()));
out = ecg_morphology_st_t_12lead(d, 500);
tc.verifyEqual(out.ST_morphology, {'coved', 'coved'});
out = ecg_morphology_st_t_12lead(d, 500, st_params=struct('coved_min_elev_uV', 200));
tc.verifyEqual(out.ST_morphology, {'other', 'other'});
end

% --------------------------------------------------------------- 2. incomplete beats at the edges of the record
function x = cluster_record(tc)
% Three leads of identical beats (QRS and T waves) on a slow 20 uV wander, so that no stretch is constant
t = 0 : tc.TestData.CL_N - 1;
b = zeros(size(t));
for r = tc.TestData.CL_PEAKS - 1
    b = b + 1000 * exp(-0.5 * ((t - r) / 5) .^ 2) + 250 * exp(-0.5 * ((t - r - 120) / 25) .^ 2);
end
w = 20 * sin(2 * pi * t / 700);
x = [b + w; 0.6 * b - w; -0.8 * b + 0.5 * w];
end

function test_clustering_complete_record_is_unchanged(tc)
x = cluster_record(tc); fs = tc.TestData.CL_FS; pk = tc.TestData.CL_PEAKS;
[labels, lags, corr, inc] = beat_clustering_correlation(x, fs, pk);
tc.verifyFalse(any(inc));
tc.verifyClass(inc, 'logical');
tc.verifyEqual(labels, ones(1, 7));
[l5, g5, c5] = beat_clustering_correlation(x, fs, pk, exclude_incomplete=false);
tc.verifyEqual({l5, g5, c5}, {labels, lags, corr});
[l3, g3, c3] = beat_clustering_correlation(x, fs, pk, return_incomplete=true);   % accepted (Python's switch)
tc.verifyEqual({l3, g3, c3}, {labels, lags, corr});
end

function test_clustering_beat_cut_by_a_flat_tail_is_incomplete(tc)
x = cluster_record(tc); fs = tc.TestData.CL_FS; pk = tc.TestData.CL_PEAKS;
cut = pk(end) + 3;                              % the record is constant from 3 samples after the last R
x(:, cut : end) = repmat(x(:, cut), 1, size(x, 2) - cut + 1);
[labels, lags, corr, inc] = beat_clustering_correlation(x, fs, pk);
tc.verifyEqual(inc, [false(1, 6), true]);
tc.verifyEqual(labels, [ones(1, 6), 0]);
tc.verifyEqual(lags(end), 0);
tc.verifyTrue(isnan(corr(end)));
tc.verifyTrue(all(corr(1 : end - 1) > 0.99));
% OSET 5.0.0: every beat is clustered, the cut beat makes a cluster of its own; it is still reported
[l5, ~, c5, i5] = beat_clustering_correlation(x, fs, pk, exclude_incomplete=false);
tc.verifyEqual(l5, [ones(1, 6), 2]);
tc.verifyTrue(isfinite(c5(end)));
tc.verifyEqual(i5, inc);
% the flat run must be of all leads and reach the edge: one lead still moving, or a flat run inside, is data
full = cluster_record(tc);
y = x;
y(3, cut : end) = full(3, cut : end);
[~, ~, ~, inc] = beat_clustering_correlation(y, fs, pk);
tc.verifyFalse(any(inc));
z = full;
z(:, 1001 : 1080) = repmat(z(:, 1001), 1, 80);
[~, ~, ~, inc] = beat_clustering_correlation(z, fs, pk);
tc.verifyFalse(any(inc));
end

function test_clustering_window_leaving_the_record_and_edge_signal(tc)
x = cluster_record(tc); fs = tc.TestData.CL_FS; pk = tc.TestData.CL_PEAKS;
first = 20;                                     % the first beat's window (60 ms + 10 ms lag) starts before the record
x0 = x(:, pk(1) - first : end);
pk0 = pk - (pk(1) - first) + 1;
[labels, ~, ~, inc] = beat_clustering_correlation(x0, fs, pk0);
tc.verifyEqual(inc, [true, false(1, 6)]);
tc.verifyEqual(labels, [0, ones(1, 6)]);
% edge_signal: the flat run is looked for in the signal before filtering (a filter turns it into a transient)
raw = cluster_record(tc);
cut = pk(end) + 3;
raw(:, cut : end) = repmat(raw(:, cut), 1, size(raw, 2) - cut + 1);
flt = raw + linspace(0, 5, tc.TestData.CL_N);   % stands for the filtered signal: no constant run left
[~, ~, ~, inc] = beat_clustering_correlation(flt, fs, pk);
tc.verifyFalse(any(inc));
[~, ~, ~, inc] = beat_clustering_correlation(flt, fs, pk, edge_signal=raw);
tc.verifyEqual(inc, [false(1, 6), true]);
tc.verifyError(@() beat_clustering_correlation(flt, fs, pk, edge_signal=raw(:, 1 : end - 1)), ...
    'beat_clustering_correlation:edge_signal');
end

function test_delineation_reports_the_incomplete_beat(tc)
x = tc.TestData.x; y = tc.TestData.y; fs = tc.TestData.FS; L = tc.TestData.LEADS;
full = ecg_delineate_12lead(x, fs, L, fiducial_source='average');
tc.verifyEmpty(full.incomplete_beats);
tc.verifyTrue(all(full.beat_labels == 1));
d = ecg_delineate_12lead(y, fs, L, fiducial_source='average');
r = d.r_peaks(:).';
nb = numel(r);
tc.verifyEqual(nb, numel(full.r_peaks));        % the R peak stays: RR intervals and rate are unchanged
tc.verifyEqual(double(d.incomplete_beats(:).'), double(r(end)));
tc.verifyEqual(double(d.beat_labels(:).'), [ones(1, nb - 1), 0]);
tc.verifyFalse(logical(d.dominant(end)));
tc.verifyTrue(all(d.dominant(1 : end - 1)));
tc.verifyTrue(isnan(d.cluster_corr(end)));
tc.verifyTrue(d.info.params.cluster_exclude_incomplete);
% the incomplete beat is no beat of the average: the global points are those of the complete record's beats
tc.verifyLessThanOrEqual(abs(d.global_points.QRSon - full.global_points.QRSon), 2);
tc.verifyLessThanOrEqual(abs(d.global_points.QRSoff - full.global_points.QRSoff), 2);
f = ecg_features_12lead(y, fs, L, delineation=d);
f0 = ecg_features_12lead(x, fs, L, delineation=full);
tc.verifyEqual(f.R_peaks_count, f0.R_peaks_count);
tc.verifyEqual(f.ventricular_rate_bpm, f0.ventricular_rate_bpm, 'AbsTol', 0.5);
% its class is not decided
b = beat_classify_12lead(y, fs, d, L);
tc.verifyEqual(b.beat_class{end}, 'unclassified');
tc.verifyFalse(b.usable(end));
tc.verifyTrue(all(strcmp(b.beat_class(1 : end - 1), 'dominant')));
% OSET 5.0.0: the cut beat is clustered (a shape of its own) and classified
d5 = ecg_delineate_12lead(y, fs, L, fiducial_source='average', cluster_exclude_incomplete=false);
tc.verifyEqual(double(d5.beat_labels(:).'), [ones(1, nb - 1), 2]);
tc.verifyEqual(double(d5.incomplete_beats(:).'), double(r(end)));    % reported whatever the option
tc.verifyFalse(d5.info.params.cluster_exclude_incomplete);
b5 = beat_classify_12lead(y, fs, d5, L);
tc.verifyTrue(b5.usable(end));
end

% ------------------------------------------------------------------------------- 3. a pace spike inside a QRS
function [x, d] = paced_record(tc)
% Five wide beats in 12 leads and one 3000 uV spike inside the first QRS complex; its delineation by hand
R = tc.TestData.PACE_R; L = tc.TestData.LEADS;
t = 1 : 1400;
b = zeros(size(t));
for r = R
    b = b + 1000 * exp(-0.5 * ((t - r) / 12) .^ 2);
end
x = repmat(b, 12, 1);
x(:, tc.TestData.PACE_SPIKE) = x(:, tc.TestData.PACE_SPIKE) + 3000;
n = numel(R);
beats = arrayfun(@(r) {struct('qrs_onset', r - 30, 'qrs_offset', r + 50)}, R);
d = struct('leads', {L}, 'ecg_filtered', x, 'r_peaks', R, 'dominant', true(1, n), 'avg_beat', zeros(12, 200), ...
    'beat_labels', ones(1, n), 'beat_lags', zeros(1, n), 'cluster_corr', ones(1, n), ...
    'info', struct('p_sync', NaN), 'named_points', struct('beats', {beats}, ...
    'leads', {repmat({struct()}, 1, 12)}, 'global_points', struct(), 'own', struct()));
end

function test_spike_inside_a_qrs_belongs_to_no_beat(tc)
[x, d] = paced_record(tc); fs = tc.TestData.FS; L = tc.TestData.LEADS;
out = pacing_analysis_12lead(x, fs, d, L);
tc.verifyEqual(double(out.pace_spikes(:).'), tc.TestData.PACE_SPIKE);
tc.verifyEqual(out.spike_chamber, {'unknown'});
tc.verifyTrue(isnan(out.spike_beat));
tc.verifyTrue(all(cellfun(@isempty, out.beat_paced)));
tc.verifyEqual(out.pace_spike_associated_count, 0);
% a pseudo-fusion spike: ventricular, its beat not paced
out = pacing_analysis_12lead(x, fs, d, L, spike_in_qrs='ventricular');
tc.verifyEqual(out.spike_chamber, {'ventricular'});
tc.verifyTrue(isnan(out.spike_beat));
tc.verifyTrue(all(cellfun(@isempty, out.beat_paced)));
tc.verifyEqual(out.pace_spike_associated_count, 1);
% OSET 5.0.0: the QRS offsets are not used, the spike is an atrial spike of the next beat
out = pacing_analysis_12lead(x, fs, d, L, spike_in_qrs='next_beat');
tc.verifyEqual(out.spike_chamber, {'atrial'});
tc.verifyEqual(double(out.spike_beat), 2);
tc.verifyEqual(out.beat_paced, {[], 'atrial', [], [], []});
tc.verifyError(@() pacing_analysis_12lead(x, fs, d, L, spike_in_qrs='atrial'), ...
    'pacing_analysis_12lead:spike_in_qrs');
end

function test_pace_spike_classify_in_qrs_chamber(tc)
R = tc.TestData.PACE_R; fs = tc.TestData.FS; s = tc.TestData.PACE_SPIKE;
on = R - 30; off = R + 50;
[ch, bo, bp] = pace_spike_classify(s, R, fs, qrs_onsets=on, qrs_offsets=off);
tc.verifyEqual(ch, {'unknown'});
tc.verifyTrue(isnan(bo));
tc.verifyTrue(all(cellfun(@isempty, bp)));
[ch, bo, bp] = pace_spike_classify(s, R, fs, qrs_onsets=on, qrs_offsets=off, in_qrs_chamber='ventricular');
tc.verifyEqual(ch, {'ventricular'});
tc.verifyTrue(isnan(bo));
tc.verifyTrue(all(cellfun(@isempty, bp)));
% a spike before the QRS is not concerned
[ch, bo, bp] = pace_spike_classify(R(2) - 40, R, fs, qrs_onsets=on, qrs_offsets=off, in_qrs_chamber='ventricular');
tc.verifyEqual(ch, {'ventricular'});
tc.verifyEqual(double(bo), 2);
tc.verifyEqual(bp{2}, 'ventricular');
tc.verifyError(@() pace_spike_classify(s, R, fs, qrs_onsets=on, qrs_offsets=off, in_qrs_chamber='atrial'), ...
    'pace_spike_classify:in_qrs_chamber');
end

% ------------------------------------------------------------- 4. the RR statistic of the P-wave selection
function [kept, own, blocked] = wenckebach_select(tc, varargin)
% The onsets kept by the event selection for the beats' own P waves and the two blocked P waves, which match the
% template only as well as the march asks (0.7). fs 1000 Hz (one sample per ms); two 5:4 Wenckebach cycles (RR mean
% 1000 ms, median 880 ms); atrial cycle 800 ms.
tc.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture( ...
    fullfile(fileparts(which('atrial_activity_12lead')), 'private')));
fs = 1000;
rr_ms = repmat([900, 860, 840, 1400], 1, 2);
R = 1000 + [0, cumsum(rr_ms)] + 1;
blocked = [R(4), R(8)] + 500;                   % onsets of the blocked P waves, in the pauses
empty = struct('leads', {{'II'}}, 'ecg_filtered', zeros(1, 100), 'r_peaks', zeros(1, 0), ...
    'dominant', false(1, 0), 'beat_labels', zeros(1, 0), 'beat_lags', zeros(1, 0), 'cluster_corr', zeros(1, 0), ...
    'named_points', struct(), 'info', struct(), 'avg_beat', zeros(1, 0));
a0 = atrial_activity_12lead(empty, fs, varargin{:});
p = a0.params;
p.select_corr_min = 0.9;
p.select_fill = false;
beats = struct('r_peak', num2cell(R), 'normal', true, 'points', arrayfun(@(x) struct('p_onset', x - 200, ...
    'qrs_onset', x - 40, 'qrs_offset', x + 40, 't_offset', x + 300), R, 'UniformOutput', false));
v = struct('fs', fs, 'beats', beats, 'beat_p_corr', nan(1, numel(R)), 'detection_points', struct(), ...
    'signals', zeros(1, R(end) + 1000), 'p_sync', NaN);
own = R - 200;
merged = sortrows([own.', repmat(0.95, numel(own), 1), ones(numel(own), 1); ...
    blocked.', repmat(0.7, 2, 1), zeros(2, 1)]);
a = struct('march', struct('accepted', true, 'on_grid', true(1, size(merged, 1)), 'cycle_ms', 800), ...
    'core_p', [(1 : numel(own)).', own.', own.' + 40], 'tpl', ones(1, 10));
out = atrial12_select_p(v, a, merged, p);
kept = out(:, 1).';
end

function test_wenckebach_blocked_p_waves_are_kept_with_the_mean_rr(tc)
% more P waves than QRS complexes: the atrial cycle (800 ms) is below the mean RR (1000 ms), but not below 0.9 x
% the median RR (880 ms), which is the RR of the conducted beats
[kept, own, blocked] = wenckebach_select(tc);
tc.verifyEqual(kept, sort([own, blocked]));
[kept, own] = wenckebach_select(tc, 'march_select_rr_stat', 'median');     % OSET 5.0.0
tc.verifyEqual(kept, own);
% march_rr_stat is the statistic of the 'marched' evidence only: it does not move the selection
[kept, own, blocked] = wenckebach_select(tc, 'march_rr_stat', 'median');
tc.verifyEqual(kept, sort([own, blocked]));
end

% ------------------------------------------------------------------ 5. the beat after a premature beat
function c = after_premature(pause_ms, dominant_shape, varargin)
% Class of the beat without P wave that ends the pause after a premature atrial beat (fs 1000 Hz; sinus cycle
% 800 ms; coupling interval of the premature beat 500 ms)
r = 1000 + 800 * (0 : 4);
r(end + 1) = r(end) + 500;
r(end + 1) = r(end) + pause_ms;
r = [r, r(end) + 800 * (1 : 3)] + 1;
n = numel(r);
dom = true(1, n);
dom(7) = dominant_shape;
pr = 160 * ones(1, n);
pc = 0.95 * ones(1, n);
pr(7) = NaN;
pc(7) = NaN;
cls = beat_class_rhythm(r, 1000, dom, 'qrs_ms', 90 * ones(1, n), 'pr_ms', pr, 'p_corr', pc, varargin{:});
c = cls{7};
end

function test_beat_after_premature_exempt_up_to_compensatory_pause(tc)
% the two RR intervals around the premature beat: 500 + pause, against 2 x 800 ms x the tolerance (1.2: 1920 ms)
tc.verifyEqual(after_premature(1100, true), 'dominant');             % 1600 ms: a full compensatory pause
tc.verifyEqual(after_premature(1300, true), 'dominant');             % 1800 ms: within the tolerance
tc.verifyEqual(after_premature(1600, true), 'junctional_escape');    % 2100 ms: longer than any compensatory pause
tc.verifyEqual(after_premature(2400, true), 'junctional_escape');
% the tolerance is an input
tc.verifyEqual(after_premature(1300, true, 'compensatory_pause_tol', 1.0), 'junctional_escape');
tc.verifyEqual(after_premature(1100, true, 'compensatory_pause_tol', 1.0), 'dominant');
% OSET 5.0.0, dominant shape: always exempt
tc.verifyEqual(after_premature(2400, true, 'compensatory_pause_tol', Inf), 'dominant');
% a narrow beat of another shape: the same rule (5.0.0 had no exemption there: compensatory_pause_tol = 0)
tc.verifyEqual(after_premature(1100, false), 'unclassified');
tc.verifyEqual(after_premature(1600, false), 'junctional_escape');
tc.verifyEqual(after_premature(1100, false, 'compensatory_pause_tol', 0), 'junctional_escape');
end

% ------------------------------------------------------- 6. P terminal force of an entirely negative P wave
function v = ptf(tc, p_knots, varargin)
% [force (uV.ms), amplitude (uV), duration (ms)] of the terminal P component of a synthetic beat (fs 500 Hz): the P
% wave (0-based samples 130 to 170) has the knots p_knots (0-based sample, uV); Q -50, R 1000, S -300, T 300 uV
N = 600; L = tc.TestData.LEADS;
knots = [0 0; 130 0; p_knots; 170 0; 235 0; 240 -50; 244 0; 250 1000; 256 0; 262 -300; 270 0; 340 0; 400 300; ...
    450 0; N - 1 0];
x = interp1(knots(:, 1), knots(:, 2), 0 : N - 1);
pts = struct('p_onset', 131, 'p_peak', 151, 'p_offset', 171, 'qrs_onset', 236, 'qrs_offset', 271, ...
    't_onset', 341, 't_peak', 401, 't_offset', 451, 'u_onset', [], 'u_peak', [], 'u_offset', []);
beats = cell(1, 10);
for k = 0 : 9
    beats{k + 1} = struct('p_onset', 131 + k * 500);
end
d = struct('leads', {L}, 'avg_beat', repmat(x, numel(L), 1), 'r_peaks', 251 + (0 : 9) * 500, ...
    'named_points', struct('global_points', pts, 'leads', {repmat({pts}, 1, numel(L))}, 'beats', {beats}));
f = ecg_features_12lead([], tc.TestData.FS, L, 'delineation', d, varargin{:});
v = [f.P_terminal_force_uVms, f.P_terminal_neg_amp_uV, f.P_terminal_neg_dur_ms];
end

function test_ptf_monophasic_switch(tc)
MS = 1000 / tc.TestData.FS;                     % ms per sample
negative = [150 -100];                          % an entirely negative P wave of 100 uV
tc.verifyEqual(ptf(tc, negative), [100 * 40 * MS, 100, 40 * MS]);                  % the whole wave (as 5.0.0)
tc.verifyEqual(ptf(tc, negative, 'ptf_monophasic', 'whole_p'), ptf(tc, negative));
tc.verifyEqual(ptf(tc, negative, 'ptf_monophasic', 'zero'), [0, 0, 0]);            % no terminal component
% a biphasic P wave (+80 uV, then -60 uV) is measured the same way with both values
biphasic = [140 80; 150 0; 160 -60];
v = ptf(tc, biphasic);
tc.verifyEqual(v(2), 60);
tc.verifyGreaterThan(v(1), 0);
tc.verifyEqual(ptf(tc, biphasic, 'ptf_monophasic', 'zero'), v);
% an upright P wave has no terminal component with either
tc.verifyEqual(ptf(tc, [150 100]), [0, 0, 0]);
tc.verifyEqual(ptf(tc, [150 100], 'ptf_monophasic', 'zero'), [0, 0, 0]);
tc.verifyError(@() ptf(tc, negative, 'ptf_monophasic', 'half'), 'ecg_features_12lead:input');
end
