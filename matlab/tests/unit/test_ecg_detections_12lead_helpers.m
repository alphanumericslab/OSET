function tests = test_ecg_detections_12lead_helpers
% The shared helpers of the 12-lead detectors (tools/ecg/detections_12lead): constants, lead names, optional
% numbers, recorded-ECG rows, the delineation view, per-lead outputs, the morphology guard, the artifact windows,
% the QRS windows, the local P search, the template correlation, the RR clusters and patterns, the atrial state.
% The expected values of the synthetic inputs are those of the Python reference (oset.ecg._detections_12lead;
% indexes +1, floats within 1e-10 of the largest magnitude).
tests = functiontests(localfunctions);
end

function verifyClose(tc, a, e)
tc.verifySize(a, size(e));
scale = max([reshape(abs(e(isfinite(e))), 1, []), 0]);
tc.verifyTrue(all(abs(a - e) <= 1e-10 * scale | (isnan(a) & isnan(e)), 'all'), ...
    sprintf('max difference %g (scale %g)', max(abs(a - e), [], 'all'), scale));
end

function test_constants(tc)
c = detections_12lead_constants();
tc.verifyEqual(c.independent, {'I', 'II', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'});
tc.verifyEqual(c.paced_kinds, {'atrial', 'ventricular', 'av', 'biventricular'});
tc.verifyEqual([c.ms_per_s, c.min_segment_samples, c.notch_pad_factor], [1000, 3, 3]);
tc.verifyFalse(isfield(c, 'corr_lag_ms'));     % the callers' p_corr_lag_ms (ecg-diagnosis RQ-949)
tc.verifyEqual(numel(c.standard_leads), 18);
end

function test_lead_name(tc)
names = {'AVR', 'mlii', 'V4r', 'lead 2', 'D-III', 'v3R', 'foo', 'Lead_1', 'aVf'};
tc.verifyEqual(detections_12lead_lead_name(names), {'aVR', 'II', 'V4R', 'II', 'III', 'V3R', 'foo', 'I', 'aVF'});
tc.verifyEqual(detections_12lead_lead_name("MLIII"), 'III');
tc.verifyEqual(detections_12lead_lead_name(["avl", "V6"]), {'aVL', 'V6'});
% a leading minus (ASCII or Unicode) marks an inverted lead: rejected, never dropped; internal hyphens as before
tc.verifyEqual(detections_12lead_lead_name({'a-VR', 'AVR', ' D-III', '-RESP'}), {'aVR', 'aVR', 'III', '-RESP'});
tc.verifyError(@() detections_12lead_lead_name('-aVR'), 'ecg_lead_name:inverted');
tc.verifyError(@() detections_12lead_lead_name([char(8722) 'aVR']), 'ecg_lead_name:inverted');
tc.verifyError(@() detections_12lead_lead_name({'I', ' -V1'}), 'ecg_lead_name:inverted');
try
    detections_12lead_lead_name('-aVR');
catch err
    tc.verifySubstring(err.message, 'inverted leads are not supported; negate the samples and pass ''aVR''');
end
end

function test_number(tc)
[x, ok] = detections_12lead_number([]); tc.verifyTrue(isnan(x)); tc.verifyFalse(ok);
[x, ok] = detections_12lead_number(NaN); tc.verifyTrue(isnan(x)); tc.verifyFalse(ok);
[x, ok] = detections_12lead_number(int32(7)); tc.verifyEqual(x, 7); tc.verifyTrue(ok);
[x, ok] = detections_12lead_number(true); tc.verifyEqual(x, 1); tc.verifyFalse(ok);   % a logical is no number
[~, ok] = detections_12lead_number(Inf); tc.verifyFalse(ok);
pts = struct('qrs_onset', 12, 'p_onset', []);
[x, ok] = detections_12lead_number(pts, 'qrs_onset'); tc.verifyEqual(x, 12); tc.verifyTrue(ok);
[x, ok] = detections_12lead_number(pts, 'p_onset'); tc.verifyTrue(isnan(x)); tc.verifyFalse(ok);   % absent
[x, ok] = detections_12lead_number(pts, 't_offset'); tc.verifyTrue(isnan(x)); tc.verifyFalse(ok);  % not delineated
tc.verifyError(@() detections_12lead_number([1 2]), 'detections_12lead_number:input');
tc.verifyError(@() detections_12lead_number('a'), 'detections_12lead_number:input');
end

function test_raw_rows(tc)
ecg = reshape(0 : 29, 10, 3).' .^ 1.5;
ecg(2, 4) = NaN; ecg(2, 1) = NaN; ecg(3, 10) = NaN;
r = detections_12lead_raw_rows(ecg, {'II', 'V1'}, {'avr', 'MLII', 'v1'});
e = [36.4828726939094, 36.4828726939094, 41.569219381653056, 46.97621139824412, 52.38320341483518, ...
    58.09475019311125, 64.0, 70.09279563550022, 76.36753236814714, 82.8190799272728; ...
    89.44271909999159, 96.23408959407264, 103.18914671611545, 110.30412503619254, 117.57550765359255, ...
    125.0, 132.5745073534124, 140.29611541307906, 148.1620734196171, 148.1620734196171];
verifyClose(tc, r, e);
tc.verifyEqual(detections_12lead_raw_rows(ecg.', {'II', 'V1'}, {'avr', 'MLII', 'v1'}), r);   % samples x leads
tc.verifySize(detections_12lead_raw_rows(ecg(1, :), {'I'}), [1, 10]);
tc.verifyError(@() detections_12lead_raw_rows(ecg, {'II', 'V1'}), 'detections_12lead_raw_rows:input');
tc.verifyError(@() detections_12lead_raw_rows(ecg, {'II', 'V2'}, {'avr', 'MLII', 'v1'}), ...
    'detections_12lead_raw_rows:input');
tc.verifyError(@() detections_12lead_raw_rows(ecg, {'II'}, {'avr', 'MLII'}), 'detections_12lead_raw_rows:input');
tc.verifySize(detections_12lead_raw_rows(ecg, {}, {'avr', 'MLII', 'v1'}), [0, 10]);
end

function d = small_delineation()
% A 3-lead delineation in the layout of ecg_delineate_12lead (two beats, the second not dominant)
d = struct();
d.leads = {'I', 'II', 'V1'};
d.ecg_filtered = reshape(1 : 300, 3, 100);
d.r_peaks = [20, 60];
d.dominant = [true, false];
d.beat_labels = [1, 2]; d.beat_lags = [0, 1]; d.cluster_corr = [1, 0.9];
d.avg_beat = reshape(1 : 90, 3, 30) - 40;
d.named_points = struct('global_points', struct('qrs_onset', 9, 'qrs_offset', 21), ...
    'own', struct('qrs_onset', 8, 'qrs_offset', 22), ...
    'leads', {{struct('qrs_onset', 10, 'qrs_offset', 20), struct('qrs_onset', [], 'qrs_offset', 20), ...
    struct('qrs_onset', 11)}}, ...
    'beats', struct('qrs_onset', {15, 55}, 'qrs_offset', {25, 66}));
d.info = struct('p_sync', 0.7, 'beat_p_corr', {{0.9, []}});
end

function test_view(tc)
d = small_delineation();
v = detections_12lead_view(d, 500, d.ecg_filtered([2 3 1], :) + 1, {'II', 'V1', 'I'});
tc.verifyEqual(v.fs, 500); tc.verifyEqual(v.leads, {'I', 'II', 'V1'});
tc.verifyEqual(v.raw, d.ecg_filtered + 1);
tc.verifyEqual([v.beats.r_peak], [20, 60]); tc.verifyEqual([v.beats.normal], [true, false]);
tc.verifyEqual(v.beats(2).points, struct('qrs_onset', 55, 'qrs_offset', 66));
tc.verifyEqual(v.avg, d.avg_beat);
tc.verifyEqual(v.avg_points{3}, struct('qrs_onset', 11));
tc.verifyEqual(v.detection_points, struct('qrs_onset', 8, 'qrs_offset', 22));
tc.verifyEqual(v.global_points, struct('qrs_onset', 9, 'qrs_offset', 21));
tc.verifyEqual(v.p_sync, 0.7); tc.verifyEqual(v.beat_p_corr, [0.9, NaN]);
tc.verifyEqual(v.labels, [1, 2]); tc.verifyEqual(v.lags, [0, 1]); tc.verifyEqual(v.cluster_corr, [1, 0.9]);
tc.verifyEqual(v.lead('V1'), d.ecg_filtered(3, :));
tc.verifyEqual(v.ms(250), 500);
tc.verifyError(@() v.lead('V5'), 'detections_12lead_view:lead');
% struct-array lead points (all with the same fields) read like the cell array; no own points: the fused ones
d2 = d;
d2.named_points.leads = [struct('qrs_onset', 10), struct('qrs_onset', 12), struct('qrs_onset', 11)];
d2.named_points = rmfield(d2.named_points, 'own');
d2.info.beat_p_corr = [0.9, NaN];
v2 = detections_12lead_view(d2, 257.3);
tc.verifyEqual(v2.avg_points{2}, struct('qrs_onset', 12));
tc.verifyEqual(v2.detection_points, v2.global_points);
tc.verifyEmpty(v2.raw);
tc.verifyEqual(v2.ms(257.3), 1000);
% a failed delineation: no beats, no average beats
d3 = d; d3.named_points = struct(); d3.info = struct();
v3 = detections_12lead_view(d3, 500);
tc.verifySize(v3.beats, [1, 0]); tc.verifyEmpty(v3.avg); tc.verifyEmpty(v3.avg_points);
tc.verifyTrue(isnan(v3.p_sync)); tc.verifyEmpty(v3.beat_p_corr);
tc.verifyEqual(v3.r_peaks, [20, 60]);
tc.verifyError(@() detections_12lead_view(d, 500, ones(3, 99), {'I', 'II', 'V1'}), 'detections_12lead_view:input');
end

function test_per_lead(tc)
leads = {'I', 'II', 'V1'};
m = containers.Map({'I', 'V1'}, {true, 'x'});
tc.verifyEqual(detections_12lead_per_lead(leads, m), {true, [], 'x'});
tc.verifyEqual(detections_12lead_per_lead(leads, struct('II', 3), default=false), {false, 3, false});
tc.verifyEqual(detections_12lead_per_lead(leads, struct('II', 3, 'V1', int8(2)), as_float=true), [NaN, 3, 2]);
tc.verifyEqual(detections_12lead_per_lead({}, m), cell(1, 0));
end

function varargout = nan_beat(x, varargin)
% A morphology-like function: the <function>:nan error on a NaN sample, the <function>:window error on an empty
% beat, another error on a beat of one sample
if isempty(x), error('nan_beat:window', 'empty beat'); end
if isscalar(x), error('nan_beat:input', 'one sample'); end
if any(isnan(x)), error('nan_beat:nan', 'beat contains NaN'); end
varargout = {sum(x), numel(varargin)};
end

function test_morph(tc)
[a, b] = detections_12lead_morph(@nan_beat, [1 2 3], 'p');
tc.verifyEqual({a, b}, {6, 1});
[a, b] = detections_12lead_morph(@nan_beat, [1 NaN 3]);
tc.verifyEmpty(a); tc.verifyEmpty(b);
tc.verifyEmpty(detections_12lead_morph(@qrs_wave_segments, [1 NaN 3 4 5 6 7 8], 500, 2, 7));
% v5.1.0 (audit 06-01): a missing or too short wave window is "lead not measured", as in Python (WaveWindowError)
[a, b] = detections_12lead_morph(@nan_beat, []);
tc.verifyEmpty(a); tc.verifyEmpty(b);
tc.verifyError(@() detections_12lead_morph(@nan_beat, 5), 'nan_beat:input');   % any other error is raised
end

function x = artifact_x(fs)
% 3 leads of sinusoids (uV): strokes at 23 Hz, mains at 50 and 60 Hz, a lead with strokes from 2 s on
n = floor(4.3 * fs + 1e-9);
t = (0 : n - 1) / fs;
x = [300 * sin(2 * pi * 23 * t) + 50 * sin(2 * pi * 50 * t); 80 * sin(2 * pi * 11 * t) + 200 * sin(2 * pi * 60 * t); ...
    150 * sin(2 * pi * 30 * t + 0.3) .* (t > 2)];
end

function test_artifact_windows(tc)
pacing = struct('examined', true, 'pace_spikes', [101, 601], 'spike_extent', [101, 601; 102, 603]);
cases = {257.3, 'cycle', [50, 60], pacing, [23, 23, 23, 29; 12, 11, 12, 14; 0, 0, 30, 38], [1, 258, 515, 772], ...
    [0.8173914815448348, 3.3891851479377264, 7.965565518195618e-05, 202.92604037695492, 57.3859852563316, ...
    -0.000191008694384407, -314.90320179980006, 12.14608937343207, -98.50033348197736], ...
    [1860.6669211538888; -97.81239059713539; -575.0619520886939]; ...
    257.3, 'excursion', [], [], [46, 46, 46, 59; 120, 120, 119, 156; 0, 0, 60, 77], [1, 258, 515, 772], ...
    [0.0, 0.0, 0.0, 198.34854582822393, 134.1790201546312, -0.0, -345.6839042985333, -98.83224126228103, ...
    -98.71595166970424], [303.65286527196895; 390.1818719041787; 7.4801526417567175]; ...
    500, 'cycle', 50, pacing, [23, 23, 23, 29; 60, 59, 60, 77; 0, 0, 30, 39], [1, 501, 1001, 1501], ...
    [-3.176461057395245, -2.7426923642655865, 6.774038178586517e-05, 289.9057976102652, -98.15287311590065, ...
    0.0001302335898192271, -240.08355736917758, -64.5872291940584, -8.725798767265585], ...
    [1154.2306562729275; -1083.5928830411708; -36.987168635475086]; ...
    100, 'cycle', [50, 60], [], [23, 23, 23, 29; 39, 40, 40, 51; 0, 0, 30, 38], [1, 101, 201, 301], ...
    [0.0, 0.0, 0.0, 297.63441039434315, 168.5509696383924, -0.0, -262.89200401315344, 191.93916932958405, ...
    -149.98496389154855], [120.6619424497112; 107.39512236677895; -44.32803099917628]};
for k = 1 : size(cases, 1)
    [fs, how, mains, pc, counts, starts, xcheck, xsum] = cases{k, :};
    [flags, c, s, xi] = detections_12lead_artifact_windows(artifact_x(fs), fs, pc, 100, 16, how, mains, 30);
    tc.verifyEqual(c, counts); tc.verifyEqual(s, starts); tc.verifyEqual(flags, counts > 16);
    verifyClose(tc, reshape(xi(:, [1, 50, end]), 1, []), xcheck);
    verifyClose(tc, sum(xi, 2), xsum);
end
tc.verifyError(@() detections_12lead_artifact_windows(artifact_x(100), 100, [], 100, 16, 'half', [], 30), ...
    'detections_12lead_artifact_windows:stroke_counts_as');
% a record of a few samples: the notch pads at most the record less one sample
[~, c, s] = detections_12lead_artifact_windows([1, 2, 4; 2, 0, 1], 500, [], 100, 16, 'cycle', [50, 60], 30);
tc.verifyEqual(c, [0; 0]); tc.verifyEqual(s, 1);   % Python: one window
end

function test_mains_notched(tc)
% the mains notch of the artifact strokes, split out of artifact_input (ecg-diagnosis RQ-949, U083): the ECG the
% strokes are counted on without pacing is the notched one; no frequency, or one at or above the Nyquist
% frequency, leaves the ECG as it is
for fs = [100, 257.3, 500]
    x = artifact_x(fs);
    [~, ~, ~, xi] = detections_12lead_artifact_windows(x, fs, [], 100, 16, 'cycle', [50, 60], 30);
    tc.verifyEqual(detections_12lead_mains_notched(x, fs, [50, 60], 30), xi);
    tc.verifyEqual(detections_12lead_mains_notched(x, fs), xi);          % the defaults: 50 and 60 Hz, Q 30
end
x = artifact_x(500);
tc.verifyEqual(detections_12lead_mains_notched(x, 500, [], 30), x);
tc.verifyEqual(detections_12lead_mains_notched(x, 100, [50, 60], 30), detections_12lead_mains_notched(x, 100, [], 30));
% a 50 Hz sine is removed away from the ends (the zero-phase notch rings at the ends)
t = (0 : 4999) / 500;
y = detections_12lead_mains_notched(30 * sin(2 * pi * 50 * t), 500, 50, 30);
tc.verifyLessThan(max(abs(y(1001 : 4000))), 0.01);
end

function test_qrs_leads(tc)
d = small_delineation();
v = detections_12lead_view(d, 500);
u = detections_12lead_qrs_leads(v, 'union');
tc.verifyEqual({u.lead}, {'I'});      % II: QRS onset absent; V1: QRS offset not delineated
tc.verifyEqual([u.onset, u.offset], [8, 22]);
tc.verifyEqual(u.beat, d.avg_beat(1, :));
l = detections_12lead_qrs_leads(v, 'lead');
tc.verifyEqual([l.onset, l.offset], [10, 20]);
d.named_points.own = struct('qrs_onset', 30, 'qrs_offset', 22);   % global window reversed: the lead's own
u = detections_12lead_qrs_leads(detections_12lead_view(d, 500), 'union');
tc.verifyEqual([u.onset, u.offset], [10, 20]);
d.named_points = struct();
tc.verifySize(detections_12lead_qrs_leads(detections_12lead_view(d, 500), 'union'), [1, 0]);
tc.verifyError(@() detections_12lead_qrs_leads(v, 'all'), 'detections_12lead_qrs_leads:qrs_window');
end

function a = p_search_input()
% The working analysis of the local P search: an envelope with two bumps and a QRS mask (MATLAB samples 201-230)
i = 0 : 399;
env = 5 + 40 * exp(-0.5 * ((i - 120) / 8) .^ 2) + 25 * exp(-0.5 * ((i - 300) / 6) .^ 2) + 2 * sin(0.3 * i);
mask = false(1, 400); mask(201 : 230) = true;
a = struct('params', struct('local_p_noise_k', 3.0, 'local_p_mask_guard_s', 0.02, 'abs_th_uv', 20.0, ...
    'local_p_onset_max_s', 0.12, 'local_p_onset_frac', 0.5), ...
    'info', struct('envelope', env, 'noise', 4.0, 'amplitude_envelope', 1.5 * env), 'mask', mask);
end

function test_local_p_search(tc)
a = p_search_input();
fs = 250;
% (lo, hi, k) 1-based and the Python onsets + 1
cases = {51, 201, [], 109; 251, 381, [], 293; 196, 261, [], NaN; 11, 13, [], NaN; 51, 201, 20, NaN; ...
    51.5, 200.5, [], 109; 1, 401, [], 109; 233, 281, [], NaN};
for k = 1 : size(cases, 1)
    tc.verifyEqual(detections_12lead_local_p_search(a, cases{k, 1}, cases{k, 2}, fs, cases{k, 3}), cases{k, 4}, sprintf('case %d', k));
end
b = a; b.params.abs_th_uv = 100;
tc.verifyTrue(isnan(detections_12lead_local_p_search(b, 51, 201, fs)));
b = a; b.info = struct('envelope', a.info.envelope, 'noise', NaN);
tc.verifyTrue(isnan(detections_12lead_local_p_search(b, 51, 201, fs)));
b = a; b.info = struct('envelope', a.info.envelope, 'noise', 4.0);   % no amplitude envelope
tc.verifyEqual(detections_12lead_local_p_search(b, 251, 381, fs, 2.0), 293);
end

function test_corr_at(tc)
tt = 0 : 59;
tpl = sin(2 * pi * tt / 60 .* (1 : 3).') + 0.1 * (0 : 2).';
m = 0 : 499;
res = 0.3 * sin(0.05 * m .* (1 : 3).');
res(:, 204 : 244) = res(:, 204 : 244) + tpl(:, 11 : 51);
a = struct('tpl', tpl, 'tp', [11, 31, 51], 'residual', res);
% (onset 1-based, lag_ms) and the Python correlations
cases = {201, 20, 0.9681749602281021; 204, 20, 0.9681749602281021; 214, 20, 0.9681749602281021; ...
    6, 20, -0.05571450106675095; 471, 20, NaN; 496, 20, NaN; 214, 4, -0.14132203684165526; ...
    204.5, 4, 0.9681749602281021};
for k = 1 : size(cases, 1)
    verifyClose(tc, detections_12lead_corr_at(a, cases{k, 1}, 500, cases{k, 2}), cases{k, 3});
end
% the lag range is the caller's (p_corr_lag_ms; ecg-diagnosis RQ-949): no default
tc.verifyError(@() detections_12lead_corr_at(a, 214, 500), 'MATLAB:minrhs');
tc.verifyTrue(isnan(detections_12lead_corr_at(struct('tpl', []), 10, 500, 20)));
end

function test_rr_clusters_and_patterns(tc)
cl = detections_12lead_rr_clusters([800, 810, 500, 505, 795, 1200, 1290], 80);
tc.verifyEqual(cl, {[500, 505], [795, 800, 810], 1200, 1290});
tc.verifyEqual(detections_12lead_rr_clusters([], 80), cell(1, 0));
tc.verifyEqual(detections_12lead_rr_clusters([700; NaN; 300], 80), {300, [700, NaN]});
rr = {repmat([500, 900], 1, 8), repmat([800, 800, 500], 1, 6), [800, 790, 805, 500, 810, 795, 800, 805, 790, 500], ...
    repmat([500, 900], 1, 2), repmat([500, 900, 1400], 1, 6), [500, 900, 500, 900, 900, 500, 900, 500]};
expected = [true, true; true, true; false, false; false, false; false, true; false, false];   % Python
for k = 1 : numel(rr)
    tc.verifyEqual([detections_12lead_rr_patterned(rr{k}, 80, 2, 6, 0.2, 0.75), ...
        detections_12lead_rr_patterned(rr{k}(:), 80, 3, 6, 0.1, 0.75)], expected(k, :), sprintf('case %d', k));
end
end

function test_atrial_state(tc)
tc.verifyEmpty(detections_12lead_atrial_state([]));
tc.verifyEmpty(detections_12lead_atrial_state(struct('examined', false)));
an = struct('rows', [1 2], 'residual', ones(2, 5), 'mask', false(1, 5), 'info', struct('noise', 1), ...
    'template', ones(2, 3), 'template_points', [1, 2, 3]);
atrial = struct('examined', true, 'analysis', an, 'params', struct('k', 1), 'atrial_activity', 'sinus', ...
    'evidence', struct('locked', true), 'march', struct('grid', []), ...
    'events', struct('onset', [10, 40], 'corr', [0.9, 0.5], 'from_beat', [true, false]), ...
    'beat_p', struct('beat', [1, 2], 'onset', [9.5, 38.4], 'peak', [12.5, 41]));
a = detections_12lead_atrial_state(atrial);
tc.verifyEqual(a.merged, [10, 0.9, 1; 40, 0.5, 0]);
tc.verifyEqual(a.core_p, [1, 10, 13; 2, 38, 41]);
tc.verifyEqual(a.tpl, an.template); tc.verifyEqual(a.tp, an.template_points);
tc.verifyEqual(a.activity, 'sinus'); tc.verifyEqual(a.rows, [1 2]);
none = atrial; none.events = struct('onset', [], 'corr', [], 'from_beat', []);
none.beat_p = struct('beat', [], 'onset', [], 'peak', []);
a = detections_12lead_atrial_state(none);
tc.verifySize(a.merged, [0, 3]); tc.verifySize(a.core_p, [0, 3]);
end
