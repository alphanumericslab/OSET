function tests = test_ecg_delineate_12lead
% test_ecg_delineate_12lead - The 12-lead delineation chain (ecg_delineate_12lead),
%   the per-beat median (ecg_delineate_per_beat_median) and the Bayesian fusion of
%   the delineators (ecg_delineate_fusion_bayes, ecg_delineate_fusion_bayes_fit):
%   output layout, the points of the sample record ecg_0006 (the Python reference,
%   made 1-based), the fallback and the errors, input layouts, failed fusion
%   components, the outlier gate, pace spikes and the fit.
%
% Revision History:
%   2026: First version (MATLAB port of the step-2 functions of the ecg-diagnosis project)
%   2026: The fusion on the generic fusion_blue and its argument checks; every method in the fit's weights
%       (migration step 4a)
%   2026: paced_spike_extra_ms (ecg-diagnosis RQ-949)
%   2026: The average beat's window after the R peak capped by the RR, avg_post_rr_margin_ms (ecg-diagnosis
%       RQ-949 U107); its floor at qrs_peak_search_ms (U107 review)
%   2026: The tests of the default fusion are skipped when wavedet (third_party/wavedet) is not on
%       the path
%   2026: The fusion without wavedet: the default raises OSET:missingDependency; wavedet='exclude' warns,
%       matches the Python points and gives the same result with and without the package
%   2026 (v5.1.0): an invalid bayes_gate_ms is ecg_delineate_12lead:param (it was fusion_blue:gate)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));     % the repository root
d = load(fullfile(root, 'datasets', 'sample-data', 'ecg_0006.mat'), 'data');
tc.TestData.x = double(d.data);                                                 % uV (1000 per mV)
tc.TestData.fs = 500;
tc.TestData.leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
tc.TestData.root = root;
end

function [x, fs] = synthetic(fs)
% A 12-lead ECG of Gaussian waves (P, Q, R, S, T) with noise and baseline wander (uV).
n = floor(10 * fs + 1e-9);
t = (0 : n - 1) / fs;
r = round((0.5 : 0.86 : 9.6) * fs);
waves = [-0.17 0.022 120; -0.02 0.008 -80; 0 0.010 1200; 0.03 0.012 -250; 0.28 0.045 300];
beat = zeros(1, n);
for k = r
    for w = 1 : size(waves, 1)
        beat = beat + waves(w, 3) * exp(-0.5 * ((t - k / fs - waves(w, 1)) / waves(w, 2)) .^ 2);
    end
end
gains = [1.0 0.8 -0.2 -0.9 0.6 0.3 -0.5 0.2 0.7 1.1 1.0 0.8];
s = RandStream('mt19937ar', 'Seed', 11);
x = gains(:) * beat + 10 * randn(s, 12, n) + 100 * sin(2 * pi * 0.25 * t);
end

% ------------------------------------------------------------------------------------------------- the chain
function test_default_fusion_ecg_0006(tc)
tc.assumeTrue(wavedet_available(), 'wavedet (third_party/wavedet, the default fusion) is not on the path');
d = tc.TestData;
o = ecg_delineate_12lead(d.x, d.fs, d.leads);
tc.verifyEqual(fieldnames(o)', {'leads', 'r_peaks', 'beat_labels', 'dominant', 'beat_lags', 'cluster_corr', ...
    'incomplete_beats', 'template_corr', 'avg_beat', 'avg_center', 'avg_beats_used', 'global_points', 'own_points', ...
    'global_points_multilead', 'global_points_extremes', 'lead_points', 'beat_points', 'named_points', ...
    'ecg_filtered', 'info'});
tc.verifyEqual(o.leads, d.leads);
tc.verifyEqual(o.info.method, 'bayes');
tc.verifyEmpty(o.info.fallback);
% The global points of the Python reference (tests/reference/python_data/ecg_delineate_12lead/ecg_0006), 1-based.
g = o.global_points;
tc.verifyEqual([g.Pon g.P g.Poff g.QRSon g.R g.QRSoff g.Ton g.T g.Toff], [160 188 212 227 251 274 345 383 430]);
tc.verifyEqual(g.R, o.avg_center);
tc.verifyEqual(numel(o.r_peaks), 11);
tc.verifyEqual(o.dominant, o.beat_labels == 1);
tc.verifyEqual(size(o.avg_beat, 1), 12);
tc.verifySize(o.lead_points.Toff, [1 12]);
tc.verifySize(o.beat_points.QRSon, [1 11]);
tc.verifyEqual(fieldnames(o.lead_points)', {'Pon', 'P', 'Poff', 'QRSon', 'R', 'QRSoff', 'Ton', 'T', 'Toff', ...
    'Uon', 'U', 'Uoff'});
tc.verifyEqual(o.beat_points.R, o.r_peaks);
% The fused weights of every point add up to one; the own points are those before the fusion.
f = o.info.fusion;
tc.verifyEqual(f.reference, '12sl');
tc.verifyEmpty(fieldnames(f.failed));
tc.verifyEmpty(f.gated_out);
tc.verifyFalse(o.info.calibration_fs_mismatch);
pts = fieldnames(f.weights);
tc.verifyEqual(sort(pts)', sort({'p_onset', 'p_offset', 'qrs_onset', 'qrs_offset', 't_offset'}));
for i = 1 : numel(pts)
    w = struct2cell(f.weights.(pts{i}));
    tc.verifyEqual(sum([w{:}]), 1, 'AbsTol', 1e-12);
end
tc.verifyTrue(isfield(f.weights.p_onset, 'third_C_pon_none'));      % 'third:C_pon_none' as a field name
own = o.own_points;
tc.verifyEqual([own.Pon own.QRSon own.Toff], [156 226 428]);         % the per-beat median points
% Named points: a point struct per lead and per beat, [] for an absent wave.
tc.verifyEqual(o.named_points.global_points.t_offset, 430);
tc.verifyClass(o.named_points.leads, 'cell');
tc.verifyNumElements(o.named_points.beats, 11);
tc.verifyEqual(o.info.clusters(1).n, sum(o.dominant));
tc.verifyEqual(o.info.per_beat_failed.n, 0);
tc.verifyEqual(o.info.params.fiducial_source, 'bayes');
end

function test_per_beat_median_source_and_function(tc)
d = tc.TestData;
o = ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source='per_beat_median');
tc.verifyEqual(o.info.method, 'per_beat_median');
tc.verifyEmpty(o.info.fusion);
g = o.global_points;
tc.verifyEqual([g.Pon g.P g.Poff g.QRSon g.QRSoff g.Ton g.T g.Toff], [156 188 209 226 273 345 383 428]);
tc.verifyEqual(o.own_points, o.global_points);
% The same points from ecg_delineate_per_beat_median on the chain's average beat and dominant beats.
pos = o.r_peaks(o.dominant) + o.beat_lags(o.dominant);
sv = [1 2 7 8 9 10 11 12];
dl = ecg_delineate_per_beat_median(o.avg_beat, d.fs, o.avg_center, o.ecg_filtered, pos, [], ...
    rr_ms=o.info.rr_ms, sv_leads=sv, next_ms=o.info.rr_next_ms);
tc.verifyEqual(dl.global_points, o.named_points.global_points);
tc.verifyEqual(dl.n_beats, numel(o.avg_beats_used));    % the beats whose window lies in the record
tc.verifyEqual(fieldnames(dl)', {'global_points', 'global_extremes', 'leads', 'curves', 'n_beats', ...
    'per_beat_points'});
% Column positions and a given delineation give the same result.
avg = ecg_delineate_avg_beat(o.avg_beat, d.fs, o.avg_center, [], rr_ms=o.info.rr_ms, sv_leads=sv, ...
    next_ms=o.info.rr_next_ms);
dl2 = ecg_delineate_per_beat_median(o.avg_beat, d.fs, o.avg_center, o.ecg_filtered, pos(:), [], ...
    rr_ms=o.info.rr_ms, sv_leads=sv, next_ms=o.info.rr_next_ms, avg_delineation=avg);
tc.verifyEqual(dl2, dl);
% No beat inside the record: the average beat's own points, no beat delineated.
dl3 = ecg_delineate_per_beat_median(o.avg_beat, d.fs, o.avg_center, o.ecg_filtered, [1 2], [], ...
    avg_delineation=avg);
tc.verifyEqual(dl3.n_beats, 0);
tc.verifyEqual(dl3.global_points, avg.global_points);
end

function test_fallback_and_param_errors(tc)
d = tc.TestData;
% A changed calibrated param: the default fusion falls back to the per-beat median.
o = ecg_delineate_12lead(d.x, d.fs, d.leads, avg_kind='mean');
tc.verifyEqual(o.info.method, 'per_beat_median');
tc.verifyEqual(o.info.fallback, {'avg_kind'});
tc.verifyEmpty(o.info.fusion);
% An explicit 'bayes' with that param raises.
tc.verifyError(@() ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source='bayes', avg_kind='mean'), ...
    'ecg_delineate_12lead:param');
tc.verifyError(@() ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source='nope'), 'ecg_delineate_12lead:param');
tc.verifyError(@() ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source='average', global_points='x'), ...
    'ecg_delineate_12lead:param');
tc.verifyError(@() ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source='average', t_end_global='x'), ...
    'ecg_delineate_12lead:param');
tc.verifyError(@() ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source='average', baseline_method='x'), ...
    'ecg_delineate_12lead:param');
tc.verifyError(@() ecg_delineate_12lead(d.x, d.fs, d.leads, bayes_reference='x'), ...
    'ecg_delineate_fusion_bayes:reference');
end

function test_input_layouts_and_lead_names(tc)
d = tc.TestData;
x = d.x(:, 1 : 2500);
a = ecg_delineate_12lead(x, d.fs, d.leads, fiducial_source='average');
% samples x leads is transposed; lead names are normalized
names = {'i', 'II', 'lead3', 'AVR', 'avl', 'AVF', 'v1', 'V2', 'V3', 'V4', 'V5', 'V6'};
b = ecg_delineate_12lead(x.', d.fs, string(names), fiducial_source='average');
tc.verifyEqual(b.leads, d.leads);
tc.verifyEqual(b.global_points, a.global_points);
tc.verifyEqual(b.r_peaks, a.r_peaks);
% An all-NaN lead and a flat lead are left out; isolated NaN samples are interpolated.
y = x; y(4, :) = NaN; y(8, :) = 5; y(6, 100 : 140) = NaN;
c = ecg_delineate_12lead(y, d.fs, d.leads, fiducial_source='average');
tc.verifyEqual(c.info.dropped_leads, {'aVR', 'V2'});
tc.verifyEqual(numel(c.leads), 10);
tc.verifySize(c.avg_beat, [10, size(c.avg_beat, 2)]);
tc.verifyTrue(all(isfinite(c.ecg_filtered(:))));
% Input errors
tc.verifyError(@() ecg_delineate_12lead(x(1 : 3, :), d.fs, d.leads), 'ecg_delineate_12lead:input');
tc.verifyError(@() ecg_delineate_12lead(x(1 : 2, :), d.fs, {'II', 'MLII'}), 'ecg_delineate_12lead:input');
% A leading minus (ASCII or Unicode) marks an inverted lead: rejected; an internal hyphen is punctuation
signed = d.leads; signed{4} = '-aVR';
tc.verifyError(@() ecg_delineate_12lead(x, d.fs, signed, fiducial_source='average'), 'ecg_lead_name:inverted');
signed{4} = [char(8722) 'aVR'];
tc.verifyError(@() ecg_delineate_12lead(x, d.fs, signed, fiducial_source='average'), 'ecg_lead_name:inverted');
signed{4} = 'a-VR';
tc.verifyEqual(ecg_delineate_12lead(x, d.fs, signed, fiducial_source='average').leads, d.leads);
tc.verifyError(@() ecg_delineate_12lead(NaN(2, 100), d.fs, {'I', 'II'}), 'ecg_delineate_12lead:input');
% One lead, either orientation
e1 = ecg_delineate_12lead(x(2, :), d.fs, {'II'}, fiducial_source='average');
e2 = ecg_delineate_12lead(x(2, :).', d.fs, {'II'}, fiducial_source='average');
tc.verifyEqual(e2.global_points, e1.global_points);
tc.verifyEqual(e1.info.sv_leads, {'II'});
end

function test_one_lead_fusion_component_fails(tc)
tc.assumeTrue(wavedet_available(), 'wavedet (third_party/wavedet, the default fusion) is not on the path');
d = tc.TestData;
% With one lead the 'std' curves of a third method cannot be built: that component fails and the fusion weights
% the methods left.
o = ecg_delineate_12lead(d.x(2, :), d.fs, {'II'});
tc.verifyEqual(o.info.method, 'bayes');
tc.verifyEqual(fieldnames(o.info.fusion.failed), {'third_C_std8'});
tc.verifyTrue(contains(o.info.fusion.failed.third_C_std8, 'needs at least two curve leads'));
tc.verifyFalse(isfield(o.info.fusion.weights.t_offset, 'third_C_std8'));
tc.verifyTrue(isfinite(o.global_points.Toff));
end

function test_gate_leaves_wave_out(tc)
tc.assumeTrue(wavedet_available(), 'wavedet (third_party/wavedet, the default fusion) is not on the path');
d = tc.TestData;
% A calibration with four methods at the T end, biased far apart: the outlier gate leaves out every method, so
% the T end is not delineated and neither is the T wave.
root = d.root;
cal = jsondecode(fileread(fullfile(root, 'python', 'src', 'oset', 'data', 'ecg_delineate_fusion_bayes_12sl.json')));
c = cal.references.x12sl.points.t_offset;
c.methods = {'ours'; 'wavedet'; 'third:C_std8'; 'third:C_pon_none'};
c.bias_ms = struct('ours', 100, 'wavedet', 50, 'third_C_std8', -50, 'third_C_pon_none', -100);
c.cov_ms2 = 50 * eye(4) + 10;
cal.references.x12sl.points.t_offset = c;
o = ecg_delineate_12lead(d.x, d.fs, d.leads, bayes_calibration=cal);
tc.verifyEqual(o.info.fusion.gated_out, {'t_offset'});
tc.verifyFalse(any(isfield(o.named_points.global_points, {'t_onset', 't_peak', 't_offset'})));
tc.verifyTrue(isnan(o.global_points.Toff) && isnan(o.global_points.T) && isnan(o.global_points.Ton));
tc.verifyEqual([o.global_points.Pon o.global_points.QRSon o.global_points.QRSoff], [160 227 274]);
end

function test_fs_mismatch_warns(tc)
tc.assumeTrue(wavedet_available(), 'wavedet (third_party/wavedet, the default fusion) is not on the path');
[x, fs] = synthetic(257.3);
L = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
o = tc.verifyWarning(@() ecg_delineate_12lead(x, fs, L), 'ecg_delineate_12lead:calibration_fs');
tc.verifyTrue(o.info.calibration_fs_mismatch);
tc.verifyEqual(numel(o.r_peaks), 11);
% R peaks at the synthetic beats (0.5 s + k 0.86 s), within a sample
tc.verifyLessThanOrEqual(max(abs(o.r_peaks - (round((0.5 : 0.86 : 9.6) * fs) + 1))), 1);
g = o.global_points;
tc.verifyTrue(g.Pon < g.P && g.P < g.Poff && g.Poff < g.QRSon && g.QRSon < g.R && g.R < g.QRSoff && ...
    g.QRSoff < g.T && g.T < g.Toff);
end

function test_pace_spikes(tc)
d = tc.TestData;
a = ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source='average');
% One-sample spikes 40 ms before every R peak, alternating polarity over the leads.
x = d.x;
s = a.r_peaks - round(40 * d.fs / 1000);
x(:, s) = x(:, s) + 3000 * (2 * mod((1 : 12)', 2) - 1);
o = ecg_delineate_12lead(x, d.fs, d.leads, fiducial_source='per_beat_median');
tc.verifyEqual(numel(o.info.pace_spikes), numel(s));
tc.verifyLessThanOrEqual(max(abs(o.info.pace_spikes - s)), 1);
tc.verifyTrue(startsWith(o.info.filters, sprintf('%d pace spike(s) removed', numel(s))));
tc.verifyEqual(fieldnames(o.info.paced_onsets)', {'beats', 'avg_spike_ms'});
% Every QRS onset of a beat lies at or after its spike's last sample.
on = o.beat_points.QRSon;
tc.verifyTrue(all(on(isfinite(on)) >= o.info.pace_spike_ends(isfinite(on))));
% Without the clamp, the paced onsets are not moved.
n = ecg_delineate_12lead(x, d.fs, d.leads, fiducial_source='per_beat_median', paced_onset_at_spike=false);
tc.verifyEmpty(n.info.paced_onsets);
end

function test_paced_spike_extra_ms(tc)
% ecg-diagnosis RQ-949: paced_spike_extra_ms (the former constant PACED_EXTRA_S), the search window of the pace
% spike of the average beat beyond 2 x paced_onset_max_ms before each R peak. Spikes 40 ms before the R peaks lie
% in the default window (80 + 100 ms) and not in one of 80 - 50 = 30 ms; the beats' own onsets are clamped either
% way. The default gives the same result
SPIKE_BEFORE_R_MS = 40;       % ms
d = tc.TestData;
a = ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source='average');
x = d.x;
s = a.r_peaks - round(SPIKE_BEFORE_R_MS * d.fs / 1000);
x(:, s) = x(:, s) + 3000 * (2 * mod((1 : 12)', 2) - 1);
o = ecg_delineate_12lead(x, d.fs, d.leads, fiducial_source='per_beat_median');
tc.verifyEqual(o.info.params.paced_spike_extra_ms, 100);
tc.verifyEqual(ecg_delineate_12lead(x, d.fs, d.leads, fiducial_source='per_beat_median', paced_spike_extra_ms=100), o);
n = ecg_delineate_12lead(x, d.fs, d.leads, fiducial_source='per_beat_median', paced_spike_extra_ms=-50);
tc.verifyEqual(n.info.params.paced_spike_extra_ms, -50);
tc.verifyEqual(n.info.paced_onsets.beats, o.info.paced_onsets.beats);
tc.verifyTrue(isfinite(o.info.paced_onsets.avg_spike_ms));
tc.verifyTrue(isnan(n.info.paced_onsets.avg_spike_ms));
end

function x = noiseless_synthetic(fs, r_s, len_s)
% A 12-lead ECG of the synthetic beat (Gaussian waves) with R peaks at r_s (s), len_s long, without noise (uV).
n = floor(len_s * fs + 1e-9);
t = (0 : n - 1) / fs;
waves = [-0.17 0.022 120; -0.02 0.008 -80; 0 0.010 1200; 0.03 0.012 -250; 0.28 0.045 300];
beat = zeros(1, n);
for k = r_s
    for w = 1 : size(waves, 1)
        beat = beat + waves(w, 3) * exp(-0.5 * ((t - k - waves(w, 1)) / waves(w, 2)) .^ 2);
    end
end
gains = [1.0 0.8 -0.2 -0.9 0.6 0.3 -0.5 0.2 0.7 1.1 1.0 0.8];
x = gains(:) * beat;
end

function test_fast_rhythm_window_ends_before_the_next_qrs(tc)
% ecg-diagnosis RQ-949 U107: at 130 bpm the window after the R peak of the default (700 ms) reaches past the next
% QRS onset; capped by the RR (avg_post_rr_margin_ms, default 60 ms) it ends before it, at RR - 60 ms.
QRS_BEFORE_R_S = 0.04;       % s: the Q wave's center (20 ms) plus two of its widths: the QRS onset before the R peak
R_UV = 1200;                 % uV: the R wave of the synthetic beat (lead I)
d = tc.TestData;
fs = 500.0;                  % Hz
rr_s = 0.46;                 % s: about 130 bpm, where a 700 ms window holds the next beat
len_s = 8.0;                 % s: length of the record
x = noiseless_synthetic(fs, 0.5 : rr_s : len_s - 0.4, len_s);
w = warning('off', 'all');
cleanup = onCleanup(@() warning(w));
old = ecg_delineate_12lead(x, fs, d.leads, fiducial_source='per_beat_median', avg_post_rr_margin_ms=[]);
new = ecg_delineate_12lead(x, fs, d.leads, fiducial_source='per_beat_median');
clear cleanup
tc.verifyEqual(new.info.params.avg_post_rr_margin_ms, 60);
tc.verifyEmpty(old.info.params.avg_post_rr_margin_ms);
rr = rr_s * fs;                                   % samples
next_onset = rr - QRS_BEFORE_R_S * fs;            % samples after the R peak: the next beat's QRS onset
post_old = size(old.avg_beat, 2) - old.avg_center;
post_new = size(new.avg_beat, 2) - new.avg_center;
% Before: 700 ms after the R peak, past the next R peak, whose QRS is in the average beat.
tc.verifyGreaterThan(post_old, rr);
tc.verifyGreaterThan(max(abs(old.avg_beat(1, old.avg_center + floor(next_onset) : end))), R_UV / 2);
% Now: the RR that follows the beats minus the margin, before the next QRS onset.
tc.verifyEqual(post_new, round((new.info.rr_next_ms - new.info.params.avg_post_rr_margin_ms) * fs / 1000));
tc.verifyLessThan(post_new, next_onset);
end

function test_window_floor_is_the_r_peak_search_half_width(tc)
% A margin at or above the RR would leave no window after the R peak: it is then the average-beat delineator's
% R-peak search half-width (qrs_peak_search_ms, 60 ms by default: 30 samples at 500 Hz), so the average beat still
% holds the QRS.
SHORT_MARGIN_MS = 460.0;     % ms: a margin equal to the fast record's RR (the window after the R peak would be 0)
LONG_MARGIN_MS = 600.0;      % ms: a margin above it (negative window)
QRS_PEAK_SEARCH_MS = 60.0;   % ms: the default qrs_peak_search_ms of ecg_delineate_avg_beat
d = tc.TestData;
fs = 500.0;                  % Hz
rr_s = 0.46;                 % s: about 130 bpm
len_s = 8.0;                 % s
x = noiseless_synthetic(fs, 0.5 : rr_s : len_s - 0.4, len_s);
floor_samples = round(QRS_PEAK_SEARCH_MS * fs / 1000);
tc.verifyEqual(floor_samples, 30);
w = warning('off', 'all');
cleanup = onCleanup(@() warning(w));
for margin = [SHORT_MARGIN_MS, LONG_MARGIN_MS]
    o = ecg_delineate_12lead(x, fs, d.leads, fiducial_source='per_beat_median', avg_post_rr_margin_ms=margin);
    tc.verifyEqual(size(o.avg_beat, 2) - o.avg_center, floor_samples);
end
% The floor follows the delineator's parameter.
wide = 2 * QRS_PEAK_SEARCH_MS;                    % ms
o = ecg_delineate_12lead(x, fs, d.leads, fiducial_source='per_beat_median', avg_post_rr_margin_ms=LONG_MARGIN_MS, ...
    delineator_params=struct('qrs_peak_search_ms', wide));
tc.verifyEqual(size(o.avg_beat, 2) - o.avg_center, round(wide * fs / 1000));
clear cleanup
end

function test_single_beat_window_is_not_capped(tc)
% With one beat there is no RR (rr_next_ms NaN): the window after the R peak is avg_post_ms.
d = tc.TestData;
fs = 500.0;                  % Hz
x = noiseless_synthetic(fs, 0.8, 2.0);           % one beat, R peak at 0.8 s, in 2 s: the full window fits
w = warning('off', 'all');
cleanup = onCleanup(@() warning(w));
o = ecg_delineate_12lead(x, fs, d.leads, fiducial_source='per_beat_median');
clear cleanup
tc.verifyNumElements(o.r_peaks, 1);
tc.verifyTrue(isnan(o.info.rr_next_ms));
tc.verifyFalse(o.info.partial_window);
tc.verifyEqual(size(o.avg_beat, 2) - o.avg_center, round(o.info.params.avg_post_ms * fs / 1000));
end

% ------------------------------------------------------------------------------------------------- the fusion
function test_fusion_bayes_estimates(tc)
est = struct('ours', struct('p_onset', -180, 'p_offset', -90, 'qrs_onset', -40, 'qrs_offset', 52, ...
    't_offset', 360), 'wavedet', struct('p_onset', [], 'qrs_onset', NaN, 't_offset', 365));
[f, w] = ecg_delineate_fusion_bayes(est);
tc.verifyEqual(fieldnames(f)', {'p_onset', 'p_offset', 'qrs_onset', 'qrs_offset', 't_offset'});
% one method: its bias-corrected value (the 12SL bias of ours at the P onset is -4 ms)
tc.verifyEqual(f.p_onset, -176, 'AbsTol', 1e-12);
tc.verifyEqual(w.p_onset, struct('ours', 1));
tc.verifyEqual(sum(cell2mat(struct2cell(w.t_offset))), 1, 'AbsTol', 1e-12);
tc.verifyGreaterThan(f.t_offset, 360);
% A point no method gives: NaN, no weights.
[f0, w0] = ecg_delineate_fusion_bayes(struct());
tc.verifyTrue(all(isnan(cell2mat(struct2cell(f0)))));
tc.verifyEmpty(fieldnames(w0.t_offset));
% The outlier gate: three methods 100 ms apart, gate 10 ms: only the median is left.
e3 = struct('ours', struct('t_offset', 300), 'wavedet', struct('t_offset', 400), ...
    'third_C_std8', struct('t_offset', 500));
[f3, w3] = ecg_delineate_fusion_bayes(e3, gate_ms=10);
tc.verifyEqual(fieldnames(w3.t_offset), {'wavedet'});
tc.verifyEqual(f3.t_offset, 402, 'AbsTol', 1e-12);              % 400 - bias (-2 ms)
[~, w4] = ecg_delineate_fusion_bayes(e3, gate_ms=[]);            % no gate: all three
tc.verifyNumElements(fieldnames(w4.t_offset), 3);
% With a gate over two methods 100 ms apart, every method is gated out: NaN.
e2 = struct('ours', struct('t_offset', 300), 'wavedet', struct('t_offset', 400));
f2 = ecg_delineate_fusion_bayes(e2, gate_ms=10, gate_min_methods=2);
tc.verifyTrue(isnan(f2.t_offset));
% The cardiologists' calibration has its own third methods.
[~, wc] = ecg_delineate_fusion_bayes(struct('third_A_mean', struct('t_offset', 300)), reference='cardiologists');
tc.verifyEqual(wc.t_offset, struct('third_A_mean', 1));
% Errors
tc.verifyError(@() ecg_delineate_fusion_bayes(est, reference='nope'), 'ecg_delineate_fusion_bayes:reference');
tc.verifyError(@() ecg_delineate_fusion_bayes(est, calibration=struct('references', struct())), ...
    'ecg_delineate_fusion_bayes:calibration');
tc.verifyError(@() ecg_delineate_fusion_bayes(est, calibration=struct('references', struct(), ...
    'schema_version', 1, 'fs_hz', 0)), 'ecg_delineate_fusion_bayes:calibration');
end

function test_zero_variance_method_is_left_out(tc)
% A custom calibration with a zero variance: that method has no finite inverse-variance weight and is left out by
% both the method selection and the weights (it raised an error when only the weights dropped it).
pt = struct('methods', {{'a'; 'b'; 'c'}}, 'bias_ms', struct('a', 0, 'b', 0, 'c', 0), 'cov_ms2', diag([25 25 0]));
cal = struct('schema_version', 1, 'fs_hz', 500, 'references', struct('mine', struct('points', ...
    struct('t_offset', pt))));
est = struct('a', struct('t_offset', 100), 'b', struct('t_offset', 100), 'c', struct('t_offset', 100));
[f, w] = ecg_delineate_fusion_bayes(est, reference='mine', calibration=cal);
tc.verifyEqual(f.t_offset, 100, 'AbsTol', 1e-12);
tc.verifyEqual(sort(fieldnames(w.t_offset))', {'a', 'b'});
end

function test_fusion_bayes_fit(tc)
s = RandStream('mt19937ar', 'Seed', 3);
n = 200;
common = 6 * randn(s, 1, n);
e = struct('a', 2 + common + 3 * randn(s, 1, n), 'b', -4 + 0.5 * common + 5 * randn(s, 1, n), ...
    'c', 1 + 8 * randn(s, 1, n));
e.b(1 : 7 : end) = NaN;                 % records without the point
e.c(2) = 200;                           % an outlier, trimmed from the covariance
cal = ecg_delineate_fusion_bayes_fit(e, {'a', 'b', 'c'});
tc.verifyEqual(cal.mode, 'covariance');
tc.verifyEqual(cal.n_records.b, n - numel(1 : 7 : n));
tc.verifyEqual(cal.n_all_methods, n - numel(1 : 7 : n));
tc.verifyLessThan(cal.n_covariance, cal.n_all_methods);
tc.verifyEqual(cal.n_needed_for_covariance, 60);
tc.verifyEqual(cal.bias_ms.a, round(median(e.a), 3), 'AbsTol', 1e-12);
tc.verifySize(cal.cov_ms2, [3 3]);
tc.verifyEqual(cal.cov_ms2, cal.cov_ms2.');
tc.verifyEqual(diag(cal.corr)', [1 1 1]);
w = cell2mat(struct2cell(cal.weights));
tc.verifyEqual(sum(w), 1, 'AbsTol', 1e-3);
tc.verifyGreaterThanOrEqual(w, 0);
% Few records: the robust variances alone, every SD at least the floor.
f = structfun(@(v) v(1 : 30), e, 'UniformOutput', false);
u = ecg_delineate_fusion_bayes_fit(f, {'a', 'b', 'c'});
tc.verifyEqual(u.mode, 'univariate');
tc.verifyEqual(u.cov_ms2, diag(diag(u.cov_ms2)));
% A fitted calibration drives the fusion.
q = ecg_delineate_fusion_bayes_fit(struct('a', [1 2 3 1 2 3], 'b', [0 0 0 0 0 0]), {'a', 'b'}, sd_floor_ms=1);
tc.verifyEqual(q.sd_ms.b, 1);
tc.verifyEqual(q.bias_ms.a, 2);
tc.verifyError(@() ecg_delineate_fusion_bayes_fit(struct('a', [1 2], 'b', 1), {'a', 'b'}), ...
    'ecg_delineate_fusion_bayes_fit:errors');
end

function test_fusion_bayes_runs_on_the_generic_fusion(tc)
% Every point of the shipped calibrations reads as a valid calibration of the generic schema, and the wrapper's
% fused value and weights are those of fusion_blue on the columns of the point's methods.
root = tc.TestData.root;
for ref = {'12sl', 'cardiologists'}
    cal = jsondecode(fileread(fullfile(root, 'python', 'src', 'oset', 'data', ...
        ['ecg_delineate_fusion_bayes_' ref{1} '.json'])));
    r = cal.references.(matlab.lang.makeValidName(ref{1}));
    pts = fieldnames(r.points);
    for i = 1 : numel(pts)
        c = r.points.(pts{i});
        methods = cellstr(c.methods).';
        f = cellfun(@matlab.lang.makeValidName, methods, 'UniformOutput', false);
        pc = struct('schema_version', 1, 'quantity', pts{i}, 'units', 'ms', 'reference', ref{1}, ...
            'method_names', {methods}, 'bias', cellfun(@(k) c.bias_ms.(k), f), ...
            'sd', cellfun(@(k) c.sd_ms.(k), f), 'cov', c.cov_ms2, 'mode', c.mode, ...
            'n_records', cellfun(@(k) c.n_records.(k), f), 'n_covariance', c.n_covariance, ...
            'n_needed', c.n_needed_for_covariance, 'trim_sd', 3, 'sd_floor', 2 / sqrt(6), ...
            'provenance', struct('dataset', [], 'split', [], 'oset_commit', []));
        pc = fusion_blue_load(pc);
        x = -40 + 2 * (0 : numel(methods) - 1);      % ms
        [est, w] = fusion_blue(x, pc, gate=40);
        e = struct();
        for j = 1 : numel(f)
            e.(f{j}) = struct(pts{i}, x(j));
        end
        [fu, wu] = ecg_delineate_fusion_bayes(e, reference=ref{1});
        tc.verifyEqual(fu.(pts{i}), est);
        tc.verifyEqual(cell2mat(struct2cell(wu.(pts{i}))).', w);
    end
end
end

function test_fusion_bayes_argument_checks(tc)
% The gate is [] or finite and > 0, gate_min_methods an integer >= 1 (also through ecg_delineate_12lead), and a
% point's cov must be symmetric.
tc.verifyError(@() ecg_delineate_fusion_bayes(struct(), gate_ms=0), 'fusion_blue:gate');
tc.verifyError(@() ecg_delineate_fusion_bayes(struct(), gate_ms=NaN), 'fusion_blue:gate');
tc.verifyError(@() ecg_delineate_fusion_bayes(struct(), gate_min_methods=0), 'fusion_blue:gate_min_methods');
pt = struct('methods', {{'a'; 'b'}}, 'bias_ms', struct('a', 0, 'b', 0), 'cov_ms2', [1 2; 1 1]);
cal = struct('schema_version', 1, 'fs_hz', 500, 'references', struct('mine', struct('points', ...
    struct('t_offset', pt))));
tc.verifyError(@() ecg_delineate_fusion_bayes(struct(), reference='mine', calibration=cal), ...
    'fusion_blue:calibration');
d = tc.TestData;
% the gate is checked by ecg_delineate_12lead under its own name, before any method runs (v5.1.0; it was
% fusion_blue:gate, after the methods ran)
tc.verifyError(@() ecg_delineate_12lead(d.x, d.fs, d.leads, bayes_gate_ms=-1), 'ecg_delineate_12lead:param');
end

function test_fit_weights_have_every_method(tc)
% a method without training errors (no usable variance) keeps its field in the stored weights, with weight 0
s = RandStream('mt19937ar', 'Seed', 5);
e = struct('a', randn(s, 80, 1), 'b', randn(s, 80, 1), 'c', NaN(80, 1));       % ms
cal = ecg_delineate_fusion_bayes_fit(e, {'a', 'b', 'c'});
tc.verifyEqual(fieldnames(cal.weights).', {'a', 'b', 'c'});
tc.verifyEqual(cal.weights.c, 0);
tc.verifyEqual(cal.weights.a + cal.weights.b + cal.weights.c, 1, 'AbsTol', 1e-3);
tc.verifyError(@() ecg_delineate_fusion_bayes_fit(e, {'a', 'b', 'c'}, per_entry=0), ...
    'fusion_blue_fit:min_records_per_entry');
end

function test_fit_weights_without_any_usable_variance(tc)
% no method has training errors: the stored information weights give 1 to the first method, as before
e = struct('a', NaN(40, 1), 'b', NaN(40, 1));       % ms
cal = ecg_delineate_fusion_bayes_fit(e, {'a', 'b'});
tc.verifyEqual(cal.weights, struct('a', 1, 'b', 0));
tc.verifyTrue(isnan(cal.fused_sd_ms));
end

% ------------------------------------------------------------- the fusion without wavedet (wavedet='exclude')
function hide_wavedet(tc)
% Remove the wavedet package folder (third_party/wavedet/matlab) from the path until the end of the test.
p = which('oset_wavedet.ecg_delineate_wavedet');
if isempty(p), return; end
d = fileparts(p);
while contains(d, [filesep '+'])
    d = fileparts(d);
end
rmpath(d);
tc.addTeardown(@() addpath(d));
end

function o = run_exclude(tc, ref)
% The default fusion of ecg_0006 with wavedet='exclude' (its warning checked).
d = tc.TestData;
o = tc.verifyWarning(@() ecg_delineate_12lead(d.x, d.fs, d.leads, bayes_reference=ref, wavedet='exclude'), ...
    'OSET:wavedetExcluded');
end

function test_default_fusion_without_wavedet_raises(tc)
% The default stays the missing-dependency error, which names the package and the option.
hide_wavedet(tc);
d = tc.TestData;
try
    ecg_delineate_12lead(d.x, d.fs, d.leads);
    tc.verifyFail('no error without wavedet');
catch err
    tc.verifyEqual(err.identifier, 'OSET:missingDependency');
    tc.verifySubstring(err.message, 'third_party/wavedet');
    tc.verifySubstring(err.message, 'wavedet=''exclude''');
    tc.verifySubstring(err.message, 'setup_oset');
    tc.verifySubstring(err.message, 'third_party/wavedet/matlab');
end
end

function test_fusion_without_wavedet(tc)
% wavedet='exclude': finite points equal to the Python port's (test_ecg_delineate_12lead.py, EXCLUDE_POINTS, made
% 1-based), the wavedet-based methods listed and given no weight, the weights summing to 1, and the same result
% with and without the package on the path.
expected = struct('x12sl', [158 188 212 227 251 274 345 383 430], ...
    'cardiologists', [149 188 213 221 251 278 345 383 432]);
methods = struct('x12sl', {{'wavedet'}}, 'cardiologists', {{'third:E_wd_Kron', 'wavedet'}});
refs = {'12sl', 'cardiologists'};
present = wavedet_available();
installed = cell(1, 2);
if present
    for i = 1 : 2
        installed{i} = run_exclude(tc, refs{i});
    end
end
hide_wavedet(tc);
for i = 1 : 2
    o = run_exclude(tc, refs{i});
    key = matlab.lang.makeValidName(refs{i});
    g = o.global_points;
    tc.verifyEqual([g.Pon g.P g.Poff g.QRSon g.R g.QRSoff g.Ton g.T g.Toff], expected.(key));
    f = o.info.fusion;
    tc.verifyEqual(f.excluded, methods.(key));
    tc.verifyEmpty(fieldnames(f.failed));
    tc.verifyFalse(isfield(f, 'fallback'));
    pts = fieldnames(f.weights);
    for j = 1 : numel(pts)
        w = f.weights.(pts{j});
        tc.verifyFalse(any(ismember(fieldnames(w), matlab.lang.makeValidName(methods.(key)))));
        v = cellfun(@(m) w.(m), fieldnames(w));
        tc.verifyEqual(sum(v), 1, 'AbsTol', 1e-9);
        tc.verifyGreaterThanOrEqual(min(v), 0);
    end
    tc.verifyEqual(o.info.params.wavedet, 'exclude');
    if present
        tc.verifyEqual(o, installed{i});
    end
end
end

function test_wavedet_option_checks(tc)
d = tc.TestData;
tc.verifyError(@() ecg_delineate_12lead(d.x, d.fs, d.leads, wavedet='no'), 'ecg_delineate_12lead:param');
tc.verifyError(@() ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source='wavedet', wavedet='exclude'), ...
    'ecg_delineate_12lead:param');
% Without the fusion the option changes nothing (and warns not).
a = tc.verifyWarningFree(@() ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source='per_beat_median', ...
    wavedet='exclude'));
b = ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source='per_beat_median');
tc.verifyEqual(a.global_points, b.global_points);
tc.verifyEmpty(a.info.fusion);
end
