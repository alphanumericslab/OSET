function tests = test_t1_rhythm_march
% test_t1_rhythm_march - Tracker items 171, 172 and 173 (OSET review, 2026-12-22) of the 12-lead rhythm analysis,
% mirrored by python/tests/unit/test_t1_rhythm_march.py.
%
%   171: av_conduction_pattern gives NaN in p_of_beat for a beat without a
%   conducting P wave (the Python version gave -1), as p_qrs_pairing.
%   172: the evidence of atrial_activity_12lead keeps the spectrum's
%   organization index and relative power (NaN when missing); the 0 that
%   replaces a missing value stays inside the flutter test.
%   173: march_rr_stat ('median' default, or 'mean') is the RR statistic of
%   the tests of a marched atrial rhythm faster than the ventricles (the
%   event selection used the mean RR, the marched-P test of
%   rhythm_analysis_12lead the median); any other value raises.
%
%   The stub views are built so that the median RR (600 ms) and the mean RR
%   (1000 ms) put a marched atrial cycle of 700 ms on either side of the 10 %
%   tolerance. Samples are 1-based (the Python test's + 1).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.TestData.FS_HZ = 1000.0;                       % Hz: one sample per ms
tc.TestData.R_PEAKS = [1000, 1600, 2200, 4000] + 1; % RR 600, 600, 1800 ms (median 600, mean 1000)
tc.TestData.N_SAMPLES = 5000;                     % samples
tc.TestData.MARCH_CYCLE_MS = 700.0;               % ms: below 0.9 x mean RR, above 0.9 x median RR
tc.TestData.OFF_BEAT_P = 3000 + 1;                % onset of a candidate in the pause, on the march only
tc.TestData.P_CORR = 0.95;                        % template correlation of the beats' own P waves
tc.TestData.OFF_BEAT_CORR = 0.7;                  % below select_corr_min, above select_rhythm_corr_min
end

function test_select_p_march_rr_stat_flips_the_selection(tc)
% 173: the median RR rejects the march (700 >= 0.9 x 600); the mean RR accepts it. Since 5.1.0 the selection has
% its own statistic, march_select_rr_stat, default 'mean'; march_rr_stat ('median') is the evidence test's
use_private_folder(tc);
tc.verifyEqual(default_params(tc).march_rr_stat, 'median');
tc.verifyEqual(default_params(tc).march_select_rr_stat, 'mean');
own = tc.TestData.R_PEAKS - 200;
tc.verifyEqual(select(tc, 'median'), own);
tc.verifyEqual(select(tc, 'mean'), sort([own, tc.TestData.OFF_BEAT_P]));
end

function test_marched_p_march_rr_stat(tc)
% 173: the marched-P test of rhythm_analysis_12lead with the median (default) or the mean RR
use_private_folder(tc);
rr = diff(tc.TestData.R_PEAKS) * 1000.0 / tc.TestData.FS_HZ;
g = (800 : 700 : 3999) + 1;
a = struct('march', struct('accepted', true, 'cycle_ms', tc.TestData.MARCH_CYCLE_MS, 'grid', g, ...
    'event', 1 : numel(g), 'hidden', false(1, numel(g))));
p = struct('pp_tol_pct', 10.0, 'march_edge_ms', 100.0, 'march_rr_stat', 'median');
v = stub_view(tc);
[pm, ok] = rhythm12_marched_p(v, a, rr, p);
tc.verifyFalse(ok);
tc.verifyEmpty(pm);
p.march_rr_stat = 'mean';
[pm, ok] = rhythm12_marched_p(v, a, rr, p);
tc.verifyTrue(ok);
tc.verifyEqual(pm, g);
end

function test_march_rr_stat_invalid_value_raises(tc)
d = empty_delineation();
tc.verifyError(@() atrial_activity_12lead(d, tc.TestData.FS_HZ, march_rr_stat='mode'), ...
    'atrial_activity_12lead:march_rr_stat');
tc.verifyError(@() atrial_activity_12lead(d, tc.TestData.FS_HZ, march_select_rr_stat='Mean'), ...
    'atrial_activity_12lead:march_rr_stat');
tc.verifyError(@() rhythm_analysis_12lead(d, tc.TestData.FS_HZ, march_rr_stat='Median'), ...
    'rhythm_analysis_12lead:march_rr_stat');
end

function test_classify_evidence_keeps_missing_spectrum_values(tc)
% 172: a missing organization index or relative power is NaN in the evidence (was 0)
use_private_folder(tc);
[~, ev] = classify_evidence(tc, NaN, NaN);
tc.verifyTrue(isnan(ev.oi) && isnan(ev.rel_power));
tc.verifyFalse(ev.spec_flutter);
% a value is kept as it is; a zero stays zero
[~, ev] = classify_evidence(tc, 0.0, 0.3);
tc.verifyEqual([ev.oi, ev.rel_power], [0.0, 0.3]);
% the flutter test is unchanged: an organized residual with enough power in the band is flutter
[activity, ev] = classify_evidence(tc, 0.9, 0.3);
tc.verifyTrue(ev.spec_flutter);
tc.verifyEqual(activity, 'flutter');
tc.verifyEqual([ev.oi, ev.rel_power], [0.9, 0.3]);
end

function test_av_conduction_p_of_beat_nan(tc)
% 171: a beat without a conducting P wave is NaN in p_of_beat; the indexes of the others are the conducting P's
fs = 500.0;
q = [250, 650, 1050, 1450] + 1;
p = [170, 570, 1370] + 1;                       % no P wave before the third beat
out = av_conduction_pattern(p, q, fs);
pob = out.p_of_beat;
tc.verifyClass(pob, 'double');
tc.verifyEqual(isnan(pob), [false, false, true, false]);
tc.verifyEqual(pob(~isnan(pob)), [1, 2, 3]);
end

% ------------------------------------------------------------------------------------------------- helpers
function use_private_folder(tc)
tc.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture( ...
    fullfile(fileparts(which('atrial_activity_12lead')), 'private')));
end

function d = empty_delineation()
% A delineation without beats (the layout of a failed ecg_delineate_12lead)
d = struct('leads', {{'II'}}, 'ecg_filtered', zeros(1, 100), 'r_peaks', zeros(1, 0), 'dominant', false(1, 0), ...
    'beat_labels', zeros(1, 0), 'beat_lags', zeros(1, 0), 'cluster_corr', zeros(1, 0), ...
    'named_points', struct(), 'info', struct(), 'avg_beat', zeros(1, 0));
end

function p = default_params(tc)
% The parameters of atrial_activity_12lead at their defaults
a = atrial_activity_12lead(empty_delineation(), tc.TestData.FS_HZ);
p = a.params;
end

function v = stub_view(tc)
% Four dominant beats at R_PEAKS with QRS onset/offset 40 ms before/after the R peak, T offset 300 ms after it and
% the P onset 200 ms before it
r = tc.TestData.R_PEAKS;
beats = struct('r_peak', num2cell(r), 'normal', true, 'points', arrayfun(@(x) struct('p_onset', x - 200, ...
    'qrs_onset', x - 40, 'qrs_offset', x + 40, 't_offset', x + 300), r, 'UniformOutput', false));
v = struct('fs', tc.TestData.FS_HZ, 'beats', beats, 'beat_p_corr', nan(1, numel(r)), ...
    'detection_points', struct(), 'signals', zeros(1, tc.TestData.N_SAMPLES), 'p_sync', NaN);
end

function on = select(tc, stat)
% The onsets that atrial12_select_p keeps with march_select_rr_stat stat: the beats' own P waves and one candidate in the
% pause that only the march can keep
p = default_params(tc);
p.select_corr_min = 0.9;
p.select_fill = false;
p.march_select_rr_stat = stat;
own = tc.TestData.R_PEAKS - 200;
merged = sortrows([own.', repmat(tc.TestData.P_CORR, numel(own), 1), ones(numel(own), 1); ...
    tc.TestData.OFF_BEAT_P, tc.TestData.OFF_BEAT_CORR, 0]);
a = struct('march', struct('accepted', true, 'on_grid', true(1, size(merged, 1)), ...
    'cycle_ms', tc.TestData.MARCH_CYCLE_MS), 'core_p', [(1 : numel(own)).', own.', own.' + 40], 'tpl', ones(1, 10));
out = atrial12_select_p(stub_view(tc), a, merged, p);
on = out(:, 1).';
end

function [activity, ev] = classify_evidence(tc, oi, rel_power)
% The activity and evidence of atrial12_classify on three beats without atrial events, the spectrum's organization
% index and relative power given (NaN: missing), the dominant frequency in the flutter band
p = default_params(tc);
p.march = false;
n = tc.TestData.N_SAMPLES;
a = struct('spectrum', struct('df_hz', 5.0, 'oi', oi, 'rel_power', rel_power), 'tpl', [], ...
    'residual', zeros(1, n), 'mask', false(1, n), 'rows', 1);
v = stub_view(tc);
v.beats = v.beats(1 : 3);
[activity, ~, ev] = atrial12_classify(v, a, zeros(0, 3), p, []);
end
