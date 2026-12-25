function tests = test_hrf
% Heart rate fragmentation indexes (hrf and its alias heart_rate_fragmentation; 1-based beat indexes)
tests = functiontests(localfunctions);
end

function nn = hand_nn()
% Hand-worked series (NN intervals, ms; beat 1 at t = 0). Increments dNN (ms)
% of the NN intervals ending at beats 3 ... 18: +10 +10 +20 +20 -10 0 0 -10
% +20 -20 +20 -20 -20 -10 -10 +20. Inflection points (dNN before * dNN after
% <= 0, not both zero) at beats 6 (hard), 7 (soft), 9 (soft), 10, 11, 12, 13
% and 17 (hard). Segments: 6-7 acceleration (L = 1), 7-9 flat (L = 2), 9-10,
% 10-11, 11-12, 12-13 alternating (L = 1 each), 13-17 acceleration (L = 4).
% The rise before beat 6 is before the first inflection point and is not
% analysed.
nn = [780 790 800 820 840 830 830 830 820 840 820 840 820 800 790 780 800];
end

function t = times_of(nn_ms)
t = [0, cumsum(nn_ms)] / 1000;
end

function test_hand_worked_series(tc)
[pip, ials, pss, pas, info] = hrf(times_of(hand_nn()), [], [], [], 0.001);
% 8 inflection points over 8 + (0 + 1 + 0 + 0 + 0 + 0 + 3) = 12 analysed beats
tc.verifyEqual(info.ip_index', [6 7 9 10 11 12 13 17]);
tc.verifyEqual(info.ip_hard', logical([1 0 0 1 1 1 1 1]));
tc.verifyEqual([info.n_ip, info.n_ip_hard, info.n_ip_soft, info.n_beats_analysed], [8 6 2 12]);
tc.verifyEqual(info.segment_type', [-1 0 -1 1 -1 1 -1]);
tc.verifyEqual(info.segment_length', [1 2 1 1 1 1 4]);
tc.verifyEqual(pip, 100 * 8 / 12, 'AbsTol', 1e-12);
% 6 acceleration/deceleration segments with 9 NN intervals; 5 short ones (5
% NN); one run of 4 alternating one-interval segments (4 NN); 6-7 is not in
% it (the flat segment follows)
tc.verifyEqual([ials, pss, pas], [6 / 9, 100 * 5 / 9, 100 * 4 / 9], 'AbsTol', 1e-12);
tc.verifyEqual(info.pls, 100 * 4 / 9, 'AbsTol', 1e-12);
tc.verifyEqual(info.pls + pss, 100, 'AbsTol', 1e-12);
% PhysioNet PNNLS: long NN over all retained NN, the 2 flat ones included
tc.verifyEqual(info.pnnls, 100 * 4 / 11, 'AbsTol', 1e-12);
tc.verifyEqual([info.n_nn_flat, info.n_segments_flat, info.n_segments_excluded], [2 1 0]);
end

function test_exclusion_spans_the_inflection_points_around_the_beat(tc)
t = times_of(hand_nn());
% Non-sinus beat 11: beats 10 to 13 cannot be tested, so the segment from the
% inflection point before it (9) to the one after it (17) is excluded
sinus = true(size(t));
sinus(11) = false;
[pip, ials, pss, pas, info] = hrf(t, sinus, [], [], 0.001);
tc.verifyEqual(info.ip_index', [6 7 9 17]);
tc.verifyEqual(info.segment_retained', [true true false]);
tc.verifyEqual(pip, 100 * 4 / 5, 'AbsTol', 1e-12);
tc.verifyEqual([ials, pss, pas, info.pnnls], [1 100 0 0], 'AbsTol', 1e-12);
% Outlier: the NN interval ending at beat 11 lasts 2 s; beats 10 to 12 cannot
% be tested and the excluded segment runs from 9 to 13, the next inflection
% point
nn = hand_nn();
nn(10) = 2000;
[pip, ials, pss, pas, info] = hrf(times_of(nn), [], [], [], 0.001);
tc.verifyEqual(info.ip_index', [6 7 9 13 17]);
tc.verifyEqual(info.segment_retained', [true true false true]);
tc.verifyEqual(pip, 100 * 5 / 9, 'AbsTol', 1e-12);
tc.verifyEqual([ials, pss, pas, info.pnnls], [2 / 5, 100 / 5, 0, 100 * 4 / 7], 'AbsTol', 1e-12);
% With nn_max = 2.5 s the 2 s interval is kept: no exclusion
[~, ~, ~, ~, info] = hrf(times_of(nn), [], [], 2.5, 0.001);
tc.verifyEqual(info.n_segments_excluded, 0);
end

function test_alternans_and_smooth_series(tc)
% Alternans (0.8 / 0.9 s): every tested beat is a hard inflection point
[pip, ials, pss, pas, info] = hrf(times_of(repmat([800 900], 1, 10)), [], [], [], 0.001);
tc.verifyEqual([pip, ials, pss, pas], [100 1 100 100], 'AbsTol', 1e-12);
tc.verifyEqual([info.n_ip, info.n_ip_soft], [18 0]);
% A slow sinusoidal modulation (period 16 beats): two inflection points per period
nn = round(800 + 50 * sin(2 * pi * (0 : 159) / 16 + 0.3));
[pip, ~, pss, pas] = hrf(times_of(nn), [], [], [], 0.001);
tc.verifyLessThan(pip, 20); tc.verifyEqual(pas, 0); tc.verifyLessThan(pss, 30);
end

function test_amplitude_and_mean_rate_invariance(tc)
x = [3 -5 2 2 7 -1 -4 0 6 -6 1 5 5 -3 -2 4 -7 0 2 3 -1 -1 6 -2];
[p0, i0, s0, a0, info0] = hrf(times_of(800 + x), [], [], [], 0.001);
for cm = [2 800; 5 800; 1 650; 3 1000]'
    [p, i, s, a, info] = hrf(times_of(cm(2) + cm(1) * x), [], [], [], 0.001);
    tc.verifyEqual([p i s a], [p0 i0 s0 a0], 'AbsTol', 1e-12);
    tc.verifyEqual(info.ip_index, info0.ip_index);
end
end

function test_time_step_and_bounds(tc)
t = times_of(hand_nn());
[p0, i0, s0, a0] = hrf(t, [], [], [], 0.001);
% Jitter below half a step has no effect with time_step
jit = 0.00049 * sin((0 : numel(t) - 1) * 2.1);
[p, i, s, a] = hrf(t + jit, [], [], [], 0.001);
tc.verifyEqual([p i s a], [p0 i0 s0 a0], 'AbsTol', 1e-12);
% Equal intervals from times index / fs: exact zero increments with time_step
fs = 360;
idx = [0, cumsum([288 300 300 300 290 300 310 300 290 300])];
[~, ~, ~, ~, info] = hrf(idx / fs, [], [], [], 1 / fs);
tc.verifyGreaterThanOrEqual(info.n_segments_flat, 1);
% Default bounds of the AWK program of the PhysioNet HRF software, strict:
% intervals of exactly 1.8 s or 0.3 s are excluded (bounds compared in whole
% steps), 1.79 s is kept
n_all = numel(hand_nn());
cases = [1800, n_all - 1; 300, n_all - 1; 1790, n_all];
for c = 1 : size(cases, 1)
    nn = hand_nn();
    nn(10) = cases(c, 1);
    [~, ~, ~, ~, info] = hrf(times_of(nn), [], [], [], 0.001);
    tc.verifyEqual(info.n_nn_valid, cases(c, 2));
end
% 1.6 s is kept with the defaults and excluded with the README bound nn_max = 1.5 s
nn = hand_nn();
nn(10) = 1600;
[~, ~, ~, ~, info] = hrf(times_of(nn), [], [], [], 0.001);
tc.verifyEqual(info.n_nn_valid, n_all);
[~, ~, ~, ~, info] = hrf(times_of(nn), [], 0.3, 1.5, 0.001);
tc.verifyEqual(info.n_nn_valid, n_all - 1);
end

function test_degenerate_inputs_and_validation(tc)
% Fewer than 5 beats: at most one inflection point, no segment
for c = {[], 0, [0 0.8 1.7 2.4]}
    [p, i, s, a, info] = hrf(c{1});
    tc.verifyTrue(all(isnan([p i s a])));
    tc.verifyEqual(info.n_segments, 0);
end
tc.verifyError(@() hrf([0 0.8 0.8 1.6]), 'hrf:beat_times'); % not strictly increasing
tc.verifyError(@() hrf([0 0.8 NaN]), 'hrf:beat_times');
tc.verifyError(@() hrf([0 0.8 1.6], [true true]), 'hrf:is_sinus');
tc.verifyError(@() hrf([0 0.8 1.6], [1 2 1]), 'hrf:is_sinus'); % beat types are not sinus flags
tc.verifyError(@() hrf([0 0.8 1.6], [], 1.5, 0.3), 'hrf:nn_bounds');
tc.verifyError(@() hrf([0 0.8 1.6], [], [], [], -0.004), 'hrf:time_step');
% 0/1 flags are accepted as sinus flags
t = times_of(hand_nn());
s = ones(size(t));
s(11) = 0;
tc.verifyEqual(hrf(t, s, [], [], 0.001), hrf(t, s == 1, [], [], 0.001));
end

function test_alias(tc)
t = times_of(hand_nn());
[a1, a2, a3, a4, ai] = hrf(t, [], 0.3, 1.5, 0.001);
[b1, b2, b3, b4, bi] = heart_rate_fragmentation(t, [], 0.3, 1.5, 0.001);
tc.verifyEqual([b1 b2 b3 b4], [a1 a2 a3 a4]);
tc.verifyEqual(bi, ai);
end

function test_physionet_hrf_series(tc)
% Test series of the PhysioNet HRF software (Costa, 2024; not
% distributed with OSET, see datasets/test-data/README.md): R-peak times (s)
% on a 4 ms grid and beat types (1 sinus). PIP, PNNSS and PNNLS of its
% README, as count ratios
series = struct('name', {'timeseries_1PVC.txt', 'timeseries_1PVC_1outlier.txt', ...
    'timeseries_1PVC_2outliers.txt'}, ...
    'v', {[33/53, 24/43, 19/51], [31/50, 21/40, 19/47], [30/46, 21/36, 15/43]});
folder = test_data_path('physionet-hrf');
tc.assumeTrue(isfile(fullfile(folder, series(1).name)), ...
    'datasets/test-data/physionet-hrf not found (optional external test data)');
for s = series
    x = readmatrix(fullfile(folder, s.name), 'FileType', 'text');
    x = x(all(isfinite(x), 2), :);
    [pip, ~, pss, ~, info] = hrf(x(:, 1), x(:, 2) == 1, [], [], 0.004);
    tc.verifyEqual([pip, pss, info.pnnls], 100 * s.v, 'AbsTol', 1e-12);
end
end
