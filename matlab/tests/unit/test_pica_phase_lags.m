function tests = test_pica_phase_lags
% test_pica_phase_lags - regression tests of the phase-matched lags of periodic component analysis
%   (matlab_issues item 143): find_in_phase_samples is the lag search shared by
%   calculate_time_lags, pica_matrices, pica_matrices_double_peaks and the phase mode of
%   synchronous_phase_samples. Its window t + min(RR) ... t + max(RR) always holds the sample of
%   equal phase of the next beat and never t itself: a missed or false R-peak (RR range >= mean
%   RR) no longer gives zero lags (T1 = t, the lagged covariance equal to the covariance), every
%   lag is within one beat, and the pairs of regular rhythms are those of the former window
%   t + prd - w ... t + prd + w. Mirrored by python/tests/unit/test_pica_phase_lags.py.
tests = functiontests(localfunctions);
end

function peaks = make_peaks(rr)
% R-peak impulse train with the given RR intervals (samples), first R-peak at sample 51
r = 51 + [0, cumsum(rr)];
peaks = zeros(1, r(end) + 60);
peaks(r) = 1;
end

function x = make_signals(peaks)
% Three mixed channels: a pseudo-periodic ECG-like source locked to the phase and two noises
phase = phase_calculator(peaks);
rng(0);
s = [exp(-phase.^2 / 0.02); randn(2, length(peaks))];
x = [1.0 0.5 0.2; 0.3 1.0 0.4; 0.6 0.2 1.0] * s;
end

function [T0, T1] = old_window_lags(peaks, phase)
% Former window t + prd - w ... t + prd + w (circular distance), for comparison
rr = diff(find(peaks));
prd = round(mean(rr)); w = max(rr) - min(rr);
nn = length(peaks) - prd - w;
T1 = zeros(1, nn);
for t = 1 : nn
    lo = max(t + prd - w, 1);
    d = mod(abs(phase(t) - phase(lo : t + prd + w)), 2*pi);
    [~, I] = min(min(d, 2*pi - d));
    T1(t) = lo + I - 1;
end
T0 = 1 : nn;
end

function peaks = missed_peaks()
% One missed beat: RR of 100 samples with one 220-sample interval (prd 104, w 120 >= prd)
peaks = make_peaks([100 * ones(1, 10), 220, 100 * ones(1, 17)]);
end

function peaks = regular_peaks()
% Regular rhythm with RR variability (w = 8 < prd = 100)
peaks = make_peaks(repmat([100 103 97 101 99 104 96 102 98 100], 1, 3));
end

function out = lag_functions(peaks)
phase = phase_calculator(peaks);
[out{1}.T0, out{1}.T1] = find_in_phase_samples(peaks, phase);
[out{2}.T0, out{2}.T1] = calculate_time_lags(peaks, phase);
[out{3}.T0, out{3}.T1] = synchronous_phase_samples(peaks, phase);
end

function test_missed_beat_lags_are_in_the_next_beat(tc)
% the former window contained t itself: 100 % zero lags (calculate_time_lags errored); now every
% lag is between the shortest and the longest RR and T1 lies in the beat after that of T0
peaks = missed_peaks();
R = find(peaks);
beat = @(n) sum(R(:) <= n(:)', 1); % beat index: number of R-peaks <= n
out = lag_functions(peaks);
for k = 1 : numel(out)
    T0 = out{k}.T0; T1 = out{k}.T1(:)';
    tc.verifyEqual(length(T0), length(peaks) - 104 - 120);
    lag = T1 - T0;
    tc.verifyGreaterThanOrEqual(min(lag), 100); tc.verifyLessThanOrEqual(max(lag), 220);
    % T1 in the next beat, or at its closing R-peak when the equal-phase instant falls between
    % the last sample of the next beat and that R-peak (rounding to the nearest sample)
    tc.verifyTrue(all(beat(T1) == beat(T0) + 1 | beat(T1 - 1) == beat(T0) + 1));
end
% the former window gives T1 = t, which the new search excludes
[T0, T1_old] = old_window_lags(peaks, phase_calculator(peaks));
tc.verifyTrue(all(T1_old == T0));
end

function test_regular_rhythm_pairs_unchanged(tc)
% when the former window did not contain t, the pairs are the same
peaks = regular_peaks();
[T0_old, T1_old] = old_window_lags(peaks, phase_calculator(peaks));
out = lag_functions(peaks);
for k = 1 : numel(out)
    tc.verifyEqual(out{k}.T0, T0_old);
    tc.verifyEqual(out{k}.T1(:)', T1_old);
end
tc.verifyGreaterThanOrEqual(min(T1_old - T0_old), 96); tc.verifyLessThanOrEqual(max(T1_old - T0_old), 104);
end

function test_pica_matrices_lagged_covariance_with_a_missed_beat(tc)
% the lagged covariance used to equal the covariance (zero lags); it is now the one-beat-lagged
% covariance on the pairs of find_in_phase_samples
peaks = missed_peaks();
x = make_signals(peaks);
[A, B] = pica_matrices(x, peaks);
[T0, T1] = find_in_phase_samples(peaks, phase_calculator(peaks));
% sample averages over the reference samples (matlab_issues item 212)
tc.verifyEqual(A, (x(:, T0) * x(:, T1)' + x(:, T1) * x(:, T0)') / 2 / numel(T0), 'RelTol', 1e-12);
tc.verifyEqual(B, x(:, T0) * x(:, T0)' / numel(T0), 'RelTol', 1e-12);
tc.verifyGreaterThan(norm(A - B), 0.1 * norm(B));
% same matrices from the double-peak version; AA with the missed-beat train as second sequence
reg = regular_peaks();
reg = [reg, zeros(1, max(length(peaks) - length(reg), 0))];
[A2, AA, B2] = pica_matrices_double_peaks(x, reg(1 : length(peaks)), peaks);
tc.verifyEqual(AA, A, 'RelTol', 1e-12);
tc.verifySize(A2, [3 3]); tc.verifySize(B2, [3 3]);
end

function test_pica_matrices_regular_rhythm_unchanged(tc)
% regular rhythm: A from the pairs of the former window
peaks = regular_peaks();
x = make_signals(peaks);
[A, B] = pica_matrices(x, peaks);
[T0, T1] = old_window_lags(peaks, phase_calculator(peaks));
% sample averages over the reference samples (matlab_issues item 212)
tc.verifyEqual(A, (x(:, T0) * x(:, T1)' + x(:, T1) * x(:, T0)') / 2 / numel(T0), 'RelTol', 1e-12);
tc.verifyEqual(B, x(:, T0) * x(:, T0)' / numel(T0), 'RelTol', 1e-12);
end

function test_nan_phases_and_fewer_than_two_peaks(tc)
% NaN phases are skipped by the search (the closest non-NaN phase is kept), and fewer than two
% R-peaks give empty outputs (same behaviour in MATLAB and Python)
peaks = regular_peaks();
phase = phase_calculator(peaks);
[~, T1] = find_in_phase_samples(peaks, phase);
ph = phase;
k = 1 : 10 : 50; % isolated samples (their windows hold a single NaN)
ph(T1(k)) = NaN; % hide their best matches
[~, T1n] = find_in_phase_samples(peaks, ph);
tc.verifyFalse(any(isnan(ph(T1n(k)))));
tc.verifyTrue(all(abs(T1n(k) - T1(k)) == 1)); % the neighbouring sample
p1 = zeros(1, 300); p1(100) = 1;
[T0, T1] = find_in_phase_samples(p1, zeros(1, 300));
tc.verifyEmpty(T0); tc.verifyEmpty(T1);
end

function peaks = two_missed_peaks()
% Two missed beats in a variable rhythm: RR of 96 to 104 samples with intervals of 210 and 205
% (max(RR) >= 2*min(RR): the window t + 96 ... t + 210 also holds the beat after next)
base = [100 103 97 101 99 104 96 102 98 100];
peaks = make_peaks([base, 210, base, 205, base]);
end

function test_two_missed_beats_lags_stay_in_the_next_beat(tc)
% the search is restricted to the next phase cycle: the sample of the beat after next was kept
% whenever its phase was closer (1153 of the 3304 pairs); now every T1 is in the next beat
peaks = two_missed_peaks();
R = find(peaks);
beat = @(n) sum(R(:) <= n(:)', 1); % beat index: number of R-peaks <= n
out = lag_functions(peaks);
for k = 1 : numel(out)
    T0 = out{k}.T0; T1 = out{k}.T1(:)';
    tc.verifyEqual(length(T0), length(peaks) - 107 - 114);
    tc.verifyTrue(all(beat(T1) == beat(T0) + 1 | beat(T1 - 1) == beat(T0) + 1));
    tc.verifyGreaterThanOrEqual(min(T1 - T0), 96); tc.verifyLessThanOrEqual(max(T1 - T0), 210);
end
% pica_matrices and pica_matrices_double_peaks: lagged covariance on these next-beat pairs
x = make_signals(peaks);
[A, B] = pica_matrices(x, peaks);
T0 = out{1}.T0; T1 = out{1}.T1;
% sample averages over the reference samples (matlab_issues item 212)
tc.verifyEqual(A, (x(:, T0) * x(:, T1)' + x(:, T1) * x(:, T0)') / 2 / numel(T0), 'RelTol', 1e-12);
tc.verifyEqual(B, x(:, T0) * x(:, T0)' / numel(T0), 'RelTol', 1e-12);
[A2, AA, B2] = pica_matrices_double_peaks(x, peaks, peaks);
tc.verifyEqual(A2, A, 'RelTol', 1e-12); tc.verifyEqual(AA, A, 'RelTol', 1e-12); tc.verifyEqual(B2, B, 'RelTol', 1e-12);
end

function test_single_channel_any_orientation(tc)
% a single-channel x may be a row or a column vector (a column raised an indexing error)
peaks = regular_peaks();
x = make_signals(peaks);
[A, B] = pica_matrices(x(1, :), peaks);
[Ac, Bc] = pica_matrices(x(1, :)', peaks);
tc.verifyEqual(Ac, A); tc.verifyEqual(Bc, B); tc.verifySize(A, [1 1]);
[A2, AA, B2] = pica_matrices_double_peaks(x(1, :)', peaks, peaks);
tc.verifyEqual(A2, A); tc.verifyEqual(AA, A); tc.verifyEqual(B2, B);
end
