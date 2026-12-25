function tests = test_review_fixes_misc
% Regression tests of the fixes of the independent pre-release review
% (2026-12-24, items 08 to 14): the refinement rounds of
% peak_det_local_search without an RR interval, the exact minimum pair count
% of masked_lag_correlation, the trim count of trimmed_filter, a constant
% trial in emg_onset, the header and payload checks of read_binary_signal,
% the permutation check of sqi_rank_voting and the help example of
% ppg_interval_features. Mirrors python/tests/unit/test_review_fixes_misc.py.
tests = functiontests(localfunctions);
end

function verify_error_text(tc, f, text)
% the error message contains text (the trimmed_filter errors have no identifier)
try
    f();
    tc.verifyFail(sprintf('no error (expected "%s")', text));
catch err
    tc.verifySubstring(err.message, text);
end
end

% -------------------------------------------------------------------------
% 08 peak_det_local_search: the refinement rounds stop without an RR interval

function test_peak_det_local_search_rounds_without_rr_interval(tc)
% zero (all-zero input), one and two unit impulses in 1000 samples, initial
% rate 1.2 beats per 500 samples, 1 to 3 rounds
cases = {zeros(1, 0), 501, [201, 501]};
for c = 1 : numel(cases)
    for num_rounds = 1 : 3
        x = zeros(1, 1000);
        x(cases{c}) = 1;
        lastwarn('');
        [peaks, idx] = peak_det_local_search(x, 1.2/500, [], num_rounds);
        tc.verifyEmpty(lastwarn);
        tc.verifyEqual(idx(:)', cases{c}(:)', sprintf('%d impulse(s), %d round(s)', numel(cases{c}), num_rounds));
        tc.verifyEqual(peaks(:)', x);
    end
end
end

% -------------------------------------------------------------------------
% 09 masked_lag_correlation: a lag leaving exactly min_pairs sample pairs is evaluated

function test_masked_lag_correlation_exact_minimum_pairs(tc)
% lag 2 of 0..5: the 4 pairs [0, 1, 2, 3] / [2, 3, 4, 5], correlation 1
x = 0 : 5;
for min_pairs = [3, 4]
    [c, lag] = masked_lag_correlation(x, 100, 2, band_hz=[], tol_pct=0, min_samples_ms=0, min_pairs=min_pairs);
    tc.verifyEqual(c, 1, 'AbsTol', 1e-12);
    tc.verifyEqual(lag, 2);
end
[c, lag] = masked_lag_correlation(x, 100, 2, band_hz=[], tol_pct=0, min_samples_ms=0, min_pairs=5);
tc.verifyTrue(isnan(c) && isnan(lag));
end

function test_masked_lag_correlation_one_of_four_pairs_masked(tc)
x = 0 : 5;
mask = false(1, 6); mask(1) = true; % the pair (1, 3) is masked: 3 pairs left
[c, lag] = masked_lag_correlation(x, 100, 2, mask=mask, band_hz=[], tol_pct=0, min_samples_ms=0, min_pairs=4);
tc.verifyTrue(isnan(c) && isnan(lag));
[c, lag] = masked_lag_correlation(x, 100, 2, mask=mask, band_hz=[], tol_pct=0, min_samples_ms=0, min_pairs=3);
tc.verifyEqual(c, 1, 'AbsTol', 1e-12);
tc.verifyEqual(lag, 2);
end

% -------------------------------------------------------------------------
% 10 trimmed_filter: alpha is a non-negative integer with 2*alpha < wlen

function test_trimmed_filter_rejects_invalid_alpha(tc)
for mode = {'trmean', 'wmedian'}
    for alpha = [-1, 1.5, NaN, Inf]
        verify_error_text(tc, @() trimmed_filter([1 2 3 4 5], mode{1}, 5, alpha, ones(1, 5)), 'non-negative integer');
    end
end
end

function test_trimmed_filter_rejects_alpha_of_half_the_window(tc)
% the smallest invalid alpha, ceil(wlen / 2)
for mode = {'trmean', 'wmedian'}
    for wlen = [5, 6]
        verify_error_text(tc, @() trimmed_filter(0 : 8, mode{1}, wlen, ceil(wlen/2), ones(1, wlen)), 'half the window');
    end
end
end

function test_trimmed_filter_preserves_a_constant_signal(tc)
% alpha = 0 and the largest valid alpha, floor((wlen - 1) / 2)
for value = [3, -2.5]
    x = value * ones(1, 11);
    for wlen = [5, 6]
        for alpha = [0, floor((wlen - 1) / 2)]
            tc.verifyEqual(trimmed_filter(x, 'trmean', wlen, alpha), x, 'AbsTol', 1e-12);
            w = zeros(1, wlen);
            w(alpha + 1 : wlen - alpha) = 1 / (wlen - 2 * alpha); % weights summing to one
            tc.verifyEqual(trimmed_filter(x, 'wmedian', wlen, alpha, w), x, 'AbsTol', 1e-12);
        end
    end
end
end

% -------------------------------------------------------------------------
% 11 emg_onset: a constant trial has no onset

function test_emg_onset_constant_trial_has_no_onset(tc)
for value = [0, 2.5, -1.3]
    [onset_sampl, onset_time] = tc.verifyWarning(@() emg_onset(value * ones(1, 6000), 1000, 30), 'emg_onset:noOnset');
    tc.verifyTrue(isnan(onset_sampl) && isnan(onset_time));
end
end

function test_emg_onset_time_convention_unchanged(tc)
% rest then activity: the onset time is the (1-based) sample number divided by fs
fs = 1000;
rng(0);
x = 0.05 * randn(1, 6000);
x(3501 : end) = x(3501 : end) + randn(1, 2500);
[~, onset_sampl, onset_time] = evalc('emg_onset(x, fs, 30)');
tc.verifyEqual(onset_time, onset_sampl / fs);
end

% -------------------------------------------------------------------------
% 12 read_binary_signal: cols a finite non-negative integer, payload of exactly 24 + 8*rows*cols bytes

function p = raw_file(tc, fs, rows, cols, samples, suffix)
% a file with the given header and payload, in a temporary folder
d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
p = fullfile(d.Folder, 'case.bin');
fid = fopen(p, 'w', 'ieee-le');
fwrite(fid, fs, 'double'); fwrite(fid, rows, 'uint64'); fwrite(fid, cols, 'double');
fwrite(fid, samples, 'double'); fwrite(fid, suffix, 'uint8');
fclose(fid);
end

function test_read_binary_signal_rejects_trailing_bytes(tc)
for extra = 1 : 7
    [x, fs, status] = read_binary_signal(raw_file(tc, 500, 1, 2, [1 2], uint8('!') * ones(1, extra, 'uint8')));
    tc.verifyEqual(status, -1, sprintf('%d trailing byte(s)', extra));
    tc.verifyEmpty(x);
    tc.verifyEqual(fs, 500);
end
end

function test_read_binary_signal_rejects_invalid_cols(tc)
for cols = [2.5, NaN, Inf, -1, -2]
    [x, ~, status] = read_binary_signal(raw_file(tc, 500, 1, cols, [1 2], uint8([])));
    tc.verifyEqual(status, -1, sprintf('cols = %g', cols));
    tc.verifyEmpty(x);
end
end

function test_read_binary_signal_rejects_fractional_cols(tc)
% rows 2, cols 1.5: 3 samples, the count rows*cols, but not a matrix
[~, ~, status] = read_binary_signal(raw_file(tc, 500, 2, 1.5, [1 2 3], uint8([])));
tc.verifyEqual(status, -1);
end

function test_read_binary_signal_empty_shapes(tc)
for shape = [0 0; 1 0; 0 3]'
    [x, fs, status] = read_binary_signal(raw_file(tc, 250, shape(1), shape(2), [], uint8([])));
    tc.verifyEqual(status, 0);
    tc.verifyEqual(fs, 250);
    tc.verifyEqual(size(x), shape');
end
end

function test_read_binary_signal_multichannel_round_trip(tc)
x = reshape(0 : 11, 3, 4) - 5.5;
d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
p = fullfile(d.Folder, 'x.bin');
write_binary_signal(x, 360.5, p);
info = dir(p);
tc.verifyEqual(info.bytes, 24 + 8 * numel(x));
[y, fs, status] = read_binary_signal(p);
tc.verifyEqual(status, 0);
tc.verifyEqual(fs, 360.5);
tc.verifyEqual(y, x);
end

% -------------------------------------------------------------------------
% 13 sqi_rank_voting: every ranking a complete 1-based permutation

function test_sqi_rank_voting_rejects_non_permutations(tc)
bad = {[0 1 2], [1 2 2], [1 2.5 3], [1 2 NaN], [1 2 3; 3 2 4]}; % 0-based, repeated, fractional, NaN, second row
for k = 1 : numel(bad)
    tc.verifyError(@() sqi_rank_voting(bad{k}), 'sqi_rank_voting:notPermutation');
end
end

function test_sqi_rank_voting_stable_ties(tc)
% channels 1 and 3 tie (mean position 1.5): the channel order is kept
[ranking, score] = sqi_rank_voting([3 1 2; 1 3 2]);
tc.verifyEqual(ranking, [1 3 2]);
tc.verifyEqual(score, [1.5 1.5 3], 'AbsTol', 1e-12);
end

% -------------------------------------------------------------------------
% 14 ppg_interval_features: the help example (the consensus R-peaks are the third output of peak_det_likelihood)

function test_ppg_interval_features_help_example_smoke(tc)
fs = 250;
[ecg, r] = ecg_like(fs, 20, 1.25); % R-peaks every 200 samples (800 ms)
t = 1 : numel(ecg);
ppg = zeros(size(t)); % synchronous pulse: systolic peak 220 ms, diastolic wave 470 ms after the R-peak
for b = r
    ppg = ppg + exp(-0.5 * ((t - b - 0.22*fs) / (0.05*fs)).^2) + 0.45 * exp(-0.5 * ((t - b - 0.47*fs) / (0.06*fs)).^2);
end
[~, ~, rpeaks] = peak_det_likelihood(ecg, fs);
tc.verifyEqual(numel(rpeaks), numel(r));
tc.verifyLessThanOrEqual(max(abs(rpeaks(:)' - r)), 2);
[features, info, positions] = ppg_interval_features(ppg, rpeaks, fs, 1);
tc.verifyEqual(numel(features), 12);
tc.verifyTrue(all(isfield(positions, {'onset', 'sys_peak', 'd_notch'})));
tc.verifyEqual(features(strcmp(info.names, 'pulse_interval_mean')), 800, 'AbsTol', 2 * 1000 / fs);
end
