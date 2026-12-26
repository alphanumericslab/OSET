function tests = test_v510_sqi
% Regression tests of the v5.1.0 fixes in the SQI and BSS tools: the DFT-based sqi_rank_spectral_energy, the
% sorted-output sqi_rank_* functions as voters of sqi_rank_channels, undefined (NaN) indexes ranked last, dead
% channels in the beat-based indexes, and the help example of sqi_rank_channels. Mirrors
% python/tests/unit/test_v510_sqi.py.
tests = functiontests(localfunctions);
end

function x = sine(f, fs, seconds)
x = sin(2*pi*f*(0 : round(fs*seconds) - 1)/fs);
end

function [x, peaks] = ecg_dead_noise(fs, seconds)
% Three channels: a synthetic ECG (1.2 beats/s), a dead (all-zero) channel and white noise; and the R-peak
% impulse train of the ECG
n = round(fs*seconds); t = (0 : n - 1)/fs;
x1 = zeros(1, n); peaks = zeros(1, n);
for b = 0.4 : 1/1.2 : seconds - 0.3
    x1 = x1 + exp(-(t - b).^2/0.012^2) - 0.15*exp(-(t - b + 0.03).^2/0.01^2) + 0.25*exp(-(t - b - 0.25).^2/0.05^2);
    peaks(round(b*fs) + 1) = 1;
end
rng(0);
x1 = x1 + 0.02*randn(1, n);
x = [x1; zeros(1, n); randn(1, n)];
end

% sqi_rank_spectral_energy: the index is the 1-70 Hz power share (it was dominated by filter transients)

function test_spectral_energy_is_the_band_power_share(tc)
v10 = sqi_rank_spectral_energy(sine(10, 250, 10), 250);
tc.verifyGreaterThanOrEqual(v10, 0.95); tc.verifyLessThanOrEqual(v10, 1); % in band (it was 2.12)
v60 = sqi_rank_spectral_energy(sine(10, 250, 60), 250);
tc.verifyLessThan(abs(v60 - v10), 0.01); % no dependence on the record length (it was 3.01)
tc.verifyLessThan(sqi_rank_spectral_energy(sine(100, 500, 10), 500), 0.05); % out of band
% a constant offset is not out-of-band power (the index was 0.71 with an offset of 1)
tc.verifyEqual(sqi_rank_spectral_energy(1 + sine(10, 250, 10), 250), v10, 'AbsTol', 1e-9);
end

function test_spectral_energy_of_white_noise(tc)
for fs = [250 1000 257.3]
    rng(1); x = randn(2, round(60*fs));
    values = sqi_rank_spectral_energy(x, fs);
    tc.verifyEqual(values, [1 1]*69/(fs/2), 'RelTol', 0.1);
    tc.verifyLessThanOrEqual(values, 1);
end
end

function test_spectral_energy_orientation_band_and_low_fs(tc)
x = sine(10, 250, 10) + sine(100, 250, 10);
v = sqi_rank_spectral_energy(x, 250);
tc.verifyEqual(sqi_rank_spectral_energy(x.', 250), v); % a vector of any orientation is one channel
tc.verifyEqual(v, 0.5, 'AbsTol', 1e-6);
tc.verifyEqual(sqi_rank_spectral_energy(x, 250, [90 110]), 0.5, 'AbsTol', 1e-6);
% fs below 140 Hz: the band is capped at fs/2
tc.verifyEqual(sqi_rank_spectral_energy(sine(10, 100, 10), 100), 1, 'AbsTol', 1e-6);
tc.verifyError(@() sqi_rank_spectral_energy(x, 250, [70 1]), 'sqi_rank_spectral_energy:band');
end

function test_spectral_energy_undefined_channels_are_last(tc)
x = [sine(10, 250, 4); 3*ones(1, 1000); sine(100, 250, 4); sine(10, 250, 4)];
x(4, 6) = NaN;
[values, ranking] = sqi_rank_spectral_energy(x, 250);
tc.verifyEqual(ranking, [1 3 2 4]);
tc.verifyTrue(all(isnan(values(3 : 4)))); tc.verifyFalse(any(isnan(values(1 : 2))));
end

% sqi_rank_channels: a sorted-output sqi_rank_* voter reproduces its standalone ranking

function test_rank_channels_single_sorted_output_voter(tc)
fs = 250;
[x3, pk] = ecg_dead_noise(fs, 20);
rng(3);
x0 = [x3(1, :); x3(3, :); x3(1, :) + 0.5*randn(1, size(x3, 2)); sine(100, fs, 20)];
peaks = {pk, pk, pk, pk};
voters = {'sqi_rank_spectral_energy', {fs}, 'higher'; 'sqi_rank_non_gaussianity', {}, 'higher'; ...
    'sqi_rank_power_variability', {50}, 'higher'; 'sqi_rank_periodicity', {peaks}, 'higher'; ...
    'sqi_rank_pseudo_periodicity', {peaks}, 'lower'; 'sqi_rank_rpeak_amplitude', {peaks}, 'lower'};
perms = {[1 2 3 4], [3 1 4 2], [4 3 2 1]};
for p = 1 : numel(perms)
    x = x0(perms{p}, :);
    for v = 1 : size(voters, 1)
        fn = str2func(voters{v, 1});
        [values, standalone] = fn(x, voters{v, 2}{:});
        names = {voters{v, 1}, fn}; % by name and as a handle to the function itself
        for k = 1 : 2
            s = struct('name', names(k), 'args', {voters{v, 2}}, 'weight', 1, 'better', voters{v, 3});
            [ranking, ~, details] = sqi_rank_channels(x, s);
            tc.verifyEqual(ranking', standalone, voters{v, 1});
            tc.verifyEqual(details.index(standalone)', values, 'RelTol', 1e-12, voters{v, 1});
        end
    end
end
end

function test_rank_channels_sorted_output_voter_of_the_audit(tc)
t = (0 : 4999)/500;
x = [sin(2*pi*120*t); sin(2*pi*10*t)];
s = struct('name', 'sqi_rank_spectral_energy', 'args', {{500}}, 'weight', 1, 'better', 'higher');
tc.verifyEqual(sqi_rank_channels(x, s), [2; 1]); % the 10 Hz channel (it was [1; 2])
end

function test_rank_channels_help_example_runs(tc)
% The example of the help, with its threshold entry (the append errored: dissimilar structures)
rng(0); fs = 500; x = randn(4, 5000);
sqis = struct( ...
    'name', {'sqi_fetal_band_energy', 'sqi_power_fluctuation', 'sqi_power_fluctuation', 'sqi_negentropy', 'sqi_zero_crossing'}, ...
    'args', {{fs}, {0.2*fs}, {3*fs}, {}, {}}, ...
    'weight', {2, 1, 0.5, 0.5, 0.5}, ...
    'better', {'higher', 'higher', 'lower', 'higher', 'lower'});
ranking = sqi_rank_channels(x, sqis);
tc.verifyEqual(sort(ranking)', 1 : 4);
[sqis.threshold] = deal([]);
[sqis.threshold_side] = deal('');
sqis(end+1) = struct('name', @(x) sqi_level_crossing(x, 0.95*max(x, [], 2), max(x, [], 2)), ...
    'args', {{}}, 'weight', 1, 'better', '', 'threshold', 30, 'threshold_side', 'above');
[ranking, score, details] = sqi_rank_channels(x, sqis);
tc.verifyEqual(sort(ranking)', 1 : 4);
tc.verifySize(score, [4 1]); tc.verifySize(details.index, [4 6]);
end

% Undefined indexes (NaN sample, dead channel) are NaN and ranked last

function test_rank_functions_put_a_nan_channel_last(tc)
rng(0); x = randn(3, 2000); x(2, 11) = NaN;
[v, r] = sqi_rank_non_gaussianity(x); check_last(tc, v, r);
[v, r] = sqi_rank_power_variability(x, 50); check_last(tc, v, r);
end

function test_rank_functions_put_a_dead_channel_last(tc)
[x, pk] = ecg_dead_noise(250, 20);
peaks = {pk, pk, pk};
[v, r] = sqi_rank_non_gaussianity(x); check_last(tc, v, r);
[v, r] = sqi_rank_non_gaussianity(x, false); check_last(tc, v, r);
[v, r] = sqi_rank_power_variability(x, 50); check_last(tc, v, r);
[v, r] = sqi_rank_pseudo_periodicity(x, peaks); check_last(tc, v, r);
[v, r] = sqi_rank_rpeak_amplitude(x, peaks); check_last(tc, v, r);
[v, r] = sqi_rank_periodicity(x, peaks); check_last(tc, v, r);
[v, r] = sqi_rank_spectral_energy(x, 250); check_last(tc, v, r);
end

function check_last(tc, values, ranking)
% Channel 2 (undefined index) is last, with NaN; the other two have values
tc.verifyEqual(ranking(end), 2); tc.verifyTrue(isnan(values(end)));
tc.verifyFalse(any(isnan(values(1 : 2))));
end

function test_beat_based_indexes_with_a_dead_channel(tc)
fs = 250;
x = ecg_dead_noise(fs, 20);
calls = {@(mode) sqi_pseudo_periodicity(x, 1.2, fs, [], [], mode), ... % STACKED_BEATS (it errored)
    @(mode) sqi_pseudo_periodicity(x, 1.2, fs, 'AUTOCORR', [], mode), ...
    @(mode) sqi_beat_shape_variability(x, 1.2, fs, [], [], [], mode), ... % (it errored)
    @(mode) sqi_beat_shape_variability(x, 1.2, fs, 'AVG_BEAT_MAX', [], [], mode), ...
    @(mode) sqi_negentropy(x, mode)};
modes = {'ascend', 'descend'};
for c = 1 : numel(calls)
    for m = 1 : 2
        [index, rank] = calls{c}(modes{m});
        tc.verifyTrue(isnan(index(2))); tc.verifyFalse(any(isnan(index([1 3]))));
        tc.verifyEqual(rank(end), 2); % the dead channel is last in either order
    end
    [~, rank] = calls{c}('descend');
    tc.verifyEqual(rank(1), 1); % the clean ECG wins
end
tc.verifyError(@() sqi_pseudo_periodicity(x, 1.2, fs, 'NO_SUCH_METHOD'), ?MException);
tc.verifyError(@() sqi_beat_shape_variability(x, 1.2, fs, 'NO_SUCH_METHOD'), ?MException);
end

function test_multi_matched_filter_with_a_dead_channel(tc)
fs = 250;
x = ecg_dead_noise(fs, 20);
[score1, score2, peaks1, ~, rank1, rank2] = sqi_multi_matched_filter(x, 1.2, fs); % (it errored in filter)
tc.verifyTrue(isnan(score1(2)) && isnan(score2(2)));
tc.verifyEqual(rank1([1 end]), [1 2]); tc.verifyEqual(rank2(end), 2);
tc.verifyGreaterThanOrEqual(nnz(peaks1), 20); tc.verifyLessThanOrEqual(nnz(peaks1), 26); % the ECG channel (24 beats)
% no channel with a score: empty peaks
[score1, ~, peaks1, peaks2, rank1] = sqi_multi_matched_filter(zeros(2, 2000), 1.2, fs);
tc.verifyTrue(all(isnan(score1))); tc.verifyEmpty(peaks1); tc.verifyEmpty(peaks2);
tc.verifyEqual(rank1, [1 2]);
end

% sqi_baseline_slope: a vector of either orientation is one channel (Python fix; MATLAB reference behavior)

function test_baseline_slope_vector_orientations(tc)
ramp = 500*(0 : 1999)/250; % 500 units/s
ref = sqi_baseline_slope(ramp, 250);
tc.verifySize(ref, [1 8]);
tc.verifyEqual(ref(2 : end - 1), 500*ones(1, 6), 'AbsTol', 1e-6);
tc.verifyEqual(sqi_baseline_slope(ramp.', 250), ref);
end

% easi: the initial matrix follows the random generator state

function test_easi_is_reproducible_with_rng(tc)
rng(0); x = randn(2, 500);
rng(1); [~, B1] = easi(x, 2, 0.005, 1);
rng(1); [~, B2] = easi(x, 2, 0.005, 1);
tc.verifyEqual(B1, B2);
end
