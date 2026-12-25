function tests = test_sqi_rank_channels
% sqi_rank_channels: weighted vote between signal quality indexes (mirrors
% python/tests/unit/test_sqi_rank_channels.py); the deprecated wrappers ECGChannelRanking and
% ChannelIndex6
tests = functiontests(localfunctions);
end

function setupOnce(tc)
% 0-based channel numbers of the Python test are 1-based here. 1: clean ECG-like pulses; 2: the
% same in noise; 3: noise; 4: clipped (saturated); 5: flat
rng(1); fs = 250; n = 8*fs; t = (0 : n - 1)/fs;
ecg = zeros(1, n);
for c = 0.4 : 0.8 : 8
    ecg = ecg + exp(-((t - c)/0.01).^2);
end
tc.TestData.fs = fs;
tc.TestData.x = [ecg + 0.02*randn(1, n); ecg + 0.5*randn(1, n); randn(1, n); ...
    min(max(ecg + 0.3*randn(1, n), -0.2), 0.2); zeros(1, n)];
end

function ind = saturation(x)
% Legacy saturation test of ECGChannelRanking (percent of samples near the max and the min)
ind = sqi_level_crossing(x, .95*max(x, [], 2), max(x, [], 2)) + sqi_level_crossing(x, min(x, [], 2), .95*min(x, [], 2));
end

function sqis = ecg_set(fs)
% The indexes and weights of ECGChannelRanking (without ChannelIndex6)
sqis = struct( ...
    'name', {@saturation, 'sqi_fetal_band_energy', 'sqi_power_fluctuation', 'sqi_power_fluctuation', 'sqi_negentropy', 'sqi_zero_crossing'}, ...
    'args', {{}, {fs}, {.2*fs}, {3*fs}, {}, {}}, ...
    'weight', {1, 2, 1, 0.5, 0.5, 0.5}, ...
    'better', {'', 'higher', 'higher', 'lower', 'higher', 'lower'}, ...
    'threshold', {30, [], [], [], [], []}, ...
    'threshold_side', {'above', '', '', '', '', ''});
end

function s = entry(v, better, weight)
% An SQI entry that returns fixed values (one per channel), whatever x
s = struct('name', @(x) v(:), 'args', {{}}, 'weight', weight, 'better', better);
end

function test_ecg_set_clean_first_bad_last(tc)
[ranking, score, details] = sqi_rank_channels(tc.TestData.x, ecg_set(tc.TestData.fs));
tc.verifyEqual(ranking(1), 1);
tc.verifyEqual(sort(ranking(end-2 : end))', [3 4 5]);
tc.verifyEqual(ranking(end), 5); % flat: NaN indexes and saturated
tc.verifyEqual(details.rank(:, 1)', [1 1 1 5 5]); % the saturation test fails the clipped and flat channels only
tc.verifySize(ranking, [5 1]); tc.verifySize(score, [5 1]);
tc.verifySize(details.index, [5 6]); tc.verifySize(details.rank, [5 6]);
end

function test_score_formula(tc)
[ranking, score, details] = sqi_rank_channels(tc.TestData.x, ecg_set(tc.TestData.fs));
r = details.rank;
expected = ((r(:,1)-1) + 2*(r(:,2)-1) + (r(:,3)-1) + 0.5*(r(:,4)-1) + 0.5*(r(:,5)-1) + 0.5*(r(:,6)-1))/5.5;
tc.verifyEqual(score, expected, 'AbsTol', 1e-14);
[~, I] = sort(expected);
tc.verifyEqual(ranking, I);
for k = 2 : 6 % every column is a permutation of 1..channels, except the threshold column
    tc.verifyEqual(sort(r(:, k))', 1 : 5);
end
end

function test_lower_and_higher(tc)
x = zeros(4, 10); v = [3 0 7 1];
[~, ~, d_hi] = sqi_rank_channels(x, entry(v, 'higher', 1));
[~, ~, d_lo] = sqi_rank_channels(x, entry(v, 'lower', 1));
tc.verifyEqual(d_hi.rank', [2 4 1 3]);
tc.verifyEqual(d_lo.rank', [3 1 4 2]);
% 'lower' on an index = the legacy decreasing sort of 1./index (zero -> Inf, ranked first)
[~, ~, d_inv] = sqi_rank_channels(x, entry(1./v, 'higher', 1));
tc.verifyEqual(d_lo.rank, d_inv.rank);
end

function test_threshold_rule(tc)
x = zeros(5, 10); v = [10 30 31 NaN -5];
s = struct('name', @(x) v(:), 'args', {{}}, 'weight', 1, 'better', '', 'threshold', 30, 'threshold_side', 'above');
[~, ~, d] = sqi_rank_channels(x, s);
tc.verifyEqual(d.rank', [1 1 5 5 1]); % strict; NaN fails
s.threshold = 10; s.threshold_side = 'below';
[~, ~, d] = sqi_rank_channels(x, s);
tc.verifyEqual(d.rank', [1 1 1 5 5]);
tc.verifyEqual(d.index', v);
end

function test_ties_and_nan(tc)
x = zeros(4, 10); v = [1 NaN 1 0];
[~, ~, d] = sqi_rank_channels(x, entry(v, 'higher', 1));
tc.verifyEqual(d.rank', [1 4 2 3]); % ties: channel order; NaN last
[~, ~, d] = sqi_rank_channels(x, entry(v, 'lower', 1));
tc.verifyEqual(d.rank', [2 4 3 1]);
% equal scores keep the channel order
[ranking, score] = sqi_rank_channels(x, [entry([2 2 2 2], 'higher', 1), entry([2 2 2 2], 'lower', 1)]);
tc.verifyEqual(ranking', 1 : 4);
tc.verifyEqual(score', 0 : 3);
end

function test_weights(tc)
x = zeros(3, 10);
a = entry([1 2 3], 'higher', 1); % ranks 3 2 1
b = entry([1 2 3], 'lower', 3); % ranks 1 2 3
[ranking, score] = sqi_rank_channels(x, [a, b]);
tc.verifyEqual(score', [(2 + 0)/4, (1 + 3)/4, (0 + 6)/4], 'AbsTol', 1e-15);
tc.verifyEqual(ranking', 1 : 3);
% only the relative weights matter
a.weight = 10; b.weight = 30;
[ranking2, score2] = sqi_rank_channels(x, [a, b]);
tc.verifyEqual(score2, score, 'AbsTol', 1e-15);
tc.verifyEqual(ranking2, ranking);
end

function test_vector_input_any_orientation(tc)
s = struct('name', 'sqi_negentropy', 'args', {{}}, 'weight', 1, 'better', 'higher');
x = tc.TestData.x(1, :);
[r1, ~, d1] = sqi_rank_channels(x, s);
[r2, ~, d2] = sqi_rank_channels(x', s);
tc.verifyEqual(r1, 1);
tc.verifyEqual(r1, r2);
tc.verifyEqual(d1.index, d2.index);
end

function test_numeric_args_and_handles(tc)
x = tc.TestData.x(1 : 3, :);
a = struct('name', 'sqi_power_fluctuation', 'args', {{50}}, 'weight', 1, 'better', 'higher');
b = a; b.args = 50; % a numeric vector is a list of numeric arguments
c = a; c.name = @sqi_power_fluctuation;
[~, ~, da] = sqi_rank_channels(x, a);
[~, ~, db] = sqi_rank_channels(x, b);
[~, ~, dc] = sqi_rank_channels(x, c);
tc.verifyEqual(db.index, da.index);
tc.verifyEqual(dc.index, da.index);
end

function test_errors(tc)
x = tc.TestData.x(1 : 3, :);
ok = struct('name', 'sqi_negentropy', 'args', {{}}, 'weight', 1, 'better', 'higher', 'threshold', [], 'threshold_side', '');
bad = {'weight', 0, 'sqi_rank_channels:weight'; 'weight', -1, 'sqi_rank_channels:weight'; ...
    'weight', Inf, 'sqi_rank_channels:weight'; 'better', 'up', 'sqi_rank_channels:better'; ...
    'better', '', 'sqi_rank_channels:better'; 'name', 'sqi_no_such_function', 'sqi_rank_channels:name'; ...
    'name', 3, 'sqi_rank_channels:name'; 'threshold', 1, 'sqi_rank_channels:threshold_side'; ...
    'args', 'abc', 'sqi_rank_channels:args'; 'name', @(x) [1; 2], 'sqi_rank_channels:index'};
for k = 1 : size(bad, 1)
    s = ok; s.(bad{k, 1}) = bad{k, 2};
    tc.verifyError(@() sqi_rank_channels(x, s), bad{k, 3}, sprintf('case %d', k));
end
s = ok; s.threshold = NaN; s.threshold_side = 'above';
tc.verifyError(@() sqi_rank_channels(x, s), 'sqi_rank_channels:threshold');
tc.verifyError(@() sqi_rank_channels(x, rmfield(ok, 'weight')), 'sqi_rank_channels:sqis');
tc.verifyError(@() sqi_rank_channels(x, struct([])), 'sqi_rank_channels:sqis');
end

function test_ecg_channel_ranking_wrapper(tc)
% ECGChannelRanking: deprecated; sqi_rank_channels with the legacy set without ChannelIndex6
w = warning('on', 'all'); c = onCleanup(@() warning(w)); %#ok<NASGU> the warning is checked
x = tc.TestData.x(1 : 4, :); fs = tc.TestData.fs;
lastwarn('');
[ind, rank] = ECGChannelRanking(x, fs);
tc.verifySubstring(lastwarn, 'deprecated');
[ranking, score] = sqi_rank_channels(x, ecg_set(fs));
tc.verifyEqual(ind, score);
tc.verifyEqual(rank, ranking);
end

function test_ecg_channel_ranking_legacy_formula(tc)
% ECGChannelRanking against a copy of the 2008 formula without rank6 (divisor 5.5), on channels
% with 40% and 25% of saturated samples (on both sides of the legacy threshold, 30%), a positive
% channel and duplicated channels (ties); zero indexes (1./index = Inf) are in test_lower_and_higher
w = warning('off', 'all'); c = onCleanup(@() warning(w)); %#ok<NASGU>
rng(5); fs = 257.3; n = 2000; x = tc.TestData.x(1 : 3, 1 : n);
x(2, randperm(n, 0.4*n)) = 10; % 40% at the maximum: fails the saturation test
i3 = randperm(n, 0.33*n); x(3, i3(1 : 0.25*n)) = 10; % 25% at the maximum: passes
x(3, i3(0.25*n+1 : end)) = 9.2; % and 8% between 0.9 and 0.95 times the maximum (fails with 0.9)
x = [x; abs(randn(1, n)) + 1; x(1, :)]; % positive; a copy of channel 1
[ind, rank] = ECGChannelRanking(x, fs);
L1 = size(x, 1);
ind0 = ChannelIndex0(x, .95*max(x, [], 2), max(x, [], 2)) + ChannelIndex0(x, min(x, [], 2), .95*min(x, [], 2));
q = {sqi_fetal_band_energy(x, 1000), ChannelIndex2(x, .2*fs), 1./ChannelIndex2(x, 3*fs), ChannelIndex4(x), 1./ChannelIndex5(x)};
r = zeros(L1, 5);
for k = 1 : 5
    [~, I] = sort(q{k}, 'descend');
    [~, r(:, k)] = sort(I, 'ascend');
end
rank0 = ones(L1, 1); rank0(ind0 > 30) = L1;
tc.verifyEqual(rank0', [1 L1 1 1 1]);
expected = ((rank0-1) + 2*(r(:,1)-1) + (r(:,2)-1) + 0.5*(r(:,3)-1) + 0.5*(r(:,4)-1) + 0.5*(r(:,5)-1))/5.5;
[~, I] = sort(expected, 'ascend');
tc.verifyEqual(ind, expected, 'AbsTol', 1e-12);
tc.verifyEqual(rank, I);
end

function test_channel_index6_wrapper(tc)
% ChannelIndex6: deprecated (merged into ChannelIndex8); warns and computes nothing
w = warning('on', 'all'); c = onCleanup(@() warning(w)); %#ok<NASGU> the warning is checked
lastwarn('');
ChannelIndex6(tc.TestData.x, 2/tc.TestData.fs, 0.1);
tc.verifySubstring(lastwarn, 'merged into ChannelIndex8');
tc.verifyError(@() channel_index6_with_output(tc.TestData.x, 2/tc.TestData.fs, 0.1), 'MATLAB:unassignedOutputs');
end

function ind = channel_index6_with_output(varargin)
% Requesting the output of ChannelIndex6 is an error (no output is assigned)
ind = ChannelIndex6(varargin{:});
end
