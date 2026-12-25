function tests = test_ecg_pacing_and_sqi
% Pace spike detection, removal and classification; baseline slope, beat SNR, flat segment and stroke count SQIs (ecg-diagnosis ports)
tests = functiontests(localfunctions);
end

function [x, peaks, spk] = paced_ecg(fs, nch)
% synthetic multichannel ECG (uV) with a pace spike 30 ms before every R peak
n = round(8 * fs); t = (0 : n - 1) / fs;
peaks = round((0.5 : 0.8 : 7.3) * fs) + 1;
x = zeros(nch, n);
for p = peaks
    tb = (p - 1) / fs;
    x = x + (1000 * exp(-((t - tb) / 0.012) .^ 2) + 300 * exp(-((t - tb - 0.28) / 0.06) .^ 2)) .* (1 : nch).' / nch;
end
rng(0); x = x + 10 * randn(nch, n);
spk = peaks - round(0.03 * fs);
x(:, spk) = x(:, spk) + 1500;
end

function test_pace_spike_detect_finds_the_spikes(tc)
fs = 500; [x, ~, spk] = paced_ecg(fs, 8);
[s, a, e, r] = pace_spike_detect(x, fs);
tc.verifyEqual(s, spk);
tc.verifySize(a, [8 numel(spk)]); tc.verifySize(e, [2 numel(spk)]); tc.verifySize(r, size(x));
tc.verifyTrue(all(a(:) > 1000));
tc.verifyTrue(all(e(1, :) <= s & s <= e(2, :)));
% a single channel (column vector) with min_channels capped at the channel count
s1 = pace_spike_detect(x(1, :).', fs);
tc.verifyEqual(s1, spk);
% no spikes: empty outputs of the right size
[s0, a0, e0] = pace_spike_detect(zeros(3, 1000), fs);
tc.verifySize(s0, [1 0]); tc.verifySize(a0, [3 0]); tc.verifySize(e0, [2 0]);
end

function test_pace_spike_remove_interpolates(tc)
fs = 500; [x, ~, spk] = paced_ecg(fs, 3);
y = pace_spike_remove(x, spk, fs);
tc.verifySize(y, size(x));
tc.verifyEmpty(pace_spike_detect(y, fs)); % none left
% a straight line between the samples just outside: h = 2 samples at 500 Hz
s = spk(1); lo = s - 3; hi = s + 3;
tc.verifyEqual(y(:, lo : hi), x(:, lo) + (x(:, hi) - x(:, lo)) .* (0 : 6) / 6, 'AbsTol', 1e-9);
tc.verifyEqual(y(:, 1 : lo), x(:, 1 : lo));
% vector input gives a row; no spikes gives the input
tc.verifySize(pace_spike_remove(x(1, :).', spk, fs), [1 size(x, 2)]);
tc.verifyEqual(pace_spike_remove(x, [], fs), x);
end

function test_pace_spike_classify_chambers(tc)
fs = 500; r = [201 601 1001];
% beat 1: spike 10 samples (20 ms) before the QRS onset -> ventricular
% beat 2: atrial spike 80 ms and ventricular 10 ms before the QRS onset -> av
% beat 3 (R peak only): two spikes 2 samples apart 20 ms before R -> biventricular
q = [191 581 NaN];
spikes = [181 541 576 991 993 1401];
[ch, bo, bp] = pace_spike_classify(spikes, r, fs, qrs_onsets=q);
tc.verifyEqual(ch, {'ventricular', 'atrial', 'ventricular', 'biventricular', 'biventricular', 'unknown'});
tc.verifyEqual(bo, [1 2 2 3 3 NaN]);
tc.verifyEqual(bp, {'ventricular', 'av', 'biventricular'});
% no spikes: empty chambers and no paced beat
[ch, bo, bp] = pace_spike_classify([], r, fs);
tc.verifySize(ch, [1 0]); tc.verifySize(bo, [1 0]); tc.verifyEqual(bp, {'', '', ''});
end

function test_pace_spike_classify_beat_searched_on_r_peaks(tc)
% beat 1 without a QRS onset (its reference is the R peak), beat 2 with an onset before it: the mixed reference
% points are not sorted, a binary search on them missed beat 1
fs = 500;
[~, bo] = pace_spike_classify(991, [1001 1101], fs, qrs_onsets=[NaN 951]);
tc.verifyEqual(bo, 1);
% R peaks must be finite (checked first), then increasing
tc.verifyError(@() pace_spike_classify(991, [1101 1001], fs), 'pace_spike_classify:increasing');
tc.verifyError(@() pace_spike_classify(991, [1001 1001], fs), 'pace_spike_classify:increasing');
tc.verifyError(@() pace_spike_classify(991, [1001 NaN 1201], fs), 'pace_spike_classify:finite');
tc.verifyError(@() pace_spike_classify(991, NaN, fs), 'pace_spike_classify:finite');
tc.verifyError(@() pace_spike_classify(991, [1201 Inf 1001], fs), 'pace_spike_classify:finite');
try
    pace_spike_classify(991, [1001 NaN], fs);
catch me
    tc.verifyEqual(me.message, 'r_peaks must be finite');
end
end

function test_sqi_baseline_slope_of_a_ramp(tc)
fs = 250; n = 5 * fs; t = (0 : n - 1) / fs;
x = [100 * t; -40 * t + 5];
[sl, st, b] = sqi_baseline_slope(x, fs);
tc.verifyEqual(st, 1 : fs : n);
tc.verifySize(b, size(x));
tc.verifyEqual(sl(:, 2 : 4), repmat([100; -40], 1, 3), 'RelTol', 1e-10);
% the last short window (< half) joins the previous one
[~, st2] = sqi_baseline_slope([x, x(:, 1 : 20)], fs);
tc.verifyEqual(numel(st2), 5);
[sl0, st0] = sqi_baseline_slope(zeros(2, 0), fs);
tc.verifySize(sl0, [2 0]); tc.verifySize(st0, [1 0]);
end

function test_sqi_beat_snr(tc)
fs = 500; [x, peaks] = paced_ecg(fs, 4);
[snr, nb] = sqi_beat_snr(x, peaks, fs);
tc.verifySize(snr, [4 1]); tc.verifyEqual(nb, numel(peaks));
[~, nb1] = sqi_beat_snr(x, [peaks, size(x, 2) - 10], fs); tc.verifyEqual(nb1, numel(peaks)); % a window leaving the signal is skipped
tc.verifyGreaterThan(snr, 10);
tc.verifyGreaterThan(snr(4), snr(1)); % larger beats, same noise
[snr2, nb2] = sqi_beat_snr(x, peaks(1 : 2), fs);
tc.verifyEqual(nb2, 2); tc.verifyTrue(all(isnan(snr2)));
% identical beats with power: +Inf; constant: NaN
beat = [zeros(1, 200), hann(51).', zeros(1, 149)];
y = [repmat(beat, 1, 5); ones(1, 2000)];
tc.verifyEqual(sqi_beat_snr(y, 226 + 400 * (0 : 4), fs, pre_ms=100, post_ms=100), [Inf; NaN]);
end

function test_sqi_flat_segments(tc)
fs = 500; rng(1); x = 100 * randn(2, 5 * fs);
x(2, 301 : 900) = 7; % flat over windows 3 to 6 (150 samples each)
[f, st] = sqi_flat_segments(x, fs);
tc.verifyEqual(st, 1 : 150 : 5 * fs);
tc.verifyEqual(find(f(2, :)), 3 : 6); tc.verifyFalse(any(f(1, :)));
x(2, 400) = NaN; % numpy semantics: a window with a NaN is not flat
f = sqi_flat_segments(x, fs);
tc.verifyFalse(f(2, 3));
end

function test_sqi_stroke_count(tc)
fs = 500; t = (0 : 4 * fs - 1) / fs;
x = [300 * sin(2 * pi * 10 * t); 30 * sin(2 * pi * 10 * t)];
[c, st] = sqi_stroke_count(x, fs);
tc.verifyEqual(st, [1 501 1001 1501]);
tc.verifySize(c, [2 4]);
tc.verifyEqual(c(1, :), [20 20 20 20]); % 20 turning points per second, each ends a stroke
tc.verifyEqual(c(2, :), zeros(1, 4)); % below 100 uV
tc.verifyEqual(sqi_stroke_count(x(1, :).', fs), c(1, :)); % column vector in, row out
end
