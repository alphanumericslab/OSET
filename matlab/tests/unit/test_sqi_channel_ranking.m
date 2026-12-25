function tests = test_sqi_channel_ranking
% Channel quality indexes and channel rankings (fetal ECG channel selection)
tests = functiontests(localfunctions);
end

function setupOnce(tc)
fs = 1000; t = (0 : 6*fs - 1)/fs; ecg = zeros(size(t));
for c = 0.3 : 0.45 : 6, ecg = ecg + exp(-((t - c)/0.008).^2); end
rng(0);
x = [ecg; ecg + 0.5*randn(size(t)); randn(size(t)); sign(sin(2*pi*4*t))];
x = (x - mean(x, 2)) ./ std(x, [], 2);
pk = cell(1, 4);
for c = 1 : 4, pk{c} = peak_det_local_search(x(c, :), 2.2/fs, 1); end
tc.TestData = struct('x', x, 'pk', {pk}, 'fs', fs);
end

function test_indexes_rank_the_clean_channel_first(tc)
d = tc.TestData; x = d.x(1 : 3, :);
[~, i] = min(sqi_hr_deviation(x, 2.2, d.fs, 0.3)); tc.verifyEqual(i, 1);
[~, peaks, ch] = sqi_matched_filter_rr_regularity(x, 2.2, d.fs); tc.verifyEqual(ch, 1); tc.verifySize(peaks, [1 size(x, 2)]);
[~, i] = max(sqi_power_deviation(x, 200)); tc.verifyEqual(i, 1);
tc.verifySize(sqi_fetal_band_energy(d.x, d.fs), [4 1]);
tc.verifySize(sqi_envelope_periodicity(x, 2.2, d.fs, 50, 2), [3 1]);
end

function test_fetal_band_filter_designed_at_1khz(tc)
% matlab_issues item 206: the filter record documents its design rate (1 kHz, the rate of its
% legacy use); its -3 dB passband is 8.6 to 61.4 Hz. x is resampled from fs to 1 kHz, so the band
% in Hz is the same at 500, 1000 and 2000 Hz; fs = 1000 on data at another rate is the legacy
% filtering at the rate of x (the band in Hz scales with the rate)
rec = load(fullfile(fileparts(which('sqi_fetal_band_energy')), 'data', 'sqi_fetal_band_filter.mat'));
tc.verifyEqual(rec.fs, 1000); tc.verifySize(rec.data, [1 190]);
sig = @(f, fs) sin(2*pi*f*(0 : round(20*fs) - 1)/fs);
for fs = [500 1000 2000]
    for f = [10 30 55], tc.verifyGreaterThan(sqi_fetal_band_energy(sig(f, fs), fs), 50); end % inside the band (percent of the power)
    for f = [2 5 70 120], tc.verifyLessThan(sqi_fetal_band_energy(sig(f, fs), fs), 10); end % outside it
    % the index of a sine does not depend on fs (resampling and the 190-tap transient only)
    tc.verifyEqual(sqi_fetal_band_energy(sig(30, fs), fs), sqi_fetal_band_energy(sig(30, 1000), 1000), 'AbsTol', 1);
end
% legacy: data at 500 Hz filtered at its own rate (fs = 1000 passed): the band is halved in Hz
tc.verifyLessThan(sqi_fetal_band_energy(sig(55, 500), 1000), 10);
tc.verifyGreaterThan(sqi_fetal_band_energy(sig(27.5, 500), 1000), 50);
x = sig(30, 1000);
tc.verifyEqual(sqi_fetal_band_energy(x, 1000), 100 * var(filter(rec.data, 1, x)) / var(x)); % no resampling at 1 kHz
tc.verifyError(@() sqi_fetal_band_energy(x), 'sqi_fetal_band_energy:fs');
tc.verifyError(@() sqi_fetal_band_energy(x, 0), 'sqi_fetal_band_energy:fs');
end

function test_periodic_noise_detector_flags_the_square_wave(tc)
d = tc.TestData;
[ind, xcore] = sqi_periodic_noise_detector(d.x(3 : 4, :), d.fs, 4);
tc.verifyLessThan(ind(2), ind(1)); tc.verifySize(xcore, [2 2*size(d.x, 2) - 1]);
end

function test_non_gaussianity_is_scale_invariant(tc)
% every channel is standardized first: the index and the ranking do not depend on the unit,
% scale or offset of each channel; standardize = false keeps the former index (x as given)
x = tc.TestData.x(1 : 3, :);
[v, r] = sqi_rank_non_gaussianity(x);
y = [1000; 1e-3; 5] .* x + [2; -1; 0.5];
[vy, ry] = sqi_rank_non_gaussianity(y);
tc.verifyEqual(vy, v, 'RelTol', 1e-9, 'AbsTol', 1e-12);
tc.verifyEqual(ry, r);
z = (x - mean(x, 2)) ./ std(x, 0, 2);
[vz, rz] = sqi_rank_non_gaussianity(z, false);
tc.verifyEqual(vz, v, 'RelTol', 1e-12, 'AbsTol', 1e-15);
tc.verifyEqual(rz, r);
tc.verifyNotEqual(sqi_rank_non_gaussianity(1000 * x, false), sqi_rank_non_gaussianity(x, false));
% a constant channel gets the index 0 (ranked last)
[vc, rc] = sqi_rank_non_gaussianity([x; 3 * ones(1, size(x, 2))]);
tc.verifyEqual(rc(end), 4); tc.verifyEqual(vc(end), 0);
tc.verifyError(@() sqi_rank_non_gaussianity(x, 'yes'), 'sqi_rank_non_gaussianity:standardize');
end

function test_rankings_and_voting(tc)
d = tc.TestData; x = d.x(1 : 3, :); pk = d.pk(1 : 3);
[~, r1] = sqi_rank_pseudo_periodicity(x, pk); [~, r2] = sqi_rank_rpeak_amplitude(x, pk);
[~, r3] = sqi_rank_non_gaussianity(x); [~, r4] = sqi_rank_spectral_energy(x, d.fs);
[~, r5] = sqi_rank_power_variability(x, 120); [~, r6] = sqi_rank_periodicity(x, pk);
R = [r1; r2; r3; r4; r5; r6];
tc.verifyEqual(sort(R, 2), repmat(1 : 3, 6, 1));
[ranking, score] = sqi_rank_voting(R);
[~, s3] = sqi_rank_voting([2 1; 2 1; 1 2]); % the score is the mean position (open issue 20)
tc.verifyEqual(s3, [4/3 5/3], 'AbsTol', 1e-12);
tc.verifyEqual(ranking(1), 1); tc.verifyTrue(all(diff(score) >= 0));
end

function test_envelope_periodicity_bins_of_the_harmonics(tc)
% matlab_issues item 133: on an exactly periodic envelope with guard = 0, the harmonic bins
% are hit (the bands were one bin low and DC dominated the mean: 4.76)
x = zeros(1, 2500); x(1 : 250 : end) = 1;
tc.verifyGreaterThan(sqi_envelope_periodicity(x, 1.0, 250.0, 25, 0), 20);
end

function test_matched_filter_rr_regularity_needs_two_intervals(tc)
% matlab_issues item 136: six peaks leave one RR interval after excluding two at each end;
% its STD was 0, the best possible score
x = zeros(1, 1500); x(101 : 250 : end) = 1;
ind = sqi_matched_filter_rr_regularity(x, 1.0, 250.0);
tc.verifyNotEqual(ind, 0);
end
