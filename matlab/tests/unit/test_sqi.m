function tests = test_sqi
% Signal quality indexes: behaviour on clean vs corrupted channels
tests = functiontests(localfunctions);
end

function setupOnce(tc)
rng(3);
fs = 250;
ecg = ecg_like(fs, 20, 1.2);
tc.TestData = struct('fs', fs, 'x', [ecg + randn(size(ecg)); ecg + 0.02 * randn(size(ecg))]);
end

function test_periodicity_sqis_prefer_clean_channel(tc)
d = tc.TestData;
fns = {@() sqi_beat_shape_variability(d.x, 1.2, d.fs), ...
    @() sqi_beat_shape_variability(d.x, 1.2, d.fs, 'AVG_BEAT_VAR'), ...
    @() sqi_pseudo_periodicity(d.x, 1.2, d.fs)};
for k = 1 : numel(fns)
    [index, rank] = fns{k}();
    tc.verifyGreaterThan(index(2), index(1)); tc.verifyEqual(rank(1), 2);
end
for type = {{1}, {2, [0.08 0.015]}} % adult and custom templates
    [s1, ~, ~, ~, r1] = sqi_multi_matched_filter(d.x, 1.2, d.fs, 1, type{1}{:});
    tc.verifyGreaterThan(s1(2), s1(1)); tc.verifyEqual(r1(1), 2);
end
end

function test_negentropy_and_crossings(tc)
rng(0);
g = randn(1, 20000);
c = repelem(tc.TestData.x(2, 1 : 5000), 4);
for m = {'J', 'Ja', 'Jb'}
    [index, rank] = sqi_negentropy([g; c], 'ascend', m{1});
    tc.verifyLessThan(index(1), 0.01); tc.verifyGreaterThan(index(2), 0.01); tc.verifyEqual(rank(1), 1);
end
zc = sqi_zero_crossing([g; sin((0 : 19999) / 100)]);
tc.verifyGreaterThan(zc(1), 40); tc.verifyLessThan(zc(2), 1);
lc = sqi_level_crossing(g, -1, 1);
tc.verifyLessThan(abs(lc - 68.3), 1.5);
end

function test_power_indexes(tc)
d = tc.TestData;
[~, rank, y] = sqi_power_fluctuation(d.x, 50);
tc.verifySize(y, size(d.x)); tc.verifyNumElements(rank, 2);
index = sqi_power_level_crossing(d.x, 25, 0.5, 'ascend', 0);
tc.verifyLessThan(index(2), index(1));
tc.verifyError(@() sqi_power_level_crossing(d.x, 25, 0.5, 'sideways'), ?MException);
end

function test_saturation_detector(tc)
rng(1);
x = randn(3, 10000); x(2, :) = min(x(2, :), 1);
[index, rank] = sqi_saturation_detector(x);
tc.verifyLessThan(index([1 3]), 1); tc.verifyGreaterThan(index(2), 10); tc.verifyEqual(rank(end), 2);
end

function test_matched_filter_unknown_template_type(tc)
d = tc.TestData;
tc.verifyError(@() sqi_multi_matched_filter(d.x, 1.2, d.fs, 1, 3), 'sqi_multi_matched_filter:template_type');
end

function test_matched_filter_peaks_at_true_centre(tc)
% matlab_issues item 207: Gaussian QRS complexes centred at samples 500,
% 1500, ..., 4500 (fs = 1000 Hz) with the widths of the type-0 and type-1
% templates: the R-peaks (local maxima of the envelope) are at the true
% centres; they were one sample late (floor(L/2) alignment of the odd
% templates)
fs = 1000; n = 1 : 5000; c = 500 : 1000 : 4500;
for tt = [0 1]
    for sd = [0.007 0.01]
        x = sum(exp(-((n - c')/fs).^2 / sd^2), 1);
        [~, ~, p1, p2] = sqi_multi_matched_filter(x, 1, fs, 1, tt);
        tc.verifyEqual(find(p1), c);
        tc.verifyEqual(find(p2), c);
    end
end
end

function test_pseudo_periodicity_bounded_methods(tc)
% matlab_issues item 134: GEVD, TRACE and AUTOCORR are in [-1, 1]; on the
% DaISy fetal ECG record (8 leads) plus two white-noise channels, AUTOCORR
% scores every ECG lead above the noise channels and GEVD stays finite on
% the noise channels (GEVD-LEGACY: 684.6 and -10.8 with Python's seed).
% EVD, STACKED_BEATS and the -LEGACY methods: parity references.
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
f = fullfile(root, 'datasets', 'sample-data', 'fetal_ecg_0001.mat');
if ~exist(f, 'file')
    tc.assumeFail('datasets/ not available');
end
rec = load(f);
rng(0);
x = [rec.data; std(rec.data(:)) * randn(2, size(rec.data, 2))];
ecg = 1 : 8; noise = 9 : 10;
for m = {'GEVD', 'TRACE', 'AUTOCORR'}
    index = sqi_pseudo_periodicity(x, 1, rec.fs, m{1});
    tc.verifyTrue(all(isfinite(index)) && all(abs(index) <= 1 + 1e-12), m{1});
end
index = sqi_pseudo_periodicity(x, 1, rec.fs, 'AUTOCORR');
tc.verifyGreaterThan(min(index(ecg)), max(index(noise)));
index = sqi_pseudo_periodicity(x, 1, rec.fs, 'GEVD');
tc.verifyGreaterThan(index(ecg), 0.8);
tc.verifyLessThan(index(noise), 0.5);
% omit_close_peaks (item 134 follow-up): the one-sample double detections on
% leads 3, 7, 8 misaligned the beats (GEVD 0.82-0.86, AUTOCORR 0.24-0.40);
% now GEVD 0.984, 0.990, 0.987 and AUTOCORR 0.919, 0.983, 0.973
double_peak_leads = [3 7 8];
tc.verifyGreaterThan(index(double_peak_leads), 0.95);
index = sqi_pseudo_periodicity(x, 1, rec.fs, 'AUTOCORR');
tc.verifyGreaterThan(index(double_peak_leads), 0.9);
end

function test_pseudo_periodicity_gevd_rank_deficient_12_lead(tc)
% 'GEVD' with linearly dependent channels, as the limb leads of a 12-lead
% ECG (III = II - I, aVR, aVL, aVF from I and II): Bavg is singular, so
% the plain eig(A, Bavg, 'chol') gave values far outside [-1, 1] (e.g. on
% LUDB; Python raised LinAlgError). Through gevd_spd it is defined and in
% [-1, 1] on every channel. With rng(2) the former code gave 1.13.
fs = 250;
ecg = ecg_like(fs, 20, 1.2);
rng(2);
lead_i = ecg + 0.05 * randn(size(ecg));
lead_ii = 0.8 * ecg + 0.05 * randn(size(ecg));
limb = [lead_i; lead_ii; lead_ii - lead_i; -(lead_i + lead_ii) / 2; ...
    lead_i - lead_ii / 2; lead_ii - lead_i / 2];
chest = [0.5; 0.7; 0.9; 1.1; 1.3; 1.5] .* ecg + 0.05 * randn(6, numel(ecg));
index = sqi_pseudo_periodicity([limb; chest], 1.2, fs, 'GEVD');
tc.verifyTrue(all(isfinite(index)) && all(abs(index) <= 1 + 1e-9));
tc.verifyGreaterThan(index, 0.5);
end
