function tests = test_ecg_features
% ECG feature extractors (1-based fiducial indexes)
tests = functiontests(localfunctions);
end

function setupOnce(tc)
fs = 250;
[x, r] = ecg_like(fs, 12, 1.2);
peaks = zeros(1, length(x)); peaks(r) = 1;
offs = struct('Pon', -40, 'P', -30, 'Poff', -20, 'QRSon', -10, 'R', 0, 'QRSoff', 10, ...
    'Ton', 40, 'T', 60, 'Toff', 80);
pos = struct();
for f = fieldnames(offs)', pos.(f{1}) = r(:) + offs.(f{1}); end
tc.TestData = struct('fs', fs, 'x', 1000 * x, 'r', r, 'peaks', peaks, 'pos', pos);
end

function check(tc, vec, info)
tc.verifyEqual(numel(info.names), numel(vec));
tc.verifyEqual(numel(info.units), numel(vec));
tc.verifyEqual(numel(info.description), numel(vec));
end

function test_angle_and_hjorth(tc)
tc.verifyEqual(ecg_angles(1, 1), 45, 'AbsTol', 1e-12);
tc.verifyTrue(isnan(ecg_angles(NaN, 1)));
t = (0 : 4999) / 500;
[vec, info] = ecg_hjorth_features(sin(2*pi*5*t), 500);
check(tc, vec, info);
tc.verifyEqual(vec(2), 5, 'RelTol', 1e-3); % mobility: RMS frequency in Hz
tc.verifyEqual(info.units{1}, "uV^2");
tc.verifyEqual(vec(3), 1, 'RelTol', 1e-3); % complexity of a sinusoid
v = ecg_hjorth_features(ones(1, 10), 100);
tc.verifyTrue(all(isnan(v(2 : 3))));
end

function test_hrv_and_fragmentation(tc)
d = tc.TestData;
[vec, info] = ecg_hrv_features(d.x, d.r, d.fs);
check(tc, vec, info);
tc.verifyEqual(vec(1), 12, 'AbsTol', 1e-12); tc.verifyEqual(vec(5), 60*d.fs/208, 'AbsTol', 0.01);
v = ecg_hrv_features(d.x, d.r(1 : 2), d.fs);
tc.verifyTrue(isnan(v(3)));
end

function test_fiducial_features(tc)
d = tc.TestData;
[mn, ~] = ecg_fiducials_avg_amp(d.x, d.pos, length(d.x));
tc.verifyEqual(sort(fieldnames(mn))', {'P', 'R', 'T'}); tc.verifyGreaterThan(mn.R, 500);
[vec, info] = ecg_time_intervals_features(d.pos, d.fs);
check(tc, vec, info);
tc.verifyEqual(vec(strcmp([info.names{:}], "mean_qrs_complex_interval")), 80, 'AbsTol', 1e-9);
tc.verifyEqual(vec(strcmp([info.names{:}], "mean_rt_peaks_interval")), 240, 'AbsTol', 1e-9);
[vec, info] = ecg_amp_to_int_ratio_features(d.x, d.pos, d.fs); check(tc, vec, info);
[vec, info] = ecg_area_amp_features(d.x, d.pos, d.fs); check(tc, vec, info);
bad = d.pos; bad.R(1) = length(d.x) + 5;
vec_bad = ecg_amp_to_int_ratio_features(d.x, bad, d.fs); % the out-of-range beat is skipped
good = structfun(@(v) v(2:end), d.pos, 'UniformOutput', false); % without that beat
tc.verifyEqual(vec_bad, ecg_amp_to_int_ratio_features(d.x, good, d.fs), 'AbsTol', 1e-12);
end

function test_beat_features(tc)
d = tc.TestData;
[vec, info] = ecg_snr_features(d.x, d.r, 1.0, 0.4, 0.6);
check(tc, vec, info); tc.verifyGreaterThan(vec(1), 20);
for few = {d.r(1), d.r([])} % unknown beat length: NaN features, empty mean beat (open issue 10)
    [vec1, ~, beat1] = ecg_snr_features(d.x, few{1}, 1.0, 0.4, 0.6);
    tc.verifyTrue(all(isnan(vec1))); tc.verifyEmpty(beat1);
end
% failure with a known beat length (L = 101; two-row data): NaN beat of the success length,
% 31 + 71 + 1 = 103 samples (open issue 152)
[vec1, ~, beat1] = ecg_snr_features(zeros(2, 1000), [101 201], 1.0, 0.3, 0.7);
tc.verifyTrue(all(isnan(vec1))); tc.verifySize(beat1, [1 103]); tc.verifyTrue(all(isnan(beat1)));
[vec, info] = ecg_svd_features(d.x, d.r, 4);
check(tc, vec, info); tc.verifyGreaterThan(vec(1), 70); tc.verifyTrue(all(diff(vec) <= 0));
tc.verifyTrue(issues_warning(@() ecg_svd_features(d.x, d.r, 0)));
[m, ~, cv, ~, ~, ~, sqi] = ecg_features_time_domain([d.x; -d.x], d.peaks, struct('BEAT_AVG_METHOD', 'MEAN'));
w = size(m, 1);
tc.verifySize(m, [w 2]); tc.verifySize(cv, [w w 2]); tc.verifyTrue(all(sqi(:) > 0.9));
[m, ~, ~, ~, ~, st] = ecg_features_phase_domain(d.x, d.peaks, struct('bins', 100, 'BEAT_AVG_METHOD', 'MEDIAN'));
tc.verifySize(m, [100 1]); tc.verifySize(st, [length(d.r) - 1, 100]);
% beats_sqi: absolute correlation coefficient, as in the time domain; the deprecated wrapper squares it (item 84)
[~, ~, ~, ~, ~, st, sqi] = ecg_features_phase_domain(-d.x, d.peaks, struct('bins', 100, 'BEAT_AVG_METHOD', 'MEAN'));
r = corrcoef(st(1, :), mean(st, 1));
tc.verifyEqual(sqi(1), abs(r(1, 2)), 'AbsTol', 1e-14); tc.verifyTrue(all(sqi > 0.9));
ws = warning('off', 'all'); [~, ~, ~, ~, ~, ~, sqi_legacy] = PhaseDomainECGFeatures(-d.x, d.peaks, struct('bins', 100, 'BEAT_AVG_METHOD', 'MEAN')); warning(ws);
tc.verifyEqual(sqi_legacy, sqi.^2);
tc.verifyError(@() ecg_features_phase_domain(d.x, d.peaks, struct('bins', 100, 'BEAT_AVG_METHOD', 'MODE')), ?MException);
alt = zeros(1, 4000); alt(cumsum([101, 800, 801, 800, 801])) = 1; % RR 800, 801, 800, 801: median 800.5 (open issue 11)
m = ecg_features_phase_domain(sin((0:3999) / 50), alt, struct('BEAT_AVG_METHOD', 'MEAN'));
tc.verifySize(m, [801 1]); % round(800.5)
[vec, info] = ecg_mean_phase_beat(d.x, d.peaks, 50); check(tc, vec, info);
end

function test_preprocessing_shapes(tc)
x = [tc.TestData.x; tc.TestData.x]; x(1, 101) = NaN;
y = preprocess_for_ecg_angle_features(x, tc.TestData.fs, 0.5, 40, 0.2, 0.3);
z = preprocess_ecg_leads_for_leadwise_features(x, tc.TestData.fs, 50, 30, 0.5, 40, 0.2, 0.3);
tc.verifySize(y, size(x)); tc.verifySize(z, size(x));
tc.verifyTrue(all(isfinite(y(:))) && all(isfinite(z(:))));
end

function test_hrv_outlier_not_spliced(tc)
% Item 83: alternating RR series (ms: 780, 820, 800, 840, ...) with one 300 ms
% interval in the middle, rejected by the RR bounds; the kept intervals are
% not spliced around it
fs = 250;
rr = repmat([195 205 200 210], 1, 10); % samples
rr(21) = 75;
r = [101, 101 + cumsum(rr)];
v = ecg_hrv_features(zeros(1, r(end) + 100), r, fs);
tc.verifyEqual(v(2), 40); % 39 kept intervals: only the outlier is removed
% RMSSD over adjacent kept pairs only (no 840 -> 820 ms difference across the outlier)
d = diff(rr / fs * 1000); d([20 21]) = [];
tc.verifyEqual(v(3), round(sqrt(mean(d .^ 2)), 3), 'AbsTol', 1e-9);
% HRF on the contiguous series, the beat after the outlier marked non-sinus:
% the alternation stays intact (the spliced series gave PIP 0.973 and PAS 0.944)
sinus = true(1, 41); sinus(22) = false;
[pip, ials, pss, pas] = hrf(r / fs, sinus, [], [], 1 / fs);
tc.verifyEqual(v(9 : 12), round([pip / 100, ials, pss / 100, pas / 100], 3), 'AbsTol', 1e-12);
tc.verifyEqual(v(9 : 12), [1 1 1 1]);
end

function test_hrv_duplicate_r_peak(tc)
% A duplicate R-peak (zero interval, rejected by the RR bounds) used to stop
% the fragmentation (hrf needs increasing times) and so gave NaN for every
% feature. It is left out of the fragmentation indexes and the beat after it
% is marked non-sinus.
fs = 250;
rr = repmat([195 205 200 210], 1, 10);
r = [101, 101 + cumsum(rr)];
r2 = [r(1 : 21), r(21), r(22 : end)];
v = ecg_hrv_features(zeros(1, r(end) + 100), r2, fs);
tc.verifyTrue(all(isfinite(v)));
sinus = true(1, 41); sinus(22) = false;
[pip, ials, pss, pas] = hrf(r / fs, sinus, [], [], 1 / fs);
tc.verifyEqual(v(9 : 12), round([pip / 100, ials, pss / 100, pas / 100], 3), 'AbsTol', 1e-12);
end

function test_degenerate_inputs_and_window_options(tc)
d = tc.TestData;
% Every RR interval (3 s) is out of bounds: NaN features, one beat, no warning
lastwarn('');
v = ecg_hrv_features(zeros(1, 10000), (1 : 5) * 750, 250);
tc.verifyEqual(v(1 : 2), [40 1]); tc.verifyTrue(all(isnan(v(3 : end)))); tc.verifyEmpty(lastwarn);
% An empty or false window is the rectangular window in both beat-feature functions
p = struct('BEAT_AVG_METHOD', 'MEAN');
[~, ~, c0] = ecg_features_time_domain(d.x, d.peaks, p);
[~, ~, ch] = ecg_features_time_domain(d.x, d.peaks, setfield(p, 'window', true));
tc.verifyGreaterThan(max(abs(c0(:) - ch(:))), 0);
for w = {[], false, 0}
    [~, ~, c1] = ecg_features_time_domain(d.x, d.peaks, setfield(p, 'window', w{1}));
    tc.verifyEqual(c1, c0);
end
p.bins = 100;
[~, ~, c0] = ecg_features_phase_domain(d.x, d.peaks, p);
for w = {[], false, 0}
    [~, ~, c1] = ecg_features_phase_domain(d.x, d.peaks, setfield(p, 'window', w{1}));
    tc.verifyEqual(c1, c0);
end
tc.verifyFalse(issues_warning(@() ecg_features_phase_domain(d.x, d.peaks, p))); % no deprecated call
r = d.r; r(3) = NaN;
tc.verifyTrue(all(isnan(ecg_svd_features(d.x, r, 3))));
end

function test_any_failure_gives_nan_features(tc)
% Item 153: any error (here a non-numeric input: a struct) gives NaN features,
% with the warning ecg_hrv_features:computationFailed in the HRV function
r = 100 : 400 : 4900;
v = tc.verifyWarning(@() ecg_hrv_features(zeros(1, 5000), r, 500, [], struct('a', 1)), ...
    'ecg_hrv_features:computationFailed');
tc.verifyEqual(v(1 : 2), [10 13]); tc.verifyTrue(all(isnan(v(3 : end))));
v = ecg_svd_features(struct('a', 1), r, 3);
tc.verifyEqual(size(v), [1 3]); tc.verifyTrue(all(isnan(v)));
v = ecg_svd_features(zeros(1, 5000), struct('a', 1), 3); % non-numeric R-peaks
tc.verifyEqual(size(v), [1 3]); tc.verifyTrue(all(isnan(v)));
end

function test_angle_features_lead_names(tc)
% Lead names with surrounding blanks and a repeated lead name are found
d = tc.TestData;
x = [d.x; 0.8 * d.x; 0.5 * d.x];
rng(42); ref = ecg_angle_features(x, d.fs, 0.5, 40, 0.3, 0.15, {"I", "II", "aVF"}, 1);
tc.verifyTrue(all(isfinite(ref)));
rng(42); v = ecg_angle_features(x, d.fs, 0.5, 40, 0.3, 0.15, {" I", "II ", "aVF"}, 1);
tc.verifyEqual(v, ref);
rng(42); v = ecg_angle_features([x; -x(1, :)], d.fs, 0.5, 40, 0.3, 0.15, {"I", "II", "aVF", "I"}, 1);
tc.verifyEqual(v, ref);
end

function test_feature_runners_report_failures(tc)
% A failing record is reported with its error message; the lead-wise table is then empty
d = tc.TestData;
[txt, T] = evalc('extract_ecg_features_leadwise(''rec'', nan(2, 3000), d.fs, 1.2, 1, 0.3, 0.7, 50, 0, 3, {"I", "II"}, tempdir)');
tc.verifyEmpty(T); tc.verifyClass(T, 'table');
tc.verifyTrue(contains(txt, 'Error  :') || contains(txt, 'All features are NaN'));
x = [d.x; 0.8 * d.x; 0.5 * d.x];
rng(42); txt = evalc('extract_ecg_features_multileads(''rec'', x, d.fs, 0.5, 40, 0.3, 0.15, {"I", "II", "aVF"}, 1, fullfile(tempdir, ''no_such_folder_oset'', ''x''))');
tc.verifyTrue(contains(txt, 'Error  :'));
end
