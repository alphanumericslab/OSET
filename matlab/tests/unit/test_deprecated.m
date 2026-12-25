function tests = test_deprecated
% Deprecated names (matlab/tools/deprecated): documented as deprecated and equivalent to the new functions
tests = functiontests(localfunctions);
end

function setup(tc)
tc.TestData.w = warning('off', 'all');
end

function teardown(tc)
warning(tc.TestData.w);
end

function test_help_says_deprecated(tc)
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
files = dir(fullfile(root, 'matlab', 'tools', 'deprecated', '*.m'));
tc.assertNotEmpty(files);
for k = 1 : numel(files)
    txt = fileread(fullfile(files(k).folder, files(k).name));
    tc.verifyTrue(contains(lower(txt), 'deprecated'), [files(k).name ': does not say it is deprecated']);
    tc.verifyTrue(~isempty(regexp(txt, '(warning|error)\s*\(', 'once')), [files(k).name ': no warning or error']);
end
end

function test_wrappers_match_new_functions(tc)
rng(3); x = randn(1, 2000); fs = 500;
tc.verifyEqual(LPFilter(x, 0.05), lp_filter_zero_phase(x, 0.05));
tc.verifyEqual(BPFilter(x, 0.01, 0.2), bp_filter_dft(x, 0.01, 0.2));
t = linspace(0, 1, 101)'; p = [1 0.05 0.3 -0.4 0.08 0.6]; % column t: gaus_grad errors for row t
tc.verifyEqual(GausVal(t, p), gaus_val(t, p));
tc.verifyEqual(GausGrad(t, p), gaus_grad(t, p));
phase = angle(exp(1j * 2 * pi * 1.2 * (0 : 999) / fs));
[I1, e1] = ECGPhaseToMatrix(phase, 30); [I2, e2] = ecg_phase_to_matrix(phase, 30);
tc.verifyEqual({I1, e1}, {I2, e2});
v = [5.7, 7.5, 8, 8, 9, 17, -1, 22, 32, 1.5, 2, 9, -18, 7];
tc.verifyEqual(TrimmedFilter(v, 'trmean', 5, 2), trimmed_filter(v, 'trmean', 5, 2)');
tc.verifyEqual(TrimmedFilter(v, 'median', 5), trimmed_filter(v, 'median', 5)');
tc.verifyEqual(TrimmedFilter(v, 'atrmean', 5, 1, 1), trimmed_filter(v, 'trmean', 5, 1)');
tc.verifyError(@() TrimmedFilter(v, 'atrmean', 5, 1, 2), 'TrimmedFilter:asymmetric');
ecg = zeros(1, 5000); ecg(250 : 400 : end) = 1; ecg = filter(ones(1, 5) / 5, 1, ecg) + 0.01 * randn(1, 5000);
[p1, i1] = PeakDetection2(ecg, fs, 0.15, 5, 20, 0.5, 0);
[p2, i2] = peak_det_modified_pan_tompkins(ecg, fs, 0.15, 5, 20, 0.5, [], 0);
tc.verifyEqual({p1, i1}, {p2, i2});
end

function test_repaired_wrappers(tc)
% wrappers that errored or returned the wrong output (2026 review): every legacy call form gives
% the result of the new function with the equivalent arguments
rng(3); fs = 500;
ecg = zeros(1, 5000); ecg(250 : 400 : end) = 1; ecg = filter(ones(1, 5) / 5, 1, ecg) + 0.01 * randn(1, 5000);
x = [ecg; ecg + 0.05 * randn(1, 5000)]; ff = fs / 400;
% ChannelIndex9/14(x, ff, fs [, beat_width]): undefined variable 'method'
bw = round(0.25 * fs);
[a1, r1] = ChannelIndex9(x, ff, fs); [a2, r2] = sqi_beat_shape_variability(x, ff, fs, 'AVG_BEAT_MAX', 1, 2*bw + 1, [], 0);
tc.verifyEqual({a1, r1}, {a2, r2});
[a1, r1] = ChannelIndex9(x, ff, fs, 101); [a2, r2] = sqi_beat_shape_variability(x, ff, fs, 'AVG_BEAT_MAX', 1, 203); % legacy half-window 101
tc.verifyEqual({a1, r1}, {a2, r2});
[a1, r1] = ChannelIndex14(x, ff, fs); [a2, r2] = sqi_beat_shape_variability(x, ff, fs, 'AVG_BEAT_MAX_PEAK_ALIGNED', 1, 2*bw + 1, [], 0);
tc.verifyEqual({a1, r1}, {a2, r2});
[a1, r1] = ChannelIndex14(x, ff, fs, 101); [a2, r2] = sqi_beat_shape_variability(x, ff, fs, 'AVG_BEAT_MAX_PEAK_ALIGNED', 1, 203); % legacy half-window 101
tc.verifyEqual({a1, r1}, {a2, r2});
% HRCalculation2/3/4(x, f, fs, trim, wlen, averaging_method): wlen overwrote trim, params.wlen unset
params = struct('trim', 1, 'wlen', 25);
[h1, p1, s1] = HRCalculation2(ecg, ff, fs, 1, 25, 'trmean'); [h2, p2, s2] = hr_calculation(ecg, ff, fs, 'POWER-ENVELOPE', 'trmean', params);
tc.verifyEqual({h1, p1, s1}, {h2, p2, s2}); tc.verifyEqual(h1, 60 * ff, 'RelTol', 0.01);
[h1, p1, s1] = HRCalculation3(x, ff, fs, 1, 25, 'trmean'); [h2, p2, s2] = hr_calculation(x, ff, fs, 'MULTI-LEAD-POWER-ENVELOPE', 'trmean', params);
tc.verifyEqual({h1, p1, s1}, {h2, p2, s2});
[h1, p1, s1] = HRCalculation4(ecg, ff, fs, 1, 25, 'median'); [h2, p2, s2] = hr_calculation(ecg, ff, fs, 'LOCAL-PEAKS-REFINED', 'median', params);
tc.verifyEqual({h1, p1, s1}, {h2, p2, s2});
% PeakDetectionProbabilistic: the third output is the QRS likelihood (it was the consensus indexes)
[p1, i1, q1] = PeakDetectionProbabilistic(ecg, fs); [p2, i2, ~, q2] = peak_det_likelihood(ecg, fs);
tc.verifyEqual({p1, i1, q1}, {p2, i2, q2}); tc.verifySize(q1, size(ecg));
% ChannelIndex1(x [, ranking_mode]): the legacy ranking mode was never used
tc.verifyEqual(ChannelIndex1(x, 'ascend'), sqi_fetal_band_energy(x, 1000));
tc.verifyEqual(ChannelIndex1(x), sqi_fetal_band_energy(x, 1000));
% PeakDetection5(x, ff [, flag]) is peak_det_simple without the removal of close peaks
[p1, i1] = PeakDetection5(ecg, ff / fs, 1); [p2, i2] = peak_det_simple(ecg, ff / fs, 1, 0);
tc.verifyEqual({p1, i1}, {p2, i2});
% Synth_EEG keeps the legacy unit-variance noise with a zero state per window (eeg_gen_ar defaults to
% 'stationary-power')
rng(5); y1 = Synth_EEG(ecg, fs, 8, 4, 10); rng(5); y2 = eeg_gen_ar(ecg, fs, 8, 4, 10, 'unit-variance');
tc.verifyEqual(y1, y2);
end

function test_plotecg_axis_label_without_fs(tc)
% PlotECG without fs plots against samples (fs = 1): the axis is labelled 'samples'; with fs, 'Time (s)'
v = get(groot, 'DefaultFigureVisible'); set(groot, 'DefaultFigureVisible', 'off');
c = onCleanup(@() set(groot, 'DefaultFigureVisible', v));
x = randn(2, 300);
before = findall(groot, 'Type', 'figure');
PlotECG(x, 2);
f1 = setdiff(findall(groot, 'Type', 'figure'), before);
ax = findall(f1, 'Type', 'axes');
tc.verifyEqual(numel(ax), 2);
labels = arrayfun(@(a) a.XLabel.String, ax, 'UniformOutput', false);
tc.verifyEqual(sort(labels), sort({''; 'samples'}));
tc.verifyEqual(max(arrayfun(@(a) max(a.Children(1).XData), ax)), 299); % samples 0 .. N - 1
close(f1);
before = findall(groot, 'Type', 'figure');
PlotECG(x, 2, 'b', 100);
f2 = setdiff(findall(groot, 'Type', 'figure'), before);
labels = arrayfun(@(a) a.XLabel.String, findall(f2, 'Type', 'axes'), 'UniformOutput', false);
tc.verifyEqual(sort(labels), sort({''; 'Time (s)'}));
close(f2);
end

function test_heart_rate_fragmentation0(tc)
% the earlier OSET implementation of the heart rate fragmentation indexes (deprecated 2026, use hrf):
% it warns, and its outputs are those it gave before it was deprecated (values computed with the
% under-development version, 2026-12-23; the Python unit test checks the same values)
rr = [800, 810, 790, 805, 805, 820, 780, 800, 815, 795, 800, 830, 790, 792, 840, 800];
warning('on', 'all'); lastwarn('');
evalc('heart_rate_fragmentation0(rr);'); % the warning text is captured, not printed
tc.verifyEqual(lastwarn, 'heart_rate_fragmentation0 has been deprecated. Use hrf instead.');
warning('off', 'all');
[a, b, c, d] = heart_rate_fragmentation0(rr);
tc.verifyEqual([a, b, c, d], [0.75, 5/6, 0.75, 0.125], 'RelTol', 1e-15);
[a, b, c, d] = heart_rate_fragmentation0(rr, 500);
tc.verifyEqual([a, b, c, d], [0.6875, 10/13, 0.8125, 0.1875], 'RelTol', 1e-15);
[a, b, c, d] = heart_rate_fragmentation0(rr / 1000); % s guessed from the median and converted to ms
tc.verifyEqual([a, b, c, d], [0.75, 5/6, 0.75, 0.125], 'RelTol', 1e-15);
[a, b, c, d] = heart_rate_fragmentation0([800, 810]);
tc.verifyTrue(all(isnan([a, b, c, d])));
end
