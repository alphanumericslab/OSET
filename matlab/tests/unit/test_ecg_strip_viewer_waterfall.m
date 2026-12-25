function tests = test_ecg_strip_viewer_waterfall
% ecg_strip_viewer_waterfall: the figure of the default and of every
% non-default path, the panels and lines, the fixed bugs of the original
% (mirror of python/tests/unit/test_ecg_strip_viewer_waterfall.py; the
% cross-language outputs are in tests/reference/cases)
tests = functiontests(localfunctions);
end

function setup(tc)
tc.TestData.folder = tempname; mkdir(tc.TestData.folder);
tc.TestData.cwd = cd(tc.TestData.folder);
tc.TestData.vis = get(0, 'DefaultFigureVisible'); set(0, 'DefaultFigureVisible', 'off');
fs = 250;
x = ecg_like(fs, 8, 1.2);
t = (0 : numel(x) - 1) / fs;
tc.TestData.fs = fs;
tc.TestData.x = x;
% two leads (mV): mains on lead I, baseline wander on lead II
tc.TestData.X = [x + 0.1 * sin(2*pi*50*t); 0.6 * x + 0.05 * sin(2*pi*0.3*t)];
end

function teardown(tc)
close all; set(0, 'DefaultFigureVisible', tc.TestData.vis);
cd(tc.TestData.cwd); rmdir(tc.TestData.folder, 's');
end

function ax = panels(fig)
% panels - The five axes of the figure, in drawing order (top, strip, HR, average beats, waterfall)
ax = flipud(findall(fig, 'type', 'axes'));
end

function test_default_figure(tc)
X = tc.TestData.X;
[xd, bl, xm, r] = ecg_strip_viewer_waterfall(X, tc.TestData.fs, 50, 'demo');
tc.verifySize(xd, size(X)); tc.verifySize(bl, size(X)); tc.verifySize(xm, size(X));
ax = panels(gcf);
tc.verifyEqual(numel(ax), 5);
tc.verifyEqual(numel(findall(ax(1), 'type', 'line')), 2 * 2); % raw lead and baseline per lead
labels = get(findall(ax(1), 'type', 'text'), 'String');
tc.verifyEqual(sort(labels(startsWith(labels, 'Lead '))), {'Lead 1'; 'Lead 2'}); % lead labels
tc.verifyEqual(ax(1).YLabel.String, 'Amplitude (mV)');
tc.verifyTrue(contains(ax(1).Title.String, sprintf('highest SNR lead: #%d', r.max_snr_index)));
tc.verifyEqual(numel(findall(ax(2), 'type', 'line')), 2); % best lead and R-peaks
tc.verifyEqual(numel(findall(ax(3), 'type', 'line')), 2); % HR and its markers
tc.verifyEqual(ax(3).XLabel.String, 'time (s)');
nb = numel(r.peak_indexes);
tc.verifyEqual(numel(findall(ax(4), 'type', 'line')), 2 + nb); % two averages and the beats
tc.verifyEqual(ax(4).XLabel.String, 'time (ms)');
tc.verifyEqual(ax(5).View, [25 30]);
tc.verifyEqual(ax(5).ZLabel.String, 'Amplitude (mV)');
tc.verifySize(r.stacked_beats, [nb, numel(r.beat_time)]);
tc.verifyEqual(r.beat_time((end + 1)/2), 0); % the R-peak at 0 ms
tc.verifyEqual(xd, r.x_denoised);
tc.verifyEqual(r.x_common_mode_den, xm - bl, 'AbsTol', 1e-12);
end

function test_non_default_paths(tc)
X = tc.TestData.X; fs = tc.TestData.fs;
opts = {struct('mains_notch_method', 'KFNOTCH'), struct('mains_notch_method', 'KFNOTCH2'), ...
    struct('mains_notch_method', 'BYPASS'), struct('remove_2nd_mains_harmonic', 1), ...
    struct('baseline_removal_method', 'TIKHONOV'), struct('baseline_removal_method', 'LP', 'bl_fc', 0.5), ...
    struct('baseline_removal_method', 'MDMN'), struct('denoising_method', 'TIKHONOV'), ...
    struct('denoising_method', 'SEGMENTWISETIKHONOV', 'seg_lcurve_length', 10), ...
    struct('denoising_method', 'WAVELET'), struct('denoising_method', 'GP_FILTER'), ...
    struct('apply_source_separation', 1), struct('beat_avg_method', 'PHASE')};
for k = 1 : numel(opts)
    close all
    [xd, ~, ~, r] = ecg_strip_viewer_waterfall(X, fs, 50, 'demo', opts{k});
    tc.verifySize(xd, size(X), jsonencode(opts{k}));
    tc.verifyEqual(numel(panels(gcf)), 5, jsonencode(opts{k}));
    tc.verifyTrue(all(isfinite(r.x_denoised(:))), jsonencode(opts{k}));
end
% 'PHASE': the average beats against the phase (the plotted beats used to be undefined)
ax = panels(gcf);
tc.verifyEqual(ax(4).XLabel.String, 'phase (rad.)');
tc.verifyEqual(ax(4).XLim, [-pi, pi]);
tc.verifySize(r.mean_phase, size(r.ECG_robust_mean));
tc.verifyFalse(isempty(r.ECG_mean));
% plot_bss: five more figures
close all
ecg_strip_viewer_waterfall(X, fs, 50, '', struct('apply_source_separation', 1, 'plot_bss', 1));
tc.verifyEqual(numel(findall(0, 'type', 'figure')), 6);
% no figure
close all
ecg_strip_viewer_waterfall(X, fs, 50, '', struct('plot_results', 0));
tc.verifyEmpty(findall(0, 'type', 'figure'));
end

function test_fixed_bugs(tc)
X = tc.TestData.X; fs = tc.TestData.fs;
% w2, w3 and w4 are used (they were read from w1)
w = struct('w1', 0.2, 'w2', 0.3, 'w3', 0.4, 'w4', 0.5, 'plot_results', 0);
[~, bl] = ecg_strip_viewer_waterfall(X, fs, 50, '', w);
ref = baseline_filter(X, 'MDMDMDMN', struct('wlen1', 50, 'wlen2', 75, 'wlen3', 100, 'wlen4', 125));
tc.verifyEqual(bl, ref);
% the default Tikhonov baseline factor follows its difference order (4.8e3^bl_diff_order)
[~, bl] = ecg_strip_viewer_waterfall(X, fs, 50, '', struct('baseline_removal_method', 'TIKHONOV', 'bl_diff_order', 3, 'plot_results', 0));
ref = baseline_filter(X, 'TIKHONOV', struct('DiffOrder', 3, 'lambda', 4.8e3^3));
tc.verifyEqual(bl, ref, 'RelTol', 1e-12, 'AbsTol', 1e-12);
% Kalman notches: per-lead variances (two leads give the single-lead results; 4 s)
Xs = X(:, 1 : 1000);
for m = {'KFNOTCH', 'KFNOTCH2'}
    o = struct('mains_notch_method', m{1}, 'plot_results', 0);
    [~, ~, xm2] = ecg_strip_viewer_waterfall(Xs, fs, 50, '', o);
    [~, ~, xm1] = ecg_strip_viewer_waterfall(Xs(2, :), fs, 50, '', o);
    tc.verifyEqual(xm2(2, :), xm1, 'AbsTol', 1e-12, m{1});
end
% source separation: one output row per lead (it gave three rows for two leads)
[xd, ~, ~, r] = ecg_strip_viewer_waterfall(X, fs, 50, '', struct('apply_source_separation', 1, 'plot_results', 0));
tc.verifySize(xd, size(X));
tc.verifySize(r.x_common_mode_den, size(X));
% legacy spelling of the option
[xd2] = ecg_strip_viewer_waterfall(X, fs, 50, '', struct('aply_source_separation', 1, 'plot_results', 0));
tc.verifyEqual(xd2, xd);
% the default output names: <ttl>_processed (typo '_porcessed')
ecg_strip_viewer_waterfall(X, fs, 50, 'rec', struct('save_output_files', 1, 'save_output_images', 1));
tc.verifyTrue(isfile('rec_processed.json'));
tc.verifyTrue(isfile('rec_processed.png'));
s = jsondecode(fileread('rec_processed.json'));
tc.verifyEqual(s.max_snr_index, r.max_snr_index);
end

function test_kalman_variances(tc)
% given variances of the Kalman notches replace the kf_tuning rule (4 s)
X = tc.TestData.X(:, 1 : 1000); fs = tc.TestData.fs;
o = struct('mains_notch_method', 'KFNOTCH', 'kf_q', 1e-6, 'kf_r', 0.05, 'plot_results', 0);
[~, ~, xm] = ecg_strip_viewer_waterfall(X, fs, 50, '', o);
[~, ref] = notch_filter_kalman(X(1, :), 50, fs, 0.1, 1e-6, 0.05);
tc.verifyEqual(xm(1, :), ref, 'AbsTol', 1e-12);
o = struct('mains_notch_method', 'KFNOTCH2', 'kf2_qbar', 1e-6, 'kf2_r', 0.05, 'kf2_q_adapt_wlen', 0.04, 'plot_results', 0);
[~, ~, xm] = ecg_strip_viewer_waterfall(X, fs, 50, '', o);
[~, ref] = notch_filter_kalman_adaptive(X(2, :), 50, fs, 0.04, 1e-6, [], [], 0.05);
tc.verifyEqual(xm(2, :), ref, 'AbsTol', 1e-12);
end

function test_kalman_tuning(tc)
% kf_tuning: the notch functions' own defaults (default), or the original 2006 rule (4 s)
X = tc.TestData.X(:, 1 : 1000); fs = tc.TestData.fs;
q_wlen = 0.01; % s (10 samples at the 1 kHz design rate)
q_wlen_legacy = 9.5 / fs; % 10 samples
for ch = 1 : 2
    [~, ~, xm] = ecg_strip_viewer_waterfall(X, fs, 50, '', struct('mains_notch_method', 'KFNOTCH', 'plot_results', 0));
    [~, ref] = notch_filter_kalman(X(ch, :), 50, fs, 0.1);
    tc.verifyEqual(xm(ch, :), ref, 'AbsTol', 1e-12);
    [~, ~, xm] = ecg_strip_viewer_waterfall(X, fs, 50, '', struct('mains_notch_method', 'KFNOTCH2', 'plot_results', 0));
    [~, ref] = notch_filter_kalman_adaptive(X(ch, :), 50, fs, q_wlen);
    tc.verifyEqual(xm(ch, :), ref, 'AbsTol', 1e-12);
    % legacy: Q = 0.01*var(lead), R = variance removed by the IIR notch, gamma 0.99, Qbar = 1000*Q/R,
    % and for KFNOTCH2 a 10-sample window
    Q = 0.01 * var(X(ch, :));
    R = var(X(ch, :) - notch_filter_iir(X(ch, :), fs, 50, 'q', 40));
    o = struct('mains_notch_method', 'KFNOTCH', 'kf_tuning', 'legacy-2006', 'plot_results', 0);
    [~, ~, xm] = ecg_strip_viewer_waterfall(X, fs, 50, '', o);
    [~, ref] = notch_filter_kalman(X(ch, :), 50, fs, 0.1, Q, R, 0.99);
    tc.verifyEqual(xm(ch, :), ref, 'AbsTol', 1e-12);
    o.mains_notch_method = 'KFNOTCH2';
    [~, ~, xm] = ecg_strip_viewer_waterfall(X, fs, 50, '', o);
    % and the legacy R = 1 of notch_filter_kalman_adaptive (its defaults = 'legacy')
    [~, ref] = notch_filter_kalman_adaptive(X(ch, :), 50, fs, q_wlen_legacy, 1000 * Q / R, [], [], [], 'legacy');
    tc.verifyEqual(xm(ch, :), ref, 'AbsTol', 1e-12);
    [~, ref] = notch_filter_kalman_adaptive(X(ch, :), 50, fs, q_wlen_legacy, 1000 * Q / R, [], [], 1);
    tc.verifyEqual(xm(ch, :), ref, 'AbsTol', 1e-12);
end
% the default notch is much narrower than the legacy one (RMS change against the input)
for m = {'KFNOTCH', 'KFNOTCH2'}
    [~, ~, xn] = ecg_strip_viewer_waterfall(X, fs, 50, '', struct('mains_notch_method', m{1}, 'plot_results', 0));
    [~, ~, xo] = ecg_strip_viewer_waterfall(X, fs, 50, '', struct('mains_notch_method', m{1}, 'kf_tuning', 'legacy-2006', 'plot_results', 0));
    tc.verifyLessThan(norm(xn - X, 'fro'), norm(xo - X, 'fro'), m{1});
end
end

function test_kfnotch2_window_is_a_duration(tc)
% the default innovation window of 'KFNOTCH2' is 0.01 s, so its length in samples scales with fs
% (5, 10, 20 samples) and equals the original 10 samples at the 1 kHz design rate; 9.5/fs gives
% the original 10 samples at any fs
for c = {[500 5], [1000 10], [2000 20]}
    fs = c{1}(1); n_wlen = c{1}(2);
    x = ecg_like(fs, 3, 1.2);
    t = (0 : numel(x) - 1) / fs;
    x = x + 0.1 * sin(2*pi*50*t);
    o = struct('mains_notch_method', 'KFNOTCH2', 'plot_results', 0);
    [~, ~, xm] = ecg_strip_viewer_waterfall(x, fs, 50, '', o);
    [~, ref] = notch_filter_kalman_adaptive(x, 50, fs, (n_wlen - 0.5) / fs); % exactly n_wlen samples
    tc.verifyEqual(xm, ref, 'AbsTol', 1e-12);
    o.kf2_q_adapt_wlen = 9.5 / fs;
    [~, ~, legacy] = ecg_strip_viewer_waterfall(x, fs, 50, '', o);
    if n_wlen == 10
        tc.verifyEqual(legacy, xm);
    else
        tc.verifyGreaterThan(max(abs(legacy - xm)), 1e-9);
    end
end
end

function test_leads(tc)
X = tc.TestData.X; fs = tc.TestData.fs;
% lead III = II - I
[~, ~, ~, r] = ecg_strip_viewer_waterfall(X, fs, 50, '', struct('build_lead_III', 1, 'plot_results', 0));
tc.verifyEqual(r.x_raw, [X; X(2, :) - X(1, :)]);
tc.verifyEqual(r.lead_I_polarity, 1);
% lead I recorded inverted: alpha = -1 gives lead III = II - I of the true lead I
Xi = [-X(1, :); X(2, :)];
[xd, ~, ~, r] = ecg_strip_viewer_waterfall(Xi, fs, 50, 'inv', struct('build_lead_III', 1, 'correct_lead_I_polarity', 1));
tc.verifyEqual(r.lead_I_polarity, -1);
tc.verifyEqual(r.x_raw(3, :), X(2, :) - X(1, :), 'AbsTol', 1e-12);
tc.verifySize(xd, [3, size(X, 2)]);
ax = panels(gcf);
tc.verifyTrue(contains(ax(1).Subtitle.String, 'Lead 1 inverted'));
tc.verifyEqual(numel(findall(ax(1), 'type', 'line')), 2 * 3);
% three leads: lead III is not built
[~, ~, ~, r] = ecg_strip_viewer_waterfall([X; X(1, :)], fs, 50, '', struct('build_lead_III', 1, 'plot_results', 0));
tc.verifySize(r.x_raw, [3, size(X, 2)]);
% a single lead of either orientation gives a row
xd = ecg_strip_viewer_waterfall(tc.TestData.x', fs, 50, '', struct('plot_results', 0));
tc.verifySize(xd, [1, numel(tc.TestData.x)]);
end

function test_errors(tc)
X = tc.TestData.X; fs = tc.TestData.fs;
o = @(varargin) setfield(struct(varargin{:}), 'plot_results', 0); %#ok<SFLD>
tc.verifyError(@() ecg_strip_viewer_waterfall(X, fs, 50, '', o('baseline_removal_method', 'LP')), 'ecg_strip_viewer_waterfall:blFc');
tc.verifyError(@() ecg_strip_viewer_waterfall(X(1, :), fs, 50, '', o('apply_source_separation', 1)), 'ecg_strip_viewer_waterfall:bss');
tc.verifyError(@() ecg_strip_viewer_waterfall(X, fs, 125, '', o()), 'ecg_strip_viewer_waterfall:fMains');
tc.verifyError(@() ecg_strip_viewer_waterfall(X, fs, 70, '', o('remove_2nd_mains_harmonic', 1)), 'ecg_strip_viewer_waterfall:fMains');
tc.verifyError(@() ecg_strip_viewer_waterfall(X, fs, [], '', o()), 'ecg_strip_viewer_waterfall:fMains');
tc.verifyError(@() ecg_strip_viewer_waterfall(X, fs, 50, '', o('mains_notch_method', 'X')), 'ecg_strip_viewer_waterfall:notch');
tc.verifyError(@() ecg_strip_viewer_waterfall(X, fs, 50, '', o('denoising_method', 'X')), 'ecg_strip_viewer_waterfall:denoising');
tc.verifyError(@() ecg_strip_viewer_waterfall(X, fs, 50, '', o('beat_avg_method', 'X')), 'ecg_strip_viewer_waterfall:beatAvg');
tc.verifyError(@() ecg_strip_viewer_waterfall(X, fs, 50, '', o('mains_notch_method', 'KFNOTCH', 'kf_tuning', 'X')), 'ecg_strip_viewer_waterfall:kfTuning');
% BYPASS needs no mains frequency
xd = ecg_strip_viewer_waterfall(X, fs, [], '', o('mains_notch_method', 'BYPASS'));
tc.verifySize(xd, size(X));
end
