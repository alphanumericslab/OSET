% example_12lead_fusion - 12-lead delineation by stages: the per-beat median and the Bayesian fusion of delineators, and its calibration.
%
% Runs ecg_delineate_12lead on the PTB-XL sample record ecg_0006, then its
% last stages one by one: the per-beat median (ecg_delineate_per_beat_median,
% from the points of ecg_delineate_avg_beat), the Bayesian fusion of given
% estimates (ecg_delineate_fusion_bayes) and the fit of a fusion calibration
% from simulated training errors (ecg_delineate_fusion_bayes_fit).
%
% Revision History:
%   2026: First release. Python twin: python/examples/ecg/example_12lead_fusion.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% `ecg_delineate_12lead` delineates a 12-lead ECG from the raw signal. Its last stages are shown here one by one:
%
% 1. the median beat of the dominant beats is delineated (`ecg_delineate_avg_beat`), then every dominant beat is
%    delineated on its own with the points of the median beat as the starting point, and each point takes the
%    median over the beats (`ecg_delineate_per_beat_median`): OSET's own points;
% 2. by default, the global P onset and end, QRS onset and end and T end are then replaced by the Bayesian fusion
%    (`ecg_delineate_fusion_bayes`) of OSET's delineator, the wavedet port (from ecg-kit) and a third configuration
%    per wave: each method is corrected for its bias and weighted by the inverse of its error covariance, as learned
%    against a reference (GE's 12SL program on 400 PTB-XL records, the default, or the cardiologists of LUDB);
% 3. such a calibration is fitted from training errors by `ecg_delineate_fusion_bayes_fit`: the robust bias and SD of
%    each method, their error covariance and the minimum-variance weights (the best linear unbiased estimator).
%
% Data: sample record ecg_0006, a PTB-XL 12-lead ECG (10 s, 500 Hz), in uV.
%
% What to look for: the intervals of OSET's own points and of the fused points, a few ms apart; the weights of the
% methods; the fused value of a toy estimate (every method at -40 ms), shifted by the methods' biases; the weights of a
% fitted calibration, which favor the less noisy method. What to try: `bayes_reference='cardiologists'`; a third,
% noisier method in the calibration; a larger common error of the methods (their errors are then correlated and the
% fused SD improves less).
%
% The simulated training errors are uniform draws after rng(0), the same in MATLAB and Python. The method names of the
% fusion are field names in MATLAB, where "third:C_pon_none" becomes third_C_pon_none.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% The full chain: own points and fused points
% The default chain (fusion against the 12SL reference). `own_points` are OSET's points (the per-beat median),
% `global_points` the points after the fusion; the intervals are in ms. The figure shows the median beat of lead II
% with both sets of points: the fusion moves each point by a few ms at most (here the P onset by 6 ms, the QRS points
% hardly), towards the conventions of the 12SL reference.
rec = load('ecg_0006.mat');
fs = rec.fs;
ecg = 1000 * (double(rec.data) - rec.adc_zero') ./ rec.adc_gain'; % uV
leads = strsplit(rec.channel_names, ',');
out = ecg_delineate_12lead(ecg, fs, leads);
to_ms = 1000 / fs;
fprintf('method %s, %d beats, %d dominant\n', out.info.method, numel(out.r_peaks), sum(out.dominant));
for name = {'own_points', 'global_points'}
    g = out.(name{1});
    fprintf('%-14s PR %5.0f  P %4.0f  QRS %4.0f  QT %4.0f ms\n', name{1}, (g.QRSon - g.Pon) * to_ms, ...
        (g.Poff - g.Pon) * to_ms, (g.QRSoff - g.QRSon) * to_ms, (g.Toff - g.QRSon) * to_ms);
end
points = fieldnames(out.info.fusion.weights);
for i = 1 : numel(points)
    w = out.info.fusion.weights.(points{i});
    m = fieldnames(w);
    fprintf('weights %-10s %s\n', points{i}, strjoin(cellfun(@(f) sprintf('%s %.2f', f, w.(f)), m, ...
        'UniformOutput', false), ', '));
end
avg = out.avg_beat; center = out.avg_center;
tb = ((1 : size(avg, 2)) - center) * to_ms; % ms from the R peak
figure('Position', [100 100 1400 400]);
colororder(gcf, line_colors);
hb = plot(tb, avg(strcmp(leads, 'II'), :), 'k'); hold on;
pts = {'Pon', 'g'; 'Poff', 'g'; 'QRSon', 'b'; 'QRSoff', 'b'; 'Toff', 'r'};
for i = 1 : size(pts, 1)
    xline((out.own_points.(pts{i, 1}) - center) * to_ms, '--', 'Color', pts{i, 2});
    xline((out.global_points.(pts{i, 1}) - center) * to_ms, '-', 'Color', pts{i, 2}, 'LineWidth', 1.5);
end
h1 = plot(NaN, NaN, 'k--'); h2 = plot(NaN, NaN, 'k-', 'LineWidth', 1.5); % legend entries of the line styles
xlim([-300 500]); xlabel('ms from the R peak'); ylabel('lead II (uV)');
legend([hb, h1, h2], ...
    {'lead II, median beat', 'OSET''s points (own\_points)', 'fused points (global\_points)'}, 'Location', 'northeastoutside');
title('Bayesian fusion: OSET''s points (dashed) and the fused points (solid); P green, QRS blue, T red');

%% The weights of the fusion
% The fusion combines, per point, three delineators: OSET's own (the per-beat median), the wavedet port and a third
% configuration of OSET's delineator chosen per wave in the 12SL calibration (its name follows "third"). Their
% weights are those printed above. What to look for: the weights differ from point to point, following each
% method's error covariance in the calibration; a weight can be near zero when a method adds nothing to the others
% (the third method of the P wave), and no single method dominates every point.
fw = out.info.fusion.weights;
point_names = fieldnames(fw);
methods_short = {'ours', 'wavedet', 'third'};
wmat = zeros(numel(point_names), numel(methods_short));
for i = 1 : numel(point_names)
    m = fieldnames(fw.(point_names{i}));
    for j = 1 : numel(methods_short)
        wmat(i, j) = fw.(point_names{i}).(m{find(startsWith(m, methods_short{j}), 1)});
    end
end
figure('Position', [100 100 900 400]);
colororder(gcf, line_colors);
bar(wmat, 'grouped');
set(gca, 'XTickLabel', point_names, 'TickLabelInterpreter', 'none');
xlabel('fiducial point'); ylabel('fusion weight (dimensionless)');
legend(methods_short, 'Location', 'northeastoutside');
title('The weights of the 12SL calibration: a different mix for every point');
grid on;

%%
% Caption: the weights of each point sum to one; they are fixed by the calibration, not computed from this record.

%% The per-beat median, on its own
% From the chain's average beat and dominant beats (R peaks plus their alignment lags), with the eight independent
% leads (I, II, V1-V6) and the median RR interval as the limit of the T search: the points of the average beat and
% the medians of the points of every beat, in ms from the R peak.
pos = out.r_peaks(out.dominant) + out.beat_lags(out.dominant);
sv = find(ismember(leads, {'I', 'II', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'}));
rr = out.info.rr_ms; nxt = out.info.rr_next_ms;
dl = ecg_delineate_avg_beat(avg, fs, center, [], rr_ms=rr, sv_leads=sv, next_ms=nxt);
pb = ecg_delineate_per_beat_median(avg, fs, center, out.ecg_filtered, pos, [], rr_ms=rr, sv_leads=sv, ...
    next_ms=nxt, avg_delineation=dl);
fprintf('%-11s %13s %16s   (ms from the R peak; %d beats)\n', 'point', 'average beat', 'per-beat median', pb.n_beats);
for k = {'p_onset', 'p_offset', 'qrs_onset', 'qrs_offset', 't_offset'}
    fprintf('%-11s %13.0f %16.0f\n', k{1}, (dl.global_points.(k{1}) - center) * to_ms, ...
        (pb.global_points.(k{1}) - center) * to_ms);
end

%% The fusion of given estimates
% The fusion takes each method's estimate of a point (ms from the R peak). With OSET's delineator and wavedet both
% at -40 ms for the QRS onset, the fused value is -40 ms minus the weighted biases of the two methods (their
% errors against 12SL).
est = struct('ours', struct('qrs_onset', -40), 'wavedet', struct('qrs_onset', -40));
[fused, w] = ecg_delineate_fusion_bayes(est);
m = fieldnames(w.qrs_onset);
fprintf('fused QRS onset: %.1f ms; weights %s\n', fused.qrs_onset, strjoin(cellfun(@(f) sprintf('%s %.2f', f, ...
    w.qrs_onset.(f)), m, 'UniformOutput', false), ', '));

%% Fitting a calibration
% Two simulated methods over 300 training records (errors in ms against a reference): a shared error common to both
% (uniform, +/-6 ms, as when both methods are misled by the same noisy beat) plus a bias and an own error; method b
% has the larger bias (-5 ms against +2 ms) and own error (+/-12 ms against +/-4 ms). The fit returns the robust bias
% and SD of each method, the covariance mode (enough records for the full covariance) and the minimum-variance
% weights. The figure shows the training errors of both methods, record by record: they are correlated (the common
% error spreads them along the diagonal) and b is more scattered, so the fit gives most of the weight to a. The
% second figure shows why the fusion helps: the histograms of the bias-corrected errors of a, of b and of their
% weighted sum (the fused estimate); the fused errors are the narrowest, a little narrower than those of a.
rng(0); % MATLAB's default random state: the same draws in MATLAB and Python
n_records = 300;
common = 12 * (rand(1, n_records) - 0.5); % ms, +/-6
errors.a = 2 + common + 8 * (rand(1, n_records) - 0.5);   % ms: bias 2, own error +/-4
errors.b = -5 + common + 24 * (rand(1, n_records) - 0.5); % ms: bias -5, own error +/-12
cal = ecg_delineate_fusion_bayes_fit(errors, {'a', 'b'});
fprintf('mode: %s\n', cal.mode);
for m = {'a', 'b'}
    fprintf('method %s: bias %.3f ms, SD %.3f ms, weight %.3f\n', m{1}, cal.bias_ms.(m{1}), cal.sd_ms.(m{1}), ...
        cal.weights.(m{1}));
end
fprintf('fused SD: %.3f ms\n', cal.fused_sd_ms);
figure('Position', [100 100 600 500]);
colororder(gcf, line_colors);
plot(errors.a, errors.b, '.'); hold on;
plot(cal.bias_ms.a, cal.bias_ms.b, 'rx', 'MarkerSize', 12, 'LineWidth', 2);
xlabel('error of method a (ms)'); ylabel('error of method b (ms)'); axis equal;
legend('training records', 'robust biases', 'Location', 'southeast');
title(sprintf('Correlated training errors; weights a %.2f, b %.2f', cal.weights.a, cal.weights.b));

centered.a = errors.a - cal.bias_ms.a; % ms: the bias-corrected errors
centered.b = errors.b - cal.bias_ms.b;
centered.fused = cal.weights.a * centered.a + cal.weights.b * centered.b;
edges = -25 : 2 : 25; % ms
figure('Position', [100 100 1400 380]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
names = {'a', 'b', 'fused'}; cols = [line_colors(1, :); line_colors(2, :); 0 0 0];
for i = 1 : 3
    nexttile;
    histogram(centered.(names{i}), edges, 'FaceColor', cols(i, :), 'FaceAlpha', 0.7);
    title(sprintf('%s: SD %.2f ms', names{i}, std(centered.(names{i}), 1)));
    xlabel('bias-corrected error (ms)'); grid on;
    if i == 1, ylabel('training records'); end
end
linkaxes(findall(gcf, 'type', 'axes'), 'xy');
title(tl, 'The fused estimate has the narrowest errors (minimum-variance weights)');
