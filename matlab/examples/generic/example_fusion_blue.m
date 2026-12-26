% example_fusion_blue - Fusion of several methods' estimates of one quantity by the best linear unbiased estimator (BLUE).
%
%   Three methods estimate the same quantity (e.g. the QRS onset of a beat,
%   in ms) with different biases, spreads and correlated errors.
%   fusion_blue_fit calibrates their fusion from training errors (robust
%   biases, SDs and error covariance), fusion_blue combines new estimates
%   with the BLUE weights (with an optional outlier gate), and
%   fusion_blue_load writes, reads and checks the calibration as a JSON file.
%
% Revision History:
%   2026: First release. Python twin: python/examples/generic/example_fusion_blue.py
%   2026: Scatter plots of the training errors; BLUE weights against equal
%       and inverse-variance weights with their test RMS errors.
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Fusion of several methods' estimates of one quantity by the best linear unbiased estimator (BLUE)
% When several methods measure the same quantity, their estimates can be combined: after removing
% the bias of each method, the weighted mean with the weights w = C^-1 1 / (1' C^-1 1) (C the
% covariance of the errors of the methods) has the smallest variance of all unbiased linear
% combinations (Aitken, 1936). Correlated methods (here a and b, which share part of their error)
% bring less independent information than their SDs suggest, and the BLUE weights account for it. A
% method that has no estimate for a record (NaN) is left out of the fusion of that record, and an
% outlier gate can leave out a method far from the others.
%
% What to look for: the robust biases of the calibration (close to the simulated ones) and its robust
% SDs (median absolute deviations scaled for Gaussian errors: for these sums of uniform errors, a
% little above the SDs of the simulated total errors, 4.5, 5 and 6 ms); the correlated training errors
% of a and b; the weights of each observation (summing to 1), the outlying value of method c left out
% by the gate; and the fused RMS error below that of every single method and of the fusions that
% ignore the correlation (equal weights, inverse-variance weights: the latter does worse than equal
% weights here). Try other correlations or a
% smaller training set.

clear
close all
clc
% matplotlib's default color cycle (tab10): the figures have the same colors as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Training errors
% The errors (ms) of three methods on 300 training records are simulated: a and b share a common
% error of SD 4 ms, and each method has its own bias (2, -4 and 1 ms) and its own error (SD 2, 3 and
% 6 ms). The random numbers are uniform (rand after rng(0), the same in MATLAB and Python), scaled to
% the given SDs. Method b has no estimate (NaN) for records 1, 10, 19, ... (every 9th record), and the
% first record of c is an outlier of 150 ms.
rng(0);
unif = @(n, sd) sd*sqrt(12)*(rand(n, 1) - 0.5);   % n uniform errors of zero mean and SD sd
n = 300;                             % training records
common = unif(n, 4);                 % ms: the error shared by a and b
errors = [2 + common + unif(n, 2), -4 + common + unif(n, 3), 1 + unif(n, 6)];   % ms, records x methods
errors(1:9:end, 2) = NaN;            % b has no estimate for records 1, 10, 19, ...
errors(1, 3) = 150;                  % ms: an outlier
cal = fusion_blue_fit(errors, {'a', 'b', 'c'}, quantity='qrs_onset', units='ms', reference='simulated truth');
fprintf('mode %s | records per method %s| covariance records %d\n', cal.mode, sprintf('%d ', cal.n_records), cal.n_covariance);
fprintf('bias (ms) %s\n', sprintf('%.2f ', cal.bias));
fprintf('SD (ms)   %s\n', sprintf('%.2f ', cal.sd));

%% The training errors of the methods
% What to look for: the training errors of a against b (left) lie along a diagonal: they share the
% common error, so a large error of a usually comes with a large error of b (correlation printed in
% the title). The errors of a and c (right) are uncorrelated. The outlier of c (150 ms) and the
% records where b has no estimate are left out of these plots.
mnames = 'abc';
ok = ~isnan(errors(:, 2)) & abs(errors(:, 3)) < 100;   % complete records without the outlier
figure('Units', 'inches', 'Position', [1 1 12 5.8]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for j = 2:3
    nexttile;
    r_ = corrcoef(errors(ok, 1), errors(ok, j));
    plot(errors(ok, 1), errors(ok, j), 'o', 'MarkerSize', 3, 'Color', line_colors(j, :), 'MarkerFaceColor', line_colors(j, :));
    xlabel('error of method a (ms)'); ylabel(sprintf('error of method %s (ms)', mnames(j)));
    title(sprintf('a and %s: correlation %.2f', mnames(j), r_(1, 2)));
    axis equal; grid on;
end
title(tl, 'Training errors: a and b share an error, c is independent');

%% Fusing new estimates
% Three observations of a quantity of true value 100 ms: in the second, c has no estimate (NaN); in
% the third, c is an outlier (60 ms off). fusion_blue removes the biases and weights the methods; with
% gate = 40 ms, a method farther than 40 ms from the median of the bias-corrected estimates is left
% out.
truth = 100;                         % ms
x = truth + [2.0, -4.0, 1.0; 3.5, -6.0, NaN; 2.0, -4.0, 60.0];   % ms
gate = 40;                           % ms: far beyond the spread of the methods (SDs of a few ms)
[est, w, info] = fusion_blue(x, cal);
[est_g, w_g, info_g] = fusion_blue(x, cal, gate=gate);
for k = 1:3
    fprintf('observation %d: %.2f ms (weights %s), with the gate %.2f ms (weights %s)\n', k, est(k), ...
        sprintf('%.3f ', w(k, :)), est_g(k), sprintf('%.3f ', w_g(k, :)));
end
fprintf('fused SD (ms) %s\n', sprintf('%.2f ', sqrt(info.variance)));
fprintf('gated out in the last observation (1: gated): %s\n', sprintf('%d ', info_g.gated(3, :)));

%% Error of the fusion on test records
% 2000 test records are simulated as the training ones (without missing values and outliers). The
% RMS error of the fused estimate is compared with that of each bias-corrected method, and the figure
% shows the distributions of their errors (1 ms bins).
m = 2000;                            % test records
c2 = unif(m, 4);
test = truth + [2 + c2 + unif(m, 2), -4 + c2 + unif(m, 3), 1 + unif(m, 6)];
fused = fusion_blue(test, cal, gate=gate);
corrected = test - cal.bias;
names = 'abc';
for k = 1:3
    fprintf('method %s: RMS error %.2f ms\n', names(k), sqrt(mean((corrected(:, k) - truth).^2)));
end
fprintf('fused   : RMS error %.2f ms\n', sqrt(mean((fused - truth).^2)));
edges = -20:1:20;                    % ms: 1 ms bins
figure('Units', 'inches', 'Position', [1 1 12 5]); hold on
colororder(gcf, line_colors);
for k = 1:3
    histogram(corrected(:, k) - truth, edges, 'DisplayStyle', 'stairs', 'LineWidth', 1.2);
end
histogram(fused - truth, edges, 'FaceColor', 'k', 'FaceAlpha', 0.3);
grid; xlabel('error (ms)'); ylabel('number of test records');
legend('method a (bias-corrected)', 'method b (bias-corrected)', 'method c (bias-corrected)', 'BLUE fusion', 'Location', 'northeast');
title('Test errors: the BLUE fusion has the narrowest distribution');

%% BLUE weights against weights that ignore the correlation
% Two simpler fusions of the bias-corrected methods: equal weights (1/3 each) and inverse-variance
% weights ($w_i \propto 1/\sigma_i^2$, the BLUE of uncorrelated methods), against the BLUE weights of
% the calibration (those of an observation with all three methods).
%
% What to look for: left, the BLUE gives c (the independent method) more weight than its SD alone
% suggests and takes it from b, which adds little to a since their errors are shared; right, the test
% RMS errors. The BLUE is the lowest; the inverse-variance weights, which ignore the correlation, put
% 78 % of the weight on the correlated pair and do worse here than equal weights. All three fusions
% beat every single method; the gain of the BLUE over equal weights is small with these three
% methods (their SDs are similar), and grows with the spread of their SDs and correlations.
sd_cal = cal.sd(:).';
w_blue = w(1, :);                    % the first observation has all three methods
w_inv = (1./sd_cal.^2)/sum(1./sd_cal.^2);
w_eq = ones(1, 3)/3;
lbls = {'method a', 'method b', 'method c', 'equal weights', 'inverse variance', 'BLUE'};
rms_ = zeros(1, 6);
for k = 1:3
    rms_(k) = sqrt(mean((corrected(:, k) - truth).^2));
end
W3 = [w_eq; w_inv; w_blue];
for k = 1:3
    rms_(3 + k) = sqrt(mean((corrected*W3(k, :).' - truth).^2));
    fprintf('%-16s weights %s: test RMS error %.2f ms\n', lbls{3 + k}, sprintf('%.3f ', W3(k, :)), rms_(3 + k));
end
figure('Units', 'inches', 'Position', [1 1 14 5]);
tiledlayout(1, 7, 'TileSpacing', 'compact');
nexttile([1 3]);
hb = bar(1:3, W3.', 'grouped');
hb(1).FaceColor = 0.6*[1 1 1]; hb(2).FaceColor = line_colors(1, :); hb(3).FaceColor = 'k';
xticks(1:3); xticklabels({'a', 'b', 'c'}); xlabel('method'); ylabel('weight'); grid on;
legend('equal weights', 'inverse variance', 'BLUE', 'Location', 'northeast', 'FontSize', 8);
title('Weights: the BLUE moves weight from b (correlated with a) to c');
nexttile([1 4]);
hb = bar(1:6, rms_, 'FaceColor', 'flat');
hb.CData = [line_colors(1:3, :); 0.6*[1 1 1]; line_colors(1, :); 0 0 0];
text(1:6, rms_ + 0.05, arrayfun(@(v) sprintf('%.2f', v), rms_, 'UniformOutput', false), 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'FontSize', 9);
xticks(1:6); xticklabels(lbls); xtickangle(20); ylabel('test RMS error (ms)'); grid on;
title('Test RMS errors: the BLUE fusion is the most accurate');

%% Saving and reading the calibration
% The calibration holds aggregate values only and is saved as plain JSON (jsonencode in MATLAB, json.dumps in Python); fusion_blue_load
% reads it back and checks it strictly against the schema, and refuses a calibration that does not
% follow it (here a wrong schema version).
file = [tempname, '.json'];
fid = fopen(file, 'w');
fprintf(fid, '%s', jsonencode(cal));
fclose(fid);
back = fusion_blue_load(file);
delete(file);
fprintf('round trip equal: %d\n', isequaln(back.bias, cal.bias) && isequaln(back.cov, cal.cov) && isequaln(back.sd, cal.sd));
broken = back;
broken.schema_version = 2;
try
    fusion_blue_load(broken);
catch
    fprintf('refused: a calibration of schema version 2\n');
end
