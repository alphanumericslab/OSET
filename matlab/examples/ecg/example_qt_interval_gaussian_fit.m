% QT interval estimation by Gaussian fits of the Q and T waves: segments of interest, maximum
% likelihood (ML) and Bayesian (BYS) fits, and the multilead analysis.
%
% Paired with python/examples/ecg/example_qt_interval_gaussian_fit.py. 2026: converted from the legacy
% demos test_qtParamsGausFit.m and test_qtParamsGausFit2.m (record ecgptb.mat, now the sample
% record ecg_0010).
%
% Reference: D. Fattahi and R. Sameni, "Cramér-Rao Lower Bounds of Model-Based Electrocardiogram
% Parameter Estimation," IEEE Transactions on Signal Processing 70 (2022): 3181-3192.
%
% Revision History:
%   2026: Renamed from test_qt_interval_gaussian_fit (the test_ prefix is reserved for the unit tests).
%   2026: qt_int_gaus_fit_v1/v2/v3 replaced by qt_int_gaus_fit with soi_method 'fixed', 'rr', 'knots'.

%% Overview
% The QT interval (from the Q-wave onset to the T-wave offset) is a key measure of ventricular
% repolarization; its prolongation is a marker of arrhythmia risk. Its automatic measurement is
% difficult because the T-wave offset is gradual. Model-based methods fit Gaussian kernels to the Q
% and T waves in a segment of interest around each beat, and define the wave onset and offset as the
% kernel center $\mp \beta$ times its width (Fattahi and Sameni, 2022). Here $\beta = 3$: three
% widths hold 99.7% of the kernel's area.
%
% This example covers the whole chain on lead II of a PTB record:
%
% 1. segments of interest: fixed, RR-based (`ecg_waves_soi_rr`) and knot-based (`ecg_waves_soi_k`);
% 2. QT intervals with the three segment choices (`qt_int_gaus_fit` with `soi_method` `'fixed'`, `'rr'`, `'knots'`);
% 3. maximum likelihood (least-squares) fits of the kernels (`qt_params_gaus_fit_cl`), shown on the
%    whole record and zoomed on two beats;
% 4. Bayesian (maximum a posteriori) fits of a noisy ECG, with the ML estimates as the prior, and how
%    the prior keeps the QT stable as the noise grows;
% 5. the fit quality and the QT of every lead, and the QT distributions of the leads
%    (`qt_analysis_gaussian_fit`).
%
% What to look for: on lead II the kernels follow the Q and T waves and the QT is stable from beat to
% beat; the Bayesian fits stay within a few ms of the clean-ECG QT down to 10 dB SNR, where the ML
% fits fail on some beats; across leads, the QT is reliable only where the waves are well fitted, which
% the box plots of the last figure summarize.

clear; close all; clc;

%% Helpers
% `qt_params_gaus_fit_cl` fits each kernel to its segment minus a local level: the Q segment minus
% the isoelectric level (mean of the 40 ms before the segment) and the T segment minus the ST level
% (mean from 40 to 100 ms after the R-peak). `wave_levels` recomputes these levels, so that the
% kernels can be drawn on the ECG, and `fit_r2` measures the fit quality as the fraction of the
% segment variance explained by the kernel ($R^2$; 1 is a perfect fit). They are local functions at
% the end of this script, with `plot_beat`.

%% Data and R-peaks
% 10 s of the 15-lead PTB record, converted to mV with the ADC gains of the record. The baseline is
% removed with a 0.75 s median filter followed by a 0.9 s moving average (windows longer than the
% QRS complex and the T wave, so these are not distorted), and the R-peaks of lead II are detected
% with an expected heart rate of 70 beats per minute.
rec = load('ecg_0010.mat');
fs = rec.fs;
ecg = (rec.data(:, 10*fs + 1 : 20*fs) - rec.adc_zero') ./ rec.adc_gain';
ecg = ecg - baseline_sliding_window(baseline_sliding_window(ecg, round(0.75*fs), 'md'), round(0.9*fs), 'mn');
ch = 2; % lead II
x = ecg(ch, :);
tst = (0 : length(x) - 1) / fs;
[~, rpeaks] = peak_det_amp_threshold(x, 70/60/fs, .6, 2, 'MEDIAN');
fprintf('%d beats, sampling frequency %g Hz\n', length(rpeaks), fs);
yl = [min(x) max(x)] + [-0.1 0.1] * (max(x) - min(x)); % amplitude axis of the lead II figures

%% Segments of interest
% The kernels are fitted inside a segment of interest of each wave (s, relative to the R-peak). The
% fixed segments are 80 to 20 ms before the R-peak (Q wave) and 100 to 500 ms after it (T wave);
% `ecg_waves_soi_rr` adapts the segments to the RR intervals and `ecg_waves_soi_k` places them
% between knots of the beat.
soi_fixed = struct('q', [-0.080, -0.020], 't', [0.1, 0.5]);
[~, Q, ~, ~, T] = ecg_waves_soi_rr(x, rpeaks, true);
soi_rr = struct('q', Q(:, [1 3]) / fs, 't', T(:, [1 3]) / fs);
[~, Q, ~, ~, T] = ecg_waves_soi_k(x, rpeaks, true);
soi_k = struct('q', Q(:, [1 3]) / fs, 't', T(:, [1 3]) / fs);
fprintf('Median T segment (s): RR-based [%.3f %.3f], knot-based [%.3f %.3f]\n', ...
    median(soi_rr.t, 1, 'omitnan'), median(soi_k.t, 1, 'omitnan'));

%% QT intervals with the three segment choices
% `qt_int_gaus_fit` fits the kernels in the segments chosen by its `soi_method`: `'fixed'`,
% `'rr'` (`ecg_waves_soi_rr`) or `'knots'` (`ecg_waves_soi_k`), the segments of the previous cell.
qt_fixed = qt_int_gaus_fit(x, fs, 'fixed', rpeaks, 3, 3);
qt_rr = qt_int_gaus_fit(x, fs, 'rr', rpeaks, 3, 3);
qt_knots = qt_int_gaus_fit(x, fs, 'knots', rpeaks, 3, 3);
fprintf('Median QT (ms): fixed %.1f, RR-based %.1f, knot-based %.1f\n', ...
    1000 * median(qt_fixed, 'omitnan'), 1000 * median(qt_rr, 'omitnan'), 1000 * median(qt_knots, 'omitnan'));

%% Maximum likelihood fit
% One kernel per wave, fitted by least squares in the fixed segments.
%
% **Figure: the ML Q onsets and T offsets on the whole record.** Each shaded span is the QT
% interval of one beat; the boundaries fall at the same place on every beat.
[ml_params, ~, soi_ml, wave_ml, qt_ml] = qt_params_gaus_fit_cl(x, fs, rpeaks, [], soi_fixed, [], [], 3);
q_on = rpeaks + floor(fs * wave_ml.q(1, :));
t_off = rpeaks + floor(fs * wave_ml.t(2, :));
figure('Position', [100 100 1400 350]);
hold on;
for j = 1 : length(rpeaks)
    patch(tst([q_on(j) t_off(j) t_off(j) q_on(j)]), yl([1 1 2 2]), [1 0.5 0], 'FaceAlpha', 0.2, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
end
plot(tst, x, 'k', 'LineWidth', 0.8);
plot(tst(q_on), x(q_on), 'g>', 'MarkerFaceColor', 'g');
plot(tst(t_off), x(t_off), 'r<', 'MarkerFaceColor', 'r');
ylim(yl);
xlabel('time (s)'); ylabel('amplitude (mV)'); title('ML QT intervals (shaded) on lead II');
legend('lead II', 'Q onset', 'T offset', 'Location', 'northeast'); grid on;

%% Gaussian kernels on the best and the worst fitted beats
% **Figure: the Gaussian kernels on the best and the worst fitted beats.** The kernels (red) are
% drawn on their local levels over their segments of interest (shaded); the dashed lines are the Q
% onset and the T offset (kernel center $\mp 3$ widths). Even on the worst fitted beat the T kernel
% follows the T wave and the T offset sits where the wave returns to the baseline.
r2_ml = zeros(1, length(rpeaks));
for j = 1 : length(rpeaks)
    r = rpeaks(j);
    [lq, lt] = wave_levels(x, fs, r, soi_ml.q(j, :));
    r2_ml(j) = min(fit_r2(x, fs, r, soi_ml.q(j, :), ml_params.q(:, j), lq), ...
                   fit_r2(x, fs, r, soi_ml.t(j, :), ml_params.t(:, j), lt));
end
fprintf('Fit quality R^2 (lower of the Q and T fits) of each beat: %s\n', mat2str(round(r2_ml, 2)));
twin = floor(-0.15 * fs) : ceil(0.55 * fs); % 150 ms before to 550 ms after the R-peak
[~, jbest] = max(r2_ml);
[~, jworst] = min(r2_ml);
jsel = [jbest, jworst];
names = {'best', 'worst'};
figure('Position', [100 100 1400 450]);
for k = 1 : 2
    ax = subplot(1, 2, k); hold on;
    j = jsel(k);
    r = rpeaks(j);
    for w = {'q', 't'}
        s = soi_ml.(w{1})(j, :);
        patch(1000 * s([1 2 2 1]), yl([1 1 2 2]), 0.9 * [1 1 1], 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    plot(1000 * twin / fs, x(r + twin), 'k');
    plot_beat(ax, x, fs, r, ml_params, soi_ml, wave_ml, j, [0.84 0.15 0.16]);
    ylim(yl); xlim(1000 * twin([1 end]) / fs);
    title(sprintf('%s fitted beat (%d of %d): R^2 = %.2f, QT = %.0f ms', names{k}, j, length(rpeaks), ...
        r2_ml(j), 1000 * qt_ml(j)));
    xlabel('time from the R-peak (ms)'); grid on;
    if k == 1
        ylabel('amplitude (mV)'); legend('lead II', 'Gaussian kernels', 'Location', 'northeast');
    end
end

%% Bayesian fit of a noisy ECG
% White noise is added at an SNR of 400 (as a power ratio, 26 dB), and the kernels are fitted as
% maximum a posteriori estimates, with the mean and covariance of the ML estimates of all the beats
% as the prior.
var_noise = var(x) / 400;
rng(1); % noise seed
xn = x + sqrt(var_noise) * randn(size(x));
pr_mu.q = mean(ml_params.q, 2, 'omitnan');
pr_cov.q = cov(ml_params.q', 'omitrows');
pr_mu.t = mean(ml_params.t, 2, 'omitnan');
pr_cov.t = cov(ml_params.t', 'omitrows');
[bys_params, ~, soi_bys, wave_bys, qt_bys] = qt_params_gaus_fit_cl(xn, fs, rpeaks, [], soi_ml, [], [], 3, ...
    pr_mu, pr_cov, var_noise);
fprintf('Median QT (ms): ML %.1f, Bayesian (noisy ECG) %.1f\n', ...
    1000 * median(qt_ml, 'omitnan'), 1000 * median(qt_bys, 'omitnan'));

%% The prior as the noise grows
% The same comparison at lower SNRs: the RMS difference between the QT of the noisy ECG and the ML
% QT of the clean ECG, for ML (no prior) and Bayesian fits, and the number of beats whose ML QT is
% more than 50 ms off. Each SNR uses the same noise seed.
snr_db = [26, 20, 15, 10];
err = zeros(2, length(snr_db));
for i = 1 : length(snr_db)
    v = var(x) / 10^(snr_db(i) / 10);
    rng(1);
    xs = x + sqrt(v) * randn(size(x));
    [ml_s, ~, ~, wave_mls, qt_mls] = qt_params_gaus_fit_cl(xs, fs, rpeaks, [], soi_fixed, [], [], 3);
    [bys_s, ~, ~, wave_bys_s, qt_bys_s] = qt_params_gaus_fit_cl(xs, fs, rpeaks, [], soi_ml, [], [], 3, ...
        pr_mu, pr_cov, v);
    err(:, i) = [sqrt(mean((1000 * (qt_mls - qt_ml)).^2, 'omitnan')); ...
                 sqrt(mean((1000 * (qt_bys_s - qt_ml)).^2, 'omitnan'))];
    fprintf('SNR %d dB: RMS QT difference ML %.1f ms, Bayesian %.1f ms; ML fits more than 50 ms off: %d of %d beats\n', ...
        snr_db(i), err(1, i), err(2, i), sum(abs(qt_mls - qt_ml) > 0.05), length(rpeaks));
end

%% QT error against the SNR
% **Figure: the QT error against the SNR (logarithmic scale).** Without a prior, the ML error grows
% by one to two orders of magnitude as the SNR falls to 10 dB: on some beats the unbounded Q kernel
% drifts out of its segment and the QT is off by tens to hundreds of ms. The Bayesian fits stay
% within a few ms of the clean-ECG QT. The failing beats and their errors differ between MATLAB and
% Python: the noise draws agree only statistically, and the two least-squares solvers (lsqnonlin,
% least_squares) end at different points on these ill-posed fits (see the help of
% `qt_params_gaus_fit_cl`).
figure('Position', [100 100 800 450]);
semilogy(snr_db, err(1, :), 'o-', snr_db, err(2, :), 's-');
set(gca, 'XDir', 'reverse');
xlabel('SNR (dB)'); ylabel('RMS QT difference to the clean ECG (ms)');
title('QT of the noisy lead II, ML against Bayesian fits');
legend('ML (no prior)', 'Bayesian (prior: ML fits of the clean ECG)'); grid on;

%% The worst ML beat at 10 dB SNR
% **Figure: the worst ML beat at 10 dB SNR.** Inside the Q segment, the ML Q kernel (orange) of the
% noisy ECG (grey) looks like a good fit, but it is the tail of a kernel centered far outside the
% segment (printed below): its Q onset (center minus 3 widths) is off the axis and the QT is
% meaningless. The Bayesian kernels (red) stay on the Q and T waves found by the ML fit of the clean
% ECG (blue). Bounds on the kernel centers (the `lb` and `ub` inputs) are the other remedy.
[~, j] = max(abs(qt_mls - qt_ml));
r = rpeaks(j);
fprintf('Beat %d, ML Q kernel of the noisy ECG: center %.0f ms, width %.0f ms from the R-peak (segment of interest: -80 to -20 ms)\n', ...
    j, 1000 * ml_s.q(3, j), 1000 * ml_s.q(2, j));
figure('Position', [100 100 1400 450]);
ax = gca; hold on;
h0 = plot(1000 * twin / fs, xs(r + twin), 'Color', 0.6 * [1 1 1], 'LineWidth', 0.8);
h1 = plot_beat(ax, x, fs, r, ml_params, soi_ml, wave_ml, j, [0.12 0.47 0.71]);
h2 = plot_beat(ax, xs, fs, r, ml_s, soi_ml, wave_mls, j, [1 0.5 0.05]);
h3 = plot_beat(ax, xs, fs, r, bys_s, soi_ml, wave_bys_s, j, [0.84 0.15 0.16]);
xlim(1000 * twin([1 end]) / fs);
xlabel('time from the R-peak (ms)'); ylabel('amplitude (mV)');
title(sprintf('beat %d: QT %.0f ms (clean), %.0f ms (ML, noisy), %.0f ms (Bayesian, noisy)', ...
    j, 1000 * qt_ml(j), 1000 * qt_mls(j), 1000 * qt_bys_s(j)));
legend([h0, h1, h2, h3], 'noisy lead II (10 dB)', 'ML, clean ECG', 'ML, noisy ECG', ...
    'Bayesian, noisy ECG', 'Location', 'northeast'); grid on;

%% QT of every beat of lead II
% **Figure: the QT of every beat of lead II.** The three segment choices and the Bayesian fit of
% the noisy ECG (26 dB) give QTs within a few ms of each other, beat by beat: on this regular rhythm
% the RR-based and knot-based segments are close to the fixed ones.
figure('Position', [100 100 1400 400]);
plot(tst(rpeaks), 1000 * qt_fixed, 'o-', tst(rpeaks), 1000 * qt_rr, 's-', tst(rpeaks), 1000 * qt_knots, '^-', ...
    tst(rpeaks), 1000 * qt_bys, 'x--');
xlabel('time of the R-peak (s)'); ylabel('QT interval (ms)'); title('QT interval of every beat of lead II');
legend('fixed segments (ML)', 'RR-based segments', 'knot-based segments', 'Bayesian, noisy ECG (26 dB)', ...
    'NumColumns', 2); grid on;

%% Fit quality and QT in every lead
% The ML fits of all the leads, with the R-peaks of lead II (the leads are simultaneous). A QT can
% be wrong for two reasons: a poor fit (low $R^2$: a flat, biphasic or notched wave that one kernel
% does not describe) or a negative fitted width (the model depends on the width only through its
% square, so the onset and offset are swapped and the QT is shortened; see the help of
% `qt_params_gaus_fit_cl`).
%
% **Figure: the QT against the fit quality of every beat and lead.** The beats with $R^2 \ge 0.9$
% and positive widths cluster around 400 ms (median and median absolute deviation printed below);
% the negative widths (crosses) shorten the QT by tens of ms, and the poor fits scatter the QT over
% hundreds of ms.
[P, ~, S, ~, QT] = qt_params_gaus_fit_cl(ecg, fs, rpeaks, [], soi_fixed, [], [], 3);
QT = squeeze(QT); % beats x leads
num_ch = size(ecg, 1);
r2_all = nan(size(QT));
for c = 1 : num_ch
    for j = 1 : length(rpeaks)
        r = rpeaks(j);
        [lq, lt] = wave_levels(ecg(c, :), fs, r, S.q(j, :));
        r2_all(j, c) = min(fit_r2(ecg(c, :), fs, r, S.q(j, :), P.q(:, j, c), lq), ...
                           fit_r2(ecg(c, :), fs, r, S.t(j, :), P.t(:, j, c), lt));
    end
end
neg = squeeze(P.q(2, :, :) < 0 | P.t(2, :, :) < 0); % beats x leads with a negative fitted width
good = r2_all >= 0.9 & ~neg;
fprintf(['%d of %d beat-leads are well fitted (R^2 >= 0.9, positive widths): median QT %.0f ms, ' ...
    'median absolute deviation %.0f ms; %d have a negative width\n'], nnz(good), numel(good), ...
    1000 * median(QT(good)), 1000 * median(abs(QT(good) - median(QT(good)))), nnz(neg));
figure('Position', [100 100 1000 500]);
plot(r2_all(~neg), 1000 * QT(~neg), 'o', r2_all(neg), 1000 * QT(neg), 'rx');
xline(0.9, 'k:');
xlim([-0.5 1.02]); ylim([0 700]);
xlabel('fit quality R^2 (lower of the Q and T fits)'); ylabel('QT interval (ms)');
title('QT against fit quality, every beat of the 15 leads (axes limited)');
legend('positive widths', 'a negative width', 'R^2 = 0.9', 'Location', 'southwest'); grid on;

%% QT intervals of all leads
% `qt_analysis_gaussian_fit` repeats the analysis lead by lead (its own baseline removal and R-peak
% detection), with ML fits and Bayesian fits (noise variance of the 26 dB case; prior from the ML
% fits of the same lead).
%
% **Figure: the ML and Bayesian QT of every beat, by lead.** The QT is a property of the lead as
% much as of the heart: the leads with large, well-defined Q and T waves (II, aVF, V5, V6 and the
% Frank leads) give tight distributions near 400 ms, while the leads with small or biphasic waves
% (I, aVL, V1, V3, V4) spread widely or are biased. The prior narrows some distributions but cannot
% correct a lead whose waves one kernel does not describe. A multilead QT should therefore come
% from the well-fitted leads, not from any single lead. The axis is limited to 300-500 ms: a few
% outliers, and lead V2, whose T wave is not captured, are off the axis.
[qt_ml_leads, qt_bys_leads] = qt_analysis_gaussian_fit(ecg, fs, soi_fixed, var_noise);
figure('Position', [100 100 1400 800]);
qts = {qt_ml_leads, qt_bys_leads};
ttl = {'ML', 'Bayesian'};
for k = 1 : 2
    subplot(2, 1, k);
    box_whisker(cellfun(@(v) 1000 * v(:), qts{k}, 'UniformOutput', false), strsplit(rec.channel_names, ','), ...
        0.5); % base MATLAB (local function below)
    h = yline(1000 * median(qt_ml, 'omitnan'), 'r:');
    ylim([300 500]); ylabel('QT interval (ms)'); title([ttl{k} ' QT interval of every beat, by lead']); grid on;
    if k == 1, legend(h, 'median ML QT of lead II', 'Location', 'northeast'); end
end
xlabel('lead');

function [lq, lt] = wave_levels(x, fs, r, soi_q)
% Isoelectric (Q) and ST (T) levels of the beat at R-peak sample r, as in qt_params_gaus_fit_cl.
q_on = floor(soi_q(1) * fs);
iq = min(max(r + (q_on - floor(0.04 * fs) : q_on), 1), length(x));
it = r + (floor(0.04 * fs) : floor(0.1 * fs));
lq = mean(x(iq));
lt = mean(x(it));
end

function r2 = fit_r2(x, fs, r, seg, par, level)
% Fraction of the variance of segment seg (s from the R-peak) explained by the kernel par.
k = floor(seg(1) * fs) : ceil(seg(2) * fs);
y = x(r + k) - level;
m = gaus_val(k / fs, par);
r2 = 1 - sum((y(:) - m(:)).^2) / sum((y - mean(y)).^2);
end

function h = plot_beat(ax, x, fs, r, params, soi, wave, j, color)
% Kernels of beat j (drawn on their local levels) and its Q onset and T offset, in ms from the R-peak.
[lq, lt] = wave_levels(x, fs, r, soi.q(j, :));
tq = soi.q(j, 1) : 1/fs : soi.q(j, 2);
tt = soi.t(j, 1) : 1/fs : soi.t(j, 2);
h = plot(ax, 1000 * tq, lq + gaus_val(tq, params.q(:, j)), 'Color', color, 'LineWidth', 2);
plot(ax, 1000 * tt, lt + gaus_val(tt, params.t(:, j)), 'Color', color, 'LineWidth', 2, 'HandleVisibility', 'off');
for b = [wave.q(1, j), wave.t(2, j)]
    xline(ax, 1000 * b, '--', 'Color', color, 'HandleVisibility', 'off');
end
end


function box_whisker(groups, labels, width)
% Box-and-whisker plot in base MATLAB (boxplot needs the Statistics and Machine Learning Toolbox), as
% matplotlib's boxplot of the Python twin: one box per cell of groups at x = 1, 2, ..., from the first to the
% third quartile (numpy's linear percentiles, np_percentile) with the median (red), whiskers to the most
% extreme values within 1.5 interquartile ranges of the box, and the values beyond them (+). NaN are ignored.
hold on
for k = 1 : numel(groups)
    v = groups{k}(:);
    v = v(isfinite(v));
    if isempty(v), continue; end
    q = np_percentile(v, [25 50 75]);
    lo = min(v(v >= q(1) - 1.5*(q(3) - q(1))));
    hi = max(v(v <= q(3) + 1.5*(q(3) - q(1))));
    style = {'HandleVisibility', 'off'};
    plot(k + width/2*[-1 1 1 -1 -1], q([1 1 3 3 1]), 'b', style{:});
    plot(k + width/2*[-1 1], q([2 2]), 'r', 'LineWidth', 1.5, style{:});
    plot([k k], [q(3) hi], 'k--', [k k], [lo q(1)], 'k--', style{:});
    plot(k + width/4*[-1 1], [hi hi], 'k', k + width/4*[-1 1], [lo lo], 'k', style{:});
    out = v(v < lo | v > hi);
    plot(k*ones(size(out)), out, 'r+', style{:});
end
xlim([0.5, numel(groups) + 0.5]);
xticks(1 : numel(groups)); xticklabels(labels);
end
