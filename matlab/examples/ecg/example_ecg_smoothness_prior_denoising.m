% example_ecg_smoothness_prior_denoising - ECG denoising with smoothness
%   priors: LTI, segment-wise, adaptive, recursive and Kalman smoothers.
%
% Revision History:
%   2026: First release. Python twin:
%       python/examples/ecg/example_ecg_smoothness_prior_denoising.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% ECG denoising with smoothness priors: LTI, segment-wise, adaptive, recursive and Kalman smoothers
% A smoothness prior assumes that the clean ECG has a small second-order difference: the estimate y of
% a noisy ECG x minimizes ||x - y||^2 + lambda * ||D y||^2, with D the second-order difference. This is
% the Whittaker smoother, a Tikhonov (ridge) regularization of the identity: the smoothness factor
% lambda trades the fidelity to the data (small lambda) against the smoothness of the output (large
% lambda). The OSET smoothers solve this problem in different ways:
%
% * `ecg_den_lti_smoother`: the whole signal at once, as the linear time-invariant filter
%   1 / (1 + lambda * |D(e^jw)|^2) (zero phase);
% * `ecg_den_seg_wise_smoother`: segment by segment (small linear systems), with a second round on
%   shifted segments that corrects the segment borders;
% * `ecg_den_seg_wise_smoother_adaptive`: segment by segment, with a smoothness factor chosen for
%   each segment by `optimal_smoothness_factor` (here from the known noise variance);
% * `ecg_den_seg_wise_smoother_filtfilt`: the same segment-wise solution, and its approximation by a
%   recursive forward-backward filter (streaming friendly);
% * `ecg_den_smoothness_priors_kf`: the stochastic counterpart, a Kalman filter and smoother of a
%   second-order random walk, whose steady-state smoother equals the LTI smoother with
%   lambda = R / Q (observation over driving noise variance).
%
% `optimal_smoothness_factor` is also called directly on one segment, and `findknots` places the
% knots (turning points) of one beat, which can serve as segment borders.
%
% What to look for: lambda sets the cut-off frequency of the smoother (its frequency response); too
% small a lambda leaves the noise, too large a lambda flattens the QRS complex, and the output SNR
% peaks in between; the smoothers with the same lambda give the same output to a few microvolts; the
% adaptive smoother chooses a different factor in every segment, from its content and the noise
% level. Try a lower input SNR, or another lead.
%
% References: E. T. Whittaker, "On a new method of graduation," Proc. Edinburgh Math. Soc., 41:63-75,
% 1922, doi:10.1017/S0013091500077853. P. H. C. Eilers, "A perfect smoother," Anal. Chem.,
% 75(14):3631-3636, 2003, doi:10.1021/ac034173t. R. Sameni, "Online filtering using piecewise
% smoothness priors: Application to normal and abnormal electrocardiogram denoising," Signal
% Processing, 133:52-63, 2017, doi:10.1016/j.sigpro.2016.10.019.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data: 8 s of lead II with white noise at 10 dB SNR
% Record ecg_0011 (PTB Diagnostic ECG Database, 1000 Hz, in mV), lead II. The baseline is removed by
% subtracting a zero-phase lowpass at 0.7 Hz (below the heart rate, about 60 beats per minute).
% Uniform white noise (rand after rng(0), the same numbers in MATLAB and Python) is scaled to an
% SNR of 10 dB, a typical level of an ambulatory recording. The baseline-corrected recording is the
% reference of every SNR below (it is itself nearly noise-free).
rec = load('ecg_0011.mat');
fs = rec.fs;
lead = 2; % lead II (1-based; 1 in Python)
duration = 8.0; % s: about eight beats, quick to run
s = rec.data(lead, 1 : round(duration*fs));
s = s - lp_filter_zero_phase(s, 0.7/fs); % 0.7 Hz: below the heart rate
snr_in = 10.0; % dB
rng(0);
noise = rand(1, length(s)) - 0.5;
noise = noise * std(s)/std(noise) * 10^(-snr_in/20);
noise_var = var(noise, 1); % mV^2, the known noise variance
x = s + noise;
t = (0 : length(x) - 1)/fs;
snr = @(y) 10*log10(sum(s.^2)/sum((y(:)' - s).^2));
fprintf('fs = %g Hz, %d samples, noise variance %.4g mV^2, input SNR %.2f dB\n', fs, length(x), noise_var, snr(x));

%% What lambda means: the frequency response of the LTI smoother
% On a long signal the minimizer is the zero-phase filter H(f) = 1 / (1 + lambda * (2 - 2 cos w)^2),
% w = 2 pi f / fs. Its gain is 1 at DC and falls as f^-4 above the cut-off; for large lambda the
% half-amplitude frequency (H = 1/2) is close to w = lambda^(-1/4), and the half-power frequency
% (H^2 = 1/2) is close to w = ((sqrt(2) - 1) / lambda)^(1/4), about 0.8 times lower. Each factor 10
% of lambda lowers the cut-off by 10^(1/4) = 1.8. What to look for: lambda = 100 (thick curve) keeps
% the ECG band up to about 40 Hz (half power; half amplitude at about 50 Hz) and attenuates the white
% noise above it.
f = linspace(0, fs/2, 2001); % Hz
w = 2*pi*f/fs; % rad/sample
lam_list = [1 10 100 1e3 1e4 1e5]; % smoothness factors of the sweeps (dimensionless)
half_power_hz = @(lam_) acos(1 - sqrt((sqrt(2) - 1)./lam_)/2)*fs/(2*pi); % half-power frequency (Hz)
% one colour per lambda, dark to light (matplotlib's viridis at 0 to 0.9, as in the Python twin)
lam_colors = [0.267 0.005 0.329; 0.262 0.242 0.521; 0.179 0.434 0.557; 0.120 0.604 0.541; 0.304 0.765 0.420;
    0.741 0.873 0.150];
figure('Position', [50 50 1100 450]);
labels = {};
hl = gobjects(1, numel(lam_list));
for k = 1 : numel(lam_list)
    h = 1./(1 + lam_list(k)*(2 - 2*cos(w)).^2);
    hl(k) = semilogx(f(2 : end), 20*log10(h(2 : end)), 'Color', lam_colors(k, :), 'LineWidth', 1.2 + 1.8*(lam_list(k) == 100));
    hold on;
    plot(half_power_hz(lam_list(k)), -10*log10(2), 'o', 'Color', lam_colors(k, :), 'MarkerFaceColor', lam_colors(k, :));
    labels{end+1} = sprintf('lambda = %g: half power at %.0f Hz', lam_list(k), half_power_hz(lam_list(k))); %#ok<SAGROW>
end
yline(-10*log10(2), 'k--');
text(1.2, -6.5, 'half power (-3 dB)', 'FontSize', 9);
ylim([-60 3]); xlim([1 fs/2]); grid on;
title('A larger lambda lowers the cut-off frequency of the smoother (factor 1.8 per decade)');
xlabel('frequency (Hz)'); ylabel('gain |H(f)| (dB)');
legend(hl, labels, 'Location', 'eastoutside', 'FontSize', 8);

% The dots mark the half-power frequency of each factor: from about 130 Hz (lambda = 1) down to
% about 7 Hz (lambda = 100 000), where even the QRS complex (energy up to about 40 Hz) is cut.
%% Smoothers with a fixed smoothness factor
% lambda = 100 for the second-order difference (half power at about 40 Hz).
% `ecg_den_seg_wise_smoother` penalizes lambda_^2 * ||D y||^2 (its factor enters squared), so it is
% given sqrt(100) = 10 to solve the same problem, on segments of 200 samples (200 ms, a few segments
% per beat) with 3 guard samples on each side. `ecg_den_seg_wise_smoother_filtfilt` uses
% lambda = 100 (mode 0) on segments of 300 samples (300 ms). The Kalman smoother uses the known noise
% variance R and Q = R / lambda, its fixed-R mode (gamma = 1) and no adaptation of Q (the adaptation
% window, 100 samples, is then unused); X0 and P0 are left to their defaults (a constant signal equal
% to the first sample, and a large initial covariance).
%
% The figure zooms on two beats. What to look for: the LTI output (red) follows the recording through
% the P wave, the QRS complex and the T wave; only the R peak is slightly lower.
lam = 100.0; % smoothness factor (dimensionless): half power at about 40 Hz at 1000 Hz
diff_order = 2; % second-order difference
seg_len = 200; % samples (200 ms) per segment of ecg_den_seg_wise_smoother
guard = 3; % guard samples on each side of the second-round segments
knots_len = 300; % samples (300 ms) per segment of the segment-wise smoothers with knots

names = {}; outs = {};
names{end+1} = 'ecg_den_lti_smoother'; outs{end+1} = ecg_den_lti_smoother(x, diff_order, lam, 0);
names{end+1} = 'ecg_den_seg_wise_smoother';
outs{end+1} = ecg_den_seg_wise_smoother(x, diff_order, seg_len, sqrt(lam), guard, guard, false, false);
[s1, s2, s3] = ecg_den_seg_wise_smoother_filtfilt(x, lam, 0, diff_order, knots_len);
names{end+1} = 'seg_wise_filtfilt (matrix)'; outs{end+1} = s2;
names{end+1} = 'seg_wise_filtfilt (recursive)'; outs{end+1} = s3;
[~, kf] = ecg_den_smoothness_priors_kf(x, diff_order, noise_var, noise_var/lam, 1, false, 100, [], []);
names{end+1} = 'ecg_den_smoothness_priors_kf'; outs{end+1} = kf;
for k = 1 : numel(names)
    fprintf('%-30s output SNR %6.2f dB\n', names{k}, snr(outs{k}));
end

zoom = [1.4 3.4]; % s: two beats
y_lti = outs{1}(:)';
figure('Position', [50 50 1400 450]);
plot(t, x, 'Color', [0.7 0.7 0.7], 'LineWidth', 0.6); hold on;
plot(t, s, 'k', 'LineWidth', 1);
plot(t, y_lti, 'r', 'LineWidth', 1.2);
xlim(zoom); grid on;
title('lambda = 100 removes most of the white noise and keeps the P, QRS and T waves');
xlabel('time (s)'); ylabel('lead II (mV)');
legend(sprintf('noisy (%.1f dB)', snr(x)), 'original recording (reference)', ...
    sprintf('ecg_den_lti_smoother, lambda = 100 (%.1f dB)', snr(y_lti)), ...
    'Location', 'eastoutside', 'Interpreter', 'none', 'FontSize', 8);

% The output SNR rises from 10 dB to about 20 dB; the remaining error is the noise inside the
% passband (below about 40 Hz), which no smoother of this kind can separate from the ECG.
%% Five implementations, one solution
% The four other fixed-lambda smoothers solve the same problem by segments, by recursion or by a
% Kalman smoother. Rather than overlaying five nearly identical curves, the figure shows the absolute
% difference of each from the LTI output, in microvolts on a log scale (floored at 1e-4 uV), over the
% whole 8 s; the dotted lines are the borders of the 300 ms segments. What to look for: the three
% exact solvers (segment-wise, segment-wise matrix and Kalman smoother) coincide with the LTI output
% to far below a microvolt except in the first and last samples of the record, where the LTI filter
% and the exact solutions treat the ends differently; the recursive approximation has short transients at its
% segment borders (up to a few tenths of a millivolt).
figure('Position', [50 50 1400 450]);
colororder(gcf, line_colors);
labels = {};
for k = 2 : numel(names)
    d = 1000*abs(outs{k}(:)' - y_lti); % uV
    fprintf('%-30s |difference from LTI| (0.5 to 7.5 s): max %.3g uV\n', names{k}, max(d(501 : 7500)));
    semilogy(t, max(d, 1e-4), 'LineWidth', 0.8); hold on;
    labels{end+1} = sprintf('%s (%.2f dB)', names{k}, snr(outs{k})); %#ok<SAGROW>
end
for tb = (knots_len : knots_len : length(x) - 1)/fs
    xline(tb, ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
end
title(['Three exact solvers match the LTI output; the recursive approximation has transients at its ' ...
    'segment borders']);
xlabel('time (s)'); ylabel('|difference from LTI output| (uV)');
xlim([t(1) t(end)]); ylim([1e-4 1e3]); grid on;
legend(labels, 'Location', 'eastoutside', 'Interpreter', 'none', 'FontSize', 8);

% With the same lambda the five outputs have the same SNR to about 0.2 dB: the choice between them is
% one of computation (whole signal, segments, streaming, Kalman), not of result; the recursive
% approximation trades a small error at the segment borders for a streaming implementation.
%% Choosing lambda: its effect on the QRS complex
% The LTI smoother is run for lambda from 1 to 100 000 (one per decade), and the figure zooms on one
% QRS complex (200 ms). What to look for: a small lambda leaves the noise on the QRS; a large lambda
% lowers and widens the R peak and fills the S wave.
qrs = [1.60 1.80]; % s: one QRS complex, with its onset and the ST segment
figure('Position', [50 50 1400 450]);
plot(t, x, 'Color', [0.75 0.75 0.75], 'LineWidth', 0.8); hold on;
plot(t, s, 'k', 'LineWidth', 2);
labels = {'noisy', 'original recording'};
for k = 1 : numel(lam_list)
    plot(t, ecg_den_lti_smoother(x, diff_order, lam_list(k), 0), 'Color', lam_colors(k, :), 'LineWidth', 1.2);
    labels{end+1} = sprintf('lambda = %g', lam_list(k)); %#ok<SAGROW>
end
xlim(qrs); grid on;
title('Too small a lambda keeps the noise; too large a lambda flattens and widens the R peak');
xlabel('time (s)'); ylabel('lead II (mV)');
legend(labels, 'Location', 'eastoutside', 'FontSize', 8);

% lambda = 1 to 100 track the R peak; from lambda = 1000 on, the R peak loses a visible part of its
% amplitude.
%% Choosing lambda: the output SNR
% The same smoother is swept finely (four values per decade, from 0.1 to 10^6) and the output SNR is
% plotted against lambda. What to look for: the SNR has a maximum at an intermediate lambda, and falls
% on both sides (noise left on one side, ECG removed on the other).
lam_sweep = 10.^(-1 : 0.25 : 6); % dimensionless: 0.1 to 10^6, four points per decade
snr_sweep = zeros(size(lam_sweep));
for k = 1 : numel(lam_sweep)
    snr_sweep(k) = snr(ecg_den_lti_smoother(x, diff_order, lam_sweep(k), 0));
end
[~, best] = max(snr_sweep);
fprintf('best lambda of the sweep %.3g: output SNR %.2f dB (lambda = 100: %.2f dB)\n', lam_sweep(best), ...
    snr_sweep(best), snr(y_lti));
figure('Position', [50 50 1000 450]);
colororder(gcf, line_colors);
semilogx(lam_sweep, snr_sweep, 'o-'); hold on;
yline(snr_in, 'k--');
plot(lam, snr(y_lti), 'rs', 'MarkerSize', 9, 'MarkerFaceColor', 'r');
plot(lam_sweep(best), snr_sweep(best), 'gp', 'MarkerSize', 14, 'MarkerFaceColor', 'g');
grid on;
title('The output SNR peaks at an intermediate lambda');
xlabel('smoothness factor lambda (dimensionless)'); ylabel('output SNR (dB)');
legend('ecg_den_lti_smoother', sprintf('input SNR (%g dB)', snr_in), sprintf('lambda = 100 (%.1f dB)', snr(y_lti)), ...
    sprintf('best lambda = %.3g (%.1f dB)', lam_sweep(best), snr_sweep(best)), 'Location', 'south', ...
    'Interpreter', 'none', 'FontSize', 8);

% The curve is flat near its maximum: the choice of lambda is not critical within a decade, but a
% wrong order of magnitude costs several dB. On a real recording the clean ECG is unknown, so lambda
% is chosen from the data: the adaptive smoother below and `optimal_smoothness_factor` do it from
% the noise variance.
%% Adaptive smoother: one smoothness factor per segment
% Mode 3 of `ecg_den_seg_wise_smoother_adaptive` chooses, in each 300-sample segment, the factor
% for which the residual ||x - y||^2 equals the number of samples times the noise variance (the
% discrepancy principle); here the noise variance is known. What to look for: the factor (blue,
% log scale) is lowest in the segments that hold a QRS complex (the signal varies fast, so little
% smoothing fits the noise budget) and up to 10^5 or more in the flat segments between beats. A
% segment where even the maximal smoothing (a straight line, for the second-order difference) leaves
% less residual than the noise budget gets lambda = Inf, drawn at the top of the axis (dashed).
[~, y_adapt, ~, lambdas] = ecg_den_seg_wise_smoother_adaptive(x, noise_var, 3, diff_order, knots_len);
fprintf('seg_wise_smoother_adaptive output SNR %6.2f dB\n', snr(y_adapt));
fprintf('adaptive factors per sample: min %.3g, median %.3g, max %.3g\n', min(lambdas(:)), median(lambdas(:)), ...
    max(lambdas(:)));

lam_top = 1e7; % where lambda = Inf is drawn (above every finite factor here)
lam_fin = lambdas; lam_fin(isinf(lambdas)) = NaN;
lam_inf = NaN(size(lambdas)); lam_inf(isinf(lambdas)) = lam_top;
figure('Position', [50 50 1400 450]);
yyaxis right; plot(t, x, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.5); ylabel('noisy lead II (mV)');
ax = gca; ax.YColor = [0.4 0.4 0.4];
yyaxis left; semilogy(t, lam_fin, 'b-', 'LineWidth', 1.5); hold on;
semilogy(t, lam_inf, 'b--', 'LineWidth', 2.5);
ylim([30 3*lam_top]); ylabel('lambda (dimensionless)'); ax.YColor = 'b';
text(t(find(isinf(lambdas), 1)), 1.6*lam_top, 'lambda = Inf', 'Color', 'b', 'FontSize', 9);
xlim([t(1) t(end)]); grid on; xlabel('time (s)');
title(sprintf(['The adaptive smoother picks a low lambda on the QRS complexes and a high one between beats ' ...
    '(output %.1f dB)'], snr(y_adapt)));

% The adaptive smoother needs no clean reference, only the noise variance, and its output SNR
% (printed, about 20.2 dB) is slightly above that of the best fixed lambda of the sweep: smoothing
% the flat segments more and the QRS complexes less is better than one compromise for all.
%% The smoothness factor of one segment (optimal_smoothness_factor)
% In an orthonormal DCT basis the second-order difference is (nearly) diagonal, with the singular
% values ss = 2 - 2 cos(pi k / N), so the costs of any lambda are closed-form sums and the smoothed
% segment is y = IDCT(DCT(x) / (1 + lambda ss^2)). The segment is 400 samples (400 ms, one QRS
% complex and the start of the T wave); bisection accuracy 1e-6 with at most 100 iterations;
% forgetting factor 1 (a single segment: no memory of a previous one, whose factor is set to Inf).
% Mode 3 returns the discrepancy factor (fidelity cost per sample equal to the noise variance);
% mode 7 starts from it, sweeps gamma = 1/lambda linearly over 40 values between gamma/100 and
% 100 gamma, and keeps the point of the sweep with the smallest sum of the fidelity cost per sample
% and the smoothness cost.
%
% The figure: (left) the trade-off curve of the two costs for lambda from 0.01 to 10^7 (gray,
% computed in closed form; lambda grows from left to right), the 40 points of the mode-7 sweep
% (blue), the discrepancy factor (green, on the noise-variance line by construction) and the mode-7
% choice (red); (right) the segment smoothed with both. What to look for: the curve bends near the
% noise-variance line, the knee between fitting the noise (left branch, steep) and removing the ECG
% (right branch); both factors lie in the knee, the mode-7 one slightly towards less smoothing.
i0 = 1551; i1 = 1950; % samples: 1.55 to 1.95 s (1-based; 1550 to 1950 in Python)
seg = x(i0 : i1);
N = length(seg);
xx = dct(seg(:));
ss = 2 - 2*cos(pi*(0 : N - 1)'/N);
sweep_len = 40; % points of the mode-7 sweep
sweep_factor = 100.0; % range factor of the mode-7 sweep
lam_disc = optimal_smoothness_factor(xx, zeros(N, 1), ss, 3, noise_var, Inf, std(x, 1), 1e-6, 100, 1.0, ...
    sweep_len, sweep_factor);
[lam_lc, cc, ee, Lc, Le] = optimal_smoothness_factor(xx, zeros(N, 1), ss, 7, noise_var, Inf, std(x, 1), 1e-6, ...
    100, 1.0, sweep_len, sweep_factor);
% fidelity cost per sample (mV^2) and smoothness cost (mV^2) of one lambda on the segment
costs = @(lam_) [mean((xx - xx./(1 + lam_*ss.^2)).^2), sum((ss.*xx./(1 + lam_*ss.^2)).^2)];
lam_curve = 10.^(-2 : 0.05 : 7);
curve = zeros(numel(lam_curve), 2);
for k = 1 : numel(lam_curve)
    curve(k, :) = costs(lam_curve(k));
end
y_disc = idct(xx./(1 + lam_disc*ss.^2))';
y_lc = idct(xx./(1 + lam_lc*ss.^2))';
fprintf(['optimal_smoothness_factor: mode 3 lambda = %.4g (residual per sample %.4g mV^2, noise variance ' ...
    '%.4g mV^2), mode 7 lambda = %.4g\n'], lam_disc, mean((seg - y_disc).^2), noise_var, lam_lc);
c_disc = costs(lam_disc); c_lc = costs(lam_lc);
figure('Position', [50 50 1400 500]);
subplot(1, 2, 1);
loglog(curve(:, 1), curve(:, 2), 'Color', [0.6 0.6 0.6], 'LineWidth', 2); hold on;
loglog(Lc(:), Le(:), 'b.', 'MarkerSize', 10);
loglog(c_disc(1), c_disc(2), 'gs', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
loglog(c_lc(1), c_lc(2), 'rp', 'MarkerSize', 14, 'MarkerFaceColor', 'r');
xline(noise_var, 'k--');
grid on;
title('Fidelity against smoothness: the two choices of optimal_smoothness_factor', 'Interpreter', 'none');
xlabel('fidelity cost per sample (mV^2)'); ylabel('smoothness cost ||D y||^2 (mV^2)');
legend('lambda = 0.01 to 10^7 (closed form)', sprintf('mode-7 sweep (%d points)', sweep_len), ...
    sprintf('mode 3 (discrepancy): lambda = %.3g', lam_disc), sprintf('mode 7 (sweep minimum): lambda = %.3g', lam_lc), ...
    'noise variance', 'Location', 'southwest', 'FontSize', 8);
subplot(1, 2, 2);
plot(t(i0 : i1), seg, 'Color', [0.7 0.7 0.7]); hold on;
plot(t(i0 : i1), s(i0 : i1), 'k');
plot(t(i0 : i1), y_disc, 'g', 'LineWidth', 1.5);
plot(t(i0 : i1), y_lc, 'r', 'LineWidth', 1.5);
grid on; title('The 400 ms segment smoothed with the two factors');
xlabel('time (s)'); ylabel('lead II (mV)');
legend('noisy', 'original recording', sprintf('mode 3, lambda = %.3g', lam_disc), ...
    sprintf('mode 7, lambda = %.3g', lam_lc), 'Location', 'northeast', 'FontSize', 8);

% Both factors keep the QRS complex and remove most of the noise; the discrepancy factor (the larger)
% lowers the R peak a little more. The sum minimized by mode 7 adds a cost per sample to a total cost,
% so its choice depends on the segment length and on the sweep; mode 3 needs the noise variance.
%% Knots of one beat (findknots)
% `findknots` places the knots one by one on the sample farthest from the polyline through the
% current knots: they fall on the turning points of the beat. Thirteen knots (the two end samples
% and eleven turning points) are placed on the original recording over one full beat, from 1.45 to
% 2.35 s (P wave, QRS complex and T wave). The indexes are 1-based in MATLAB and 0-based in Python
% (they differ by one). What to look for: the knots gather where the waveform bends fast (the QRS
% complex) and few are needed on the slow P and T waves.
b0 = 1451; b1 = 2350; % samples: 1.45 to 2.35 s, one beat (1-based; 1450 to 2350 in Python)
beat = s(b0 : b1);
n_knots = 13; % two end samples and eleven turning points
k = findknots(beat, n_knots);
fprintf('knots (1-based samples of the beat): %s\n', mat2str(k(:)'));
figure('Position', [50 50 1400 450]);
plot(t(b0 : b1), beat, 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5); hold on;
plot(t(b0 - 1 + k), beat(k), 'ro--', 'LineWidth', 1, 'MarkerFaceColor', 'r');
grid on; title('findknots: the knots fall on the turning points of the beat, densest on the QRS complex');
xlabel('time (s)'); ylabel('lead II (mV)');
legend('lead II (original recording)', sprintf('%d knots and their polyline', n_knots), 'Location', 'northeast');

% The polyline through thirteen points already outlines the P wave, the QRS complex and the T wave;
% segments bounded by such knots are the natural pieces of the segment-wise smoothers.
