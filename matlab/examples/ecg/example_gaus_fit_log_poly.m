% example_gaus_fit_log_poly - Closed-form Gaussian fit of the T wave with
%   gaus_fit_log_poly.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/ecg/example_gaus_fit_log_poly.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Closed-form Gaussian fit of the T wave
% A Gaussian kernel $a\,e^{-(t-c)^2/2b^2}$ is the building block of the OSET beat models: its center $c$ times a
% wave, its width $b$ gives the duration and $a$ the amplitude. Fitting it is a nonlinear least-squares problem
% (`gaus_fit`), which needs a starting point. `gaus_fit_log_poly` gives one without any iteration over the
% parameters and without a starting point: the logarithm of a Gaussian is a parabola, so a (weighted) polynomial
% regression on the logarithm of the samples gives the three parameters in closed form.
%
% The example fits the T wave of a 2-lead Holter record with manual wave annotations, on the average beat and on
% every beat, and then measures the error of the closed-form estimator on simulated noise.
%
% What to look for: the closed-form fit is almost the least-squares fit, at no iteration; fitted beat by beat, it
% times the T peak of every beat; in simulated noise the error of the T-peak time grows in proportion to the noise
% level, as long as the peak of the wave stands well above the noise.

clear
close all
clc

%% T waves of the annotated beats
% The sample record ecg_0005 (QT Database, 2-lead Holter ECG at 250 Hz, in mV) has 30 beats with manual
% annotations. From the first lead, the segment from 100 to 450 ms after each annotated R peak holds the T wave,
% which is inverted in this lead. The function expects a wave on a zero baseline: the straight line through the
% two ends of each segment (mean of three samples) is subtracted. `t` is the time after the R peak, in ms, so
% the widths and centers below are in ms and the amplitudes in mV.
rec = load('ecg_0005.mat');
fs = rec.fs; % Hz
ecg = rec.data(1, :); % mV
r_peaks = rec.ann_r(:)'; % 1-based samples
num_beats = numel(r_peaks);
n_start = floor(0.10 * fs);
n_stop = floor(0.45 * fs);
t = 1000.0 * (n_start : n_stop) / fs; % ms after the R peak
segments = zeros(num_beats, numel(t));
for k = 1 : num_beats
    segments(k, :) = ecg(r_peaks(k) + n_start : r_peaks(k) + n_stop);
end
first = mean(segments(:, 1 : 3), 2);
last = mean(segments(:, end - 2 : end), 2);
segments = segments - (first + (last - first) .* linspace(0, 1, numel(t)));
t_wave = mean(segments, 1); % average T wave of the 30 beats (mV)
deviations = segments - t_wave;
noise_sd = std(deviations(:), 1); % beat-to-beat deviation from the average (mV)
fprintf('%d beats; deviation of the single beats from their average: %.1f uV RMS\n', num_beats, 1000 * noise_sd);

%% Closed-form fit and least-squares refinement
% `gaus_fit_log_poly` uses the samples around the peak that exceed a fraction `threshold` of the peak (0.2: the
% foot of the wave, where the logarithm amplifies the noise, is left out), with `num_iter` weighted regressions.
% Its result is then given to `gaus_fit` as the starting point of the nonlinear least-squares fit.
threshold = 0.2;
num_iter = 5;
p_closed = gaus_fit_log_poly(t, t_wave, threshold, num_iter);
p_closed = p_closed(:)';
p_ls = gaus_fit(t, t_wave, p_closed, [], []);
p_ls = p_ls(:)';
fprintf('                 amplitude (mV)  width (ms)  center (ms after R)\n');
fprintf('closed form:     %10.4f %12.2f %12.2f\n', p_closed);
fprintf('least squares:   %10.4f %12.2f %12.2f\n', p_ls);
fit_closed = reshape(gaus_val(t, p_closed), 1, []);
fit_ls = reshape(gaus_val(t, p_ls), 1, []);
rms_closed = sqrt(mean((fit_closed - t_wave) .^ 2));
rms_ls = sqrt(mean((fit_ls - t_wave) .^ 2));
fprintf('residual of the fit: closed form %.1f uV RMS, least squares %.1f uV RMS\n', 1000 * rms_closed, 1000 * rms_ls);

%% The fitted T wave
% The 30 single T waves, their average and the two fitted kernels. What to look for: the closed-form kernel and
% the least-squares kernel are almost the same curve; both miss the small overshoot that follows the wave (near
% 400 ms), which one Gaussian cannot represent.
figure('Position', [100, 100, 900, 450]);
hs = plot(t, segments', 'Color', 0.8 * [1 1 1], 'LineWidth', 0.6);
hold on
h0 = plot(t, t_wave, 'k', 'LineWidth', 2);
h1 = plot(t, fit_closed, 'Color', [0.85 0.1 0.1]);
h2 = plot(t, fit_ls, '--', 'Color', [0 0.45 0.74]);
xline(p_closed(3), ':', 'Color', [0.85 0.1 0.1]);
xlabel('time after the R peak (ms)');
ylabel('amplitude (mV)');
title('Gaussian fit of the T wave (lead 1 of ecg\_0005)');
legend([hs(1), h0, h1, h2], 'single beats', 'average of the 30 beats', 'closed-form fit (gaus\_fit\_log\_poly)', ...
    'least-squares fit (gaus\_fit)', 'Location', 'southwest');
grid on

%% The T peak of every beat
% The closed-form fit needs no starting point, so it can be applied to every beat as it is. What to look for:
% the T-peak times of the 30 single beats scatter by about 6 ms (standard deviation) around the T peak of the
% average beat; this scatter holds the noise of the single beats and the true changes of the T wave from beat to
% beat (with the heart rate, for one).
p_beats = zeros(num_beats, 3);
for k = 1 : num_beats
    p_beats(k, :) = gaus_fit_log_poly(t, segments(k, :), threshold, num_iter);
end
scatter_center = std(p_beats(:, 3), 1);
fprintf('T-peak time of the average beat: %.1f ms after the R peak\n', p_closed(3));
fprintf('T-peak times of the %d single beats: %.1f to %.1f ms, standard deviation %.1f ms\n', num_beats, ...
    min(p_beats(:, 3)), max(p_beats(:, 3)), scatter_center);

figure('Position', [100, 100, 700, 400]);
plot(1 : num_beats, p_beats(:, 3), 'o-', 'MarkerSize', 4);
hold on
yline(p_closed(3), '--', 'Color', [0.85 0.1 0.1]);
xlabel('beat number');
ylabel('T-peak time after the R peak (ms)');
title('T-peak time of every beat, by the closed-form fit');
legend('single beats (gaus\_fit\_log\_poly)', 'average of the 30 beats');
grid on

%% The closed-form estimator in noise
% A simulation with a known truth: the kernel of the closed-form fit plus white Gaussian noise of four levels
% (2.5 to 20 uV), 200 realizations each, fitted by `gaus_fit_log_poly`. What to look for: the standard deviation of the estimated
% T-peak time grows in proportion to the noise level, and its mean error stays well below this standard
% deviation, down to a peak-to-noise ratio of about 8 (20 uV). With more noise than that, samples of the foot of
% the wave reach the threshold or change sign, and the logarithm is no longer usable: the closed form is meant
% for clean or averaged waves and as the starting point of `gaus_fit`.
num_trials = 200;
noise_levels = [0.0025, 0.005, 0.01, 0.02]; % mV
clean = reshape(gaus_val(t, p_closed), 1, []);
sd_center = zeros(1, numel(noise_levels));
bias_center = zeros(1, numel(noise_levels));
for i = 1 : numel(noise_levels)
    level = noise_levels(i);
    noise = level * randn(num_trials, numel(t));
    estimates = zeros(num_trials, 3);
    for k = 1 : num_trials
        estimates(k, :) = gaus_fit_log_poly(t, clean + noise(k, :), threshold, num_iter);
    end
    sd_center(i) = std(estimates(:, 3), 1);
    bias_center(i) = mean(estimates(:, 3)) - p_closed(3);
end
fprintf('noise SD (uV):                           %s\n', mat2str(1000 * noise_levels));
fprintf('SD of the estimated T-peak time (ms):    %s\n', mat2str(round(sd_center, 2)));
fprintf('mean error of the T-peak time (ms):      %s\n', mat2str(round(bias_center, 2)));

figure('Position', [100, 100, 700, 400]);
loglog(1000 * noise_levels, sd_center, 'o-', 'Color', [0.85 0.1 0.1]);
hold on
loglog(1000 * noise_levels, sd_center(1) * noise_levels / noise_levels(1), 'k--', 'LineWidth', 1);
xlabel('noise standard deviation (uV)');
ylabel('standard deviation of the T-peak time (ms)');
title('Error of the closed-form Gaussian fit against the noise level');
legend('closed-form estimator, 200 realizations', 'proportional to the noise level', 'Location', 'northwest');
grid on
