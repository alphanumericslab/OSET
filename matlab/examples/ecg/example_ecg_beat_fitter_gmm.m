% Sum-of-Gaussians (Gaussian mixture) model of an ECG beat in the cardiac phase domain: automatic fit,
% interactive fit (ecg_beat_fitter_gmm_gui) and synthetic ECG from the fitted kernels.
%
% Paired with python/examples/ecg/example_ecg_beat_fitter_gmm.py. 2026: converted from the legacy demos
% testECGBeatFitter.m and testECGBeatFitterAuto.m. When MATLAB runs without a desktop (e.g. -batch),
% the GUI step fits the given initial kernels without opening the window.
%
% Revision History:
%   2026: Renamed from test_ecg_beat_fitter_gmm (the test_ prefix is reserved for the unit tests).

%% Overview
% The Gaussian-kernel (sum-of-Gaussians) ECG model (McSharry et al., 2003; Sameni et al., 2007)
% represents one beat in the cardiac phase domain ($\theta \in [-\pi, \pi)$, with the R-peak at 0) by
% a few kernels, each with an amplitude $\alpha_i$, a width $b_i$ and a center $\theta_i$:
%
% $$s(\theta) = \sum_i \alpha_i \exp\left(-\frac{(\theta - \theta_i)^2}{2 b_i^2}\right),$$
%
% typically one or two kernels per wave (P, Q, R, S, T). The model is the basis of the EKF/EKS
% denoisers and of the synthetic ECG generators of OSET. The kernels are fitted to the mean beat by
% nonlinear least squares, from initial positions that can be chosen:
%
% * automatically (`ecg_beat_fitter_gmm_auto_segments`: kernels placed on the segments of the mean beat);
% * interactively (`ecg_beat_fitter_gmm_gui`: click to add kernels, drag, scroll and right-click to
%   edit them, then optimize and export). With a non-interactive backend (e.g. in notebooks) the
%   given initial kernels are fitted without the window.
%
% What to look for: the automatic fit models a smoothed copy of the mean beat, so its printed error
% is measured against that smoothed beat, not against the mean beat; the five-kernel fit gives one
% kernel per wave; the synthetic ECG generated from the kernels with the phase of the real ECG
% (`ecg_gen_from_phase`) reproduces the beats but not the offset of the isoelectric level.
%
% References: P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for
% generating synthetic electrocardiogram signals," IEEE Trans. Biomed. Eng., 50(3):289-294, 2003,
% doi:10.1109/TBME.2003.808805. R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A
% nonlinear Bayesian filtering framework for ECG denoising," IEEE Trans. Biomed. Eng.,
% 54(12):2172-2185, 2007, doi:10.1109/TBME.2007.897817.

clear; close all; clc;

%% R-peaks, cardiac phase and mean beat
% 15 s of lead II of a 15-lead ECG (sample record ecg_0011, 1 kHz, in mV), baseline removed by
% subtracting a zero-phase lowpass at 0.7 Hz. The R-peaks are detected by `peak_det_likelihood`
% (consensus peaks); the cardiac phase (`phase_calculator`) grows linearly from $-\pi$ to $\pi$
% between consecutive R-peaks and is 0 at each R-peak. The mean beat and its standard deviation are
% computed over 250 phase bins (`avg_beat_calculator_phase_domain`).
%
% What to look for: one marker on every R-peak, and the phase crossing 0 at each of them.
rec = load('ecg_0011.mat');
fs = rec.fs;
data = rec.data(2, 1 : round(15*fs));
x = data - lp_filter_zero_phase(data, 0.7/fs); % baseline wander removal (0.7 Hz)
[~, ~, r_peaks] = peak_det_likelihood(x, fs); % consensus R-peaks (1-based)
peaks = zeros(size(x));
peaks(r_peaks) = 1;
phase = phase_calculator(peaks);
bins = 250; % number of phase bins of the mean beat
[ecg_mean, ecg_sd, mean_phase] = avg_beat_calculator_phase_domain(x, phase, bins, 1);
rr_mean = mean(diff(r_peaks))/fs; % mean RR interval (s)
ms_per_rad = 1000*rr_mean/(2*pi); % duration of 1 rad of phase at the mean RR (ms)
fprintf('%d R-peaks, mean RR %.3f s: 1 rad of phase = %.0f ms, one phase bin = %.1f ms\n', ...
    numel(r_peaks), rr_mean, ms_per_rad, 2*pi/bins*ms_per_rad);

t = (0 : length(x) - 1)/fs;
win = t <= 5; % the first 5 s
r_win = r_peaks(t(r_peaks) <= 5);
figure('Position', [50 50 1400 600]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(t(win), x(win), 'k', 'LineWidth', 0.8); hold on;
plot(t(r_win), x(r_win), 'ro', 'MarkerSize', 7, 'LineWidth', 1.5);
grid on; ylabel('amplitude (mV)');
title('(a) Lead II, baseline removed, with the detected R-peaks');
legend('ECG (lead II)', 'R-peaks (peak\_det\_likelihood)', 'Location', 'northeast', 'NumColumns', 2);
ylim([-1 2]);
ax2 = nexttile;
plot(t(win), phase(win), 'b', 'LineWidth', 1); hold on;
plot(t(r_win), phase(r_win), 'ro', 'MarkerSize', 7, 'LineWidth', 1.5);
grid on; ylabel('phase (rad)'); xlabel('time (s)');
title('(b) Cardiac phase: from -\pi to \pi between R-peaks, 0 at each R-peak');
linkaxes([ax1 ax2], 'x');
title(tl, 'The R-peaks define the cardiac phase');

%%
% The phase is the time axis of the beat model: at this heart rate 1 rad lasts about 160 ms (printed
% above), so the QRS complex (about 100 ms) spans about 0.6 rad around 0.

%% Automatic fit
% `ecg_beat_fitter_gmm_auto_segments` first smooths the mean beat (moving average over 5 phase bins),
% places kernels on the segments between the zero crossings of the smoothed beat by six rules, and
% keeps the rule with the smallest error. The returned model and error refer to the *smoothed* beat
% (see its help), so the error is also computed here against the mean beat.
%
% What to look for: (a) the automatic model (dashed) lies on the smoothed beat (dotted), whose R-peak
% is lower than that of the mean beat (5 bins last about 20 ms here, a large part of the R wave);
% (b) the residual against the mean beat is concentrated on the R-peak.
[params_auto, model_auto, err_auto, approach] = ecg_beat_fitter_gmm_auto_segments(ecg_mean, mean_phase);
smoothed = baseline_sliding_window(ecg_mean, 5, 'mn'); % the beat that the automatic fit models
err_auto_mean = 100*sum((ecg_mean - model_auto).^2)/sum(ecg_mean.^2);
La = numel(params_auto)/3;
fprintf('Automatic fit: %d kernels (rule %d); error %.3f %% of the smoothed beat energy, %.2f %% of the mean beat energy\n', ...
    La, approach, err_auto, err_auto_mean);
fprintf('R-peak amplitude: mean beat %.2f mV, smoothed beat %.2f mV, automatic model %.2f mV\n', ...
    max(ecg_mean), max(smoothed), max(model_auto));

figure('Position', [50 50 1000 700]);
tiledlayout(3, 1, 'TileSpacing', 'compact');
ax1 = nexttile([2 1]);
plot(mean_phase, ecg_mean, 'k', 'LineWidth', 1.5); hold on;
plot(mean_phase, smoothed, 'c:', 'LineWidth', 3);
plot(mean_phase, model_auto, 'b--', 'LineWidth', 1.5);
grid on; ylabel('amplitude (mV)');
title({'(a) The automatic model fits the smoothed beat', ...
    sprintf('(error %.3f %% of the smoothed beat, %.2f %% of the mean beat)', err_auto, err_auto_mean)});
legend('mean beat', 'smoothed mean beat (5 bins)', sprintf('automatic model (%d kernels, rule %d)', La, approach), ...
    'Location', 'northwest');
ax2 = nexttile;
plot(mean_phase, ecg_mean - model_auto, 'b', 'LineWidth', 1);
grid on; ylabel('residual (mV)');
xlabel(sprintf('cardiac phase (rad; 1 rad = %.0f ms at the mean RR)', ms_per_rad));
title('(b) Mean beat minus automatic model');
linkaxes([ax1 ax2], 'x');

%%
% The error of the automatic fit is small only with respect to the beat it was fitted to. With a
% finer phase grid (e.g. 1000 bins, about 1 ms each) the 5-bin smoothing is shorter in time and the
% two errors become close.

%% Five-kernel fit: one kernel per wave
% The initial kernels are placed at the P, Q, R, S and T waves of the mean beat and fitted by
% `ecg_beat_fitter_gmm_gui`; its error is measured against the mean beat itself.
%
% What to look for: (a) the five kernels drawn separately (labelled at their centers) add up to the
% model; the "Q" kernel comes out wide (about 0.5 rad), so it models the negative area around the
% QRS complex rather than a narrow Q wave; (b) the residual is largest on the QRS complex and on the
% slow negative segment after the T wave, which five kernels do not model.
init_phases = [-1.08, -0.2, 0, 0.23, 1.76]; % P, Q, R, S, T waves of the mean beat (rad)
wave_names = {'P', 'Q', 'R', 'S', 'T'};
options = struct('init_phases', init_phases, 'interactive', usejava('desktop'));
[params_gui, model_gui, err_gui] = ecg_beat_fitter_gmm_gui(ecg_mean, ecg_sd, mean_phase, '', 'Lead II mean beat', options);
L = numel(params_gui)/3;
fprintf('Five-kernel fit: %d kernels, error %.3f %% of the mean beat energy\n', L, err_gui);
fprintf('wave   alpha (mV)  b (rad)  theta (rad)\n');
for k = 1 : L
    fprintf('%4s %11.4f %8.4f %12.4f\n', wave_names{k}, params_gui(k), params_gui(L + k), params_gui(2*L + k));
end

colors = get(groot, 'defaultAxesColorOrder');
figure('Position', [50 50 1000 700]);
tiledlayout(3, 1, 'TileSpacing', 'compact');
ax1 = nexttile([2 1]);
h = plot(mean_phase, ecg_mean, 'k', 'LineWidth', 2); hold on;
for k = 1 : L
    kernel = ecg_gen_from_phase(params_gui([k, L + k, 2*L + k]), mean_phase);
    h(end + 1) = plot(mean_phase, kernel, '--', 'Color', colors(k, :), 'LineWidth', 1.2); %#ok<SAGROW>
    if params_gui(k) > 0, va = 'bottom'; else, va = 'top'; end
    text(params_gui(2*L + k), params_gui(k), wave_names{k}, 'Color', colors(k, :), 'FontSize', 12, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', va);
end
h(end + 1) = plot(mean_phase, model_gui, 'r', 'LineWidth', 1.5);
grid on; ylabel('amplitude (mV)');
title(sprintf('(a) One Gaussian kernel per wave (error %.2f %% of the mean beat energy)', err_gui));
legend(h, [{'mean beat'}, strcat(wave_names, ' kernel'), {'sum of the 5 kernels'}], ...
    'Location', 'northwest', 'NumColumns', 2);
ax2 = nexttile;
plot(mean_phase, ecg_mean - model_gui, 'r', 'LineWidth', 1);
grid on; ylabel('residual (mV)');
xlabel(sprintf('cardiac phase (rad; 1 rad = %.0f ms at the mean RR)', ms_per_rad));
title('(b) Mean beat minus five-kernel model');
linkaxes([ax1 ax2], 'x');

%% Synthetic ECG from the fitted kernels
% `ecg_gen_from_phase` evaluates the five-kernel model at the phase of the real ECG, which gives a
% synthetic ECG with the same beat times. Zoom on three beats (2.5-5.5 s).
%
% What to look for: the P, QRS and T waves of the synthetic ECG follow the real ones; between the T
% wave and the next P wave the real ECG is near zero in the first beat but about 0.1 mV below zero in
% the next two, while the synthetic ECG always returns to zero. The baseline removal subtracted the
% lowpassed ECG, which follows the local average of the signal (waves included), so the zero of the
% real ECG is its local average and not its isoelectric (TP) level; a sum of Gaussians is zero away
% from its kernels and has no offset term.
synthetic = ecg_gen_from_phase(params_gui, phase);
zoom = t >= 2.5 & t <= 5.5;
figure('Position', [50 50 1400 450]);
plot(t(zoom), x(zoom), 'k', 'LineWidth', 1.2); hold on;
plot(t(zoom), synthetic(zoom), 'r', 'LineWidth', 1.2);
yline(0, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1);
grid on; xlabel('time (s)'); ylabel('amplitude (mV)');
title('The synthetic ECG follows the waves but not the offset of the isoelectric level');
legend('real ECG (lead II)', 'synthetic ECG (5 kernels, phase of the real ECG)', '', 'Location', 'northeast', 'NumColumns', 2);

%%
% Between the beats the two traces differ by a slowly varying offset of the real ECG, not by a
% modeling error of the waves. The EKF/EKS denoiser of `example_ecg_ekf_denoising` uses such kernels as
% its dynamical model.
