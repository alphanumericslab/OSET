% example_ecg_beat_kernel_fit - Gaussian kernel model of an ECG beat:
%   least-squares fit from given kernels, fit from peak positions, and the
%   mixture.
%
%   References: P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A.
%   Smith, "A dynamical model for generating synthetic electrocardiogram
%   signals," IEEE Trans. Biomed. Eng., 50(3), 289-294, 2003,
%   https://doi.org/10.1109/TBME.2003.808805; R. Sameni, M. B.
%   Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear Bayesian
%   filtering framework for ECG denoising," IEEE Trans. Biomed. Eng.,
%   54(12), 2172-2185, 2007, https://doi.org/10.1109/TBME.2007.897817
%
% Revision History:
%   2026: First release. Python twin:
%       python/examples/modeling/example_ecg_beat_kernel_fit.py
%   2026: R peaks by peak_det_likelihood (shown on the input); residual
%       panel; references; 14 in wide figures with the legends outside.
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Gaussian kernel model of an ECG beat: least-squares fit from given kernels, fit from peak positions, and the mixture
% The sum-of-Gaussians ECG model represents one beat in the cardiac phase domain (theta in [-pi, pi),
% the R-peak at 0) by a few kernels, each with an amplitude alpha_i, a width b_i and a center
% theta_i, typically one per wave (P, Q, R, S, T). It is the basis of the synthetic ECG generators
% and of the model-based (EKF) denoisers of OSET: the single-channel dynamical model of McSharry et
% al. (2003, https://doi.org/10.1109/TBME.2003.808805), used for ECG denoising by Sameni et al.
% (2007, https://doi.org/10.1109/TBME.2007.897817), who fitted the kernels to the mean beat by least
% squares as done here. This example fits five kernels to the mean beat of
% a real ECG, non-interactively:
%
% * `ecg_beat_fitter_gmm`: Levenberg-Marquardt least squares from given initial parameters
%   (amplitudes, widths and centers);
% * `ecg_beat_fitter_gmm_optimize`: the same fit started from the sample indexes of the kernel
%   centers only (the amplitudes are read from the beat at these samples);
% * `gaussian_mixture_model`: the sum of Gaussians evaluated at any phase (or time) samples, here
%   the fitted model evaluated again from its parameters.
%
% What to look for: both fits explain the mean beat with a model error (percent of the beat energy)
% of a few percent or less; the fitted centers stay close to the initial ones (the P, Q, R, S and T
% waves); the mixture recomputed by gaussian_mixture_model is the model of the fitter; the residual
% (mean beat minus model) stays within the beat-to-beat variability except on the sharp QRS and
% after the T wave. Try four or six kernels, or other initial centers.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Mean beat in the phase domain
% 15 s of lead II of record ecg_0011 (PTB, 1000 Hz, mV), baseline removed by a zero-phase lowpass
% at 0.7 Hz (below the heart rate). The R-peaks are found by `peak_det_likelihood` (its consensus
% peaks, with the default parameters), which set the cardiac phase (0 at each R peak, +/- pi
% halfway between R peaks; `phase_calculator`); the mean beat is computed on
% 250 phase bins (about 4 ms each at a 1 s RR interval), with its baseline aligned to zero (flag 1).
% What to look for in the figure: one marker on every R peak.
rec = load('ecg_0011.mat');
fs = rec.fs;
duration = 15.0; % s: about fifteen beats
data = rec.data(2, 1 : round(duration*fs));
x = data - lp_filter_zero_phase(data, 0.7/fs); % 0.7 Hz: below the heart rate
[~, ~, r_peaks] = peak_det_likelihood(x, fs); % consensus R-peaks (1-based)
peaks = zeros(size(x));
peaks(r_peaks) = 1; % impulse train of the R-peaks
phase = phase_calculator(peaks);
num_bins = 250; % phase bins of the mean beat
[ecg_mean, ecg_sd, mph] = avg_beat_calculator_phase_domain(x, phase, num_bins, 1);
ecg_mean = ecg_mean(:)'; ecg_sd = ecg_sd(:)'; mph = mph(:)'; % rows
fprintf('%d beats; mean beat on %d phase bins, R amplitude %.3f mV\n', sum(peaks), length(ecg_mean), max(ecg_mean));
t = (0 : length(x) - 1)/fs;
figure('Units', 'inches', 'Position', [1 1 14 3]);
plot(t, x, 'k', 'LineWidth', 0.8); hold on;
plot(t(r_peaks), x(r_peaks), 'o', 'Color', line_colors(4, :), 'MarkerSize', 8, 'LineWidth', 1.5);
grid on; xlim([0, duration]);
xlabel('Time (s)'); ylabel('Amplitude (mV)');
title('The input: 15 s of lead II with the detected R peaks, which set the cardiac phase');
legend({'lead II, baseline removed', 'R peaks (peak\_det\_likelihood)'}, 'Location', 'eastoutside');
% Every beat has one R peak marker; the phase of each sample is its position between two R peaks.

%% Fit from initial kernels (ecg_beat_fitter_gmm)
% Five initial centers, read on the mean beat: P (-1.08 rad), Q (-0.2), R (0), S (0.23) and T
% (1.76 rad). The initial amplitudes are the values of the mean beat at these phases, and the
% initial widths 0.05 rad (about the half-width of the QRS waves; the fit widens the P and T
% kernels). The default options are used (at most 200 iterations).
centers = [-1.08, -0.2, 0.0, 0.23, 1.76]; % rad: P, Q, R, S, T
idx = zeros(size(centers)); % 1-based bins of the centers
for k = 1 : numel(centers)
    [~, idx(k)] = min(abs(mph - centers(k)));
end
width0 = 0.05; % rad: initial kernel widths
p0 = [ecg_mean(idx), width0*ones(1, numel(centers)), centers];
[p, model, err, info] = ecg_beat_fitter_gmm(ecg_mean, mph, p0);
fprintf('ecg_beat_fitter_gmm: error %.3f %% after %d iterations\n', err, info.iterations);
fprintf('   alpha (mV)  b (rad)  theta (rad)\n');
fprintf('%12.4f %8.4f %12.4f\n', reshape(p, [], 3)');

%% Fit from the kernel positions only (ecg_beat_fitter_gmm_optimize)
% The same five centers given as bin indexes (0-based in Python, 1-based in MATLAB); the function
% builds the initial parameters itself.
[p_opt, model_opt, err_opt] = ecg_beat_fitter_gmm_optimize(ecg_mean, idx, mph);
fprintf('ecg_beat_fitter_gmm_optimize: error %.3f %%; centers (rad) %s\n', err_opt, mat2str(round(p_opt(2*numel(idx) + 1 : end), 4)));

%% The Gaussian mixture (gaussian_mixture_model)
% `gaussian_mixture_model(params, t)` evaluates the sum of the kernels at the samples t; with the
% fitted parameters and the phases of the bins, it gives back the model of the fitter (the kernels
% are narrow, so the wrapping of the phase at +/- pi, which the fitter applies, does not matter).
%
% The figure: (top) the mean beat with its beat-to-beat standard deviation and the two fitted
% models; (middle) the five fitted kernels, each computed alone by gaussian_mixture_model, and their
% sum; (bottom) the residual, mean beat minus the model of ecg_beat_fitter_gmm, against the
% beat-to-beat standard deviation. What to look for: the two models coincide and follow the beat;
% each wave is one Gaussian (the wide negative Q kernel also shapes the PR and ST baseline); the
% residual is small (about 0.03 mV RMS) and mostly within the variability of the beats.
mix = gaussian_mixture_model(p, mph);
fprintf('max |gaussian_mixture_model - fitted model| = %.2e mV\n', max(abs(mix(:) - model(:))));
resid = ecg_mean - model(:)';
[rmax, imax] = max(abs(resid));
fprintf('residual RMS %.4f mV, largest |residual| %.3f mV at phase %.2f rad\n', sqrt(mean(resid.^2)), rmax, mph(imax));
figure('Units', 'inches', 'Position', [1 1 14 10]);
colororder(gcf, line_colors);
tiledlayout(36, 1, 'TileSpacing', 'compact'); % panel heights 1.3 : 1.3 : 1, as in the Python twin
nexttile([13 1]);
fill([mph, fliplr(mph)], [ecg_mean + ecg_sd, fliplr(ecg_mean - ecg_sd)], [0.8 0.87 1], 'EdgeColor', 'none'); hold on;
plot(mph, ecg_mean, 'k', 'LineWidth', 1.5);
plot(mph, model, 'r', 'LineWidth', 1.2);
plot(mph, model_opt, 'g--', 'LineWidth', 1.2);
grid on; xlim([-pi, pi]); set(gca, 'XTickLabel', []);
title('Five Gaussian kernels fitted to the mean beat (lead II): both fits follow the beat'); ylabel('Amplitude (mV)');
legend('mean beat +/- SD', 'mean beat', sprintf('ecg_beat_fitter_gmm (%.2f %% error)', err), ...
    sprintf('ecg_beat_fitter_gmm_optimize (%.2f %% error)', err_opt), 'Location', 'eastoutside', 'Interpreter', 'none', 'FontSize', 9);
nexttile([13 1]);
L = numel(p)/3;
waves = 'PQRST';
labels = cell(1, L + 1);
for k = 1 : L
    plot(mph, gaussian_mixture_model([p(k), p(L + k), p(2*L + k)], mph), 'LineWidth', 1.2); hold on;
    labels{k} = sprintf('%s: alpha %.2f mV, b %.2f rad, theta %.2f rad', waves(k), p(k), p(L + k), p(2*L + k));
end
plot(mph, mix, 'k--', 'LineWidth', 1);
labels{end} = 'sum (gaussian_mixture_model)';
grid on; xlim([-pi, pi]); set(gca, 'XTickLabel', []);
title('The fitted kernels, one per wave, and their sum');
ylabel('Amplitude (mV)');
legend(labels, 'Location', 'eastoutside', 'Interpreter', 'none', 'FontSize', 9);
nexttile([10 1]);
fill([mph, fliplr(mph)], [ecg_sd, fliplr(-ecg_sd)], [0.8 0.87 1], 'EdgeColor', 'none'); hold on;
plot(mph, resid, 'k', 'LineWidth', 1.2);
grid on; xlim([-pi, pi]);
title('Residual of the fit: largest on the sharp QRS and in the dip after the T wave');
xlabel('Cardiac phase (rad)'); ylabel('Residual (mV)');
legend({'+/- SD of the beats', 'mean beat - model'}, 'Location', 'eastoutside', 'FontSize', 9);
% The residual leaves the band of the beat-to-beat variability in two places: on the QRS (up to
% about 0.1 mV), where the R and S waves are sharper and less symmetric than Gaussians, and after
% the T wave (phase 2.2 to 3 rad), where the mean beat dips about 0.06 mV below zero and none of the
% five kernels models this dip. A sixth, small negative kernel after T, or two kernels for the QRS,
% would reduce both.
