% example_ecg_gen_real_phase - Synthetic ECG with the phase of a real ECG: the
%   Gaussian-kernel model of its mean beat is replayed along its own phase.
%
% Revision History:
%   2023: First release (test_ecg_gen_real_phase)
%   2026: The Gaussian kernels are fitted without interaction (the legacy
%       example opened the interactive beat fitter);
%       avg_beat_calculator_phase_domain replaces MeanECGExtraction.
%   2026: Lead II of ecg_0011 (PTB, mV) with peak_det_likelihood R-peaks
%       (ecg_0001 and peak_det_local_search before); six kernels from
%       stated initial values; figures of the phase, the kernels, and a
%       three-beat overlay with the residual. Python twin:
%       python/examples/modeling/example_ecg_gen_real_phase.py
%   2026: Renamed from test_ecg_gen_real_phase (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2023
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Synthetic ECG with the phase of a real ECG: the model of its mean beat replayed along its phase
% A synthetic ECG that follows the rhythm of a real ECG: the cardiac phase of a real record is
% computed from its R-peaks (`phase_calculator`), its phase-domain average beat is modeled by a sum of
% Gaussian kernels (the morphology part of the dynamical ECG model of McSharry et al., 2003, as used
% for ECG filtering by Sameni et al., 2007), and the model is evaluated along the real phase
% (`ecg_gen_gmm`). The result has the beat timing of the real ECG but an ideal, noise-free and
% identical morphology in every beat, which is useful as a reference in denoising studies.
%
% What to look for: the synthetic ECG is aligned with the real one beat by beat; the residual (real
% minus synthetic) holds the noise of the record and the beat-to-beat changes of morphology that a
% single average beat cannot capture.
%
% References:
% P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for generating
% synthetic electrocardiogram signals," IEEE Trans. Biomed. Eng., 50(3):289-294, 2003,
% doi:10.1109/TBME.2003.808805.
% R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear Bayesian filtering
% framework for ECG denoising," IEEE Trans. Biomed. Eng., 54(12):2172-2185, 2007,
% doi:10.1109/TBME.2007.897817.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Real ECG, its R-peaks and its cardiac phase
% Lead II of record ecg_0011 (PTB Diagnostic ECG Database, 1000 Hz, in mV), the first 30 s, with the
% baseline wander removed by subtracting a zero-phase lowpass at 0.7 Hz (below the heart rate). The
% R-peaks are detected by `peak_det_likelihood` (default parameters; its consensus peaks), and the
% cardiac phase is a sawtooth from -pi to pi that is 0 at every R-peak (`phase_calculator`).
rec = load('ecg_0011.mat');
fs = rec.fs;
duration = 30.0; % s
data = rec.data(2, 1 : round(duration*fs)); % lead II (mV)
t = (0 : length(data) - 1)/fs;
x = data - lp_filter_zero_phase(data, 0.7/fs); % 0.7 Hz: below the heart rate
[~, ~, r] = peak_det_likelihood(x, fs); % consensus R-peaks (1-based)
peaks = zeros(1, length(x));
peaks(r) = 1;
phase = phase_calculator(peaks);
rr = diff(r)/fs; % s
fprintf('%d R-peaks; RR %.0f to %.0f ms (median %.0f ms)\n', length(r), 1000*min(rr), 1000*max(rr), 1000*median(rr));

% What to look for: the phase restarts at 0 on every detected R-peak (red dots) and wraps from pi to
% -pi half-way between two R-peaks, in the TP segment.
figure('Units', 'inches', 'Position', [1 1 14 5.5]);
ax1 = subplot(2, 1, 1);
plot(t, x, 'k', 'LineWidth', 0.8); hold on;
plot(t(r), x(r), 'ro', 'MarkerFaceColor', 'r');
ylabel('Amplitude (mV)'); title('Lead II and its R-peaks'); grid on;
legend({'ECG (lead II)', 'R-peaks (peak_det_likelihood)'}, 'Interpreter', 'none', 'Location', 'eastoutside');
ax2 = subplot(2, 1, 2);
plot(t, phase, 'b', 'LineWidth', 1); hold on;
plot(t(r), phase(r), 'ro', 'MarkerFaceColor', 'r');
ylabel('Phase (rad)'); yticks([-pi 0 pi]); yticklabels({'-pi', '0', 'pi'});
xlabel('Time (s)');
title('The cardiac phase is 0 at every R-peak and wraps at +/-pi between beats'); grid on;
legend({'cardiac phase', 'phase at the R-peaks (0)'}, 'Location', 'eastoutside');
linkaxes([ax1 ax2], 'x'); xlim([0 5]);

% The first 5 s; the phase is the time axis of the beat model below.

%% Average beat and Gaussian-kernel model
% The beats are averaged in the phase domain over 250 phase bins (0.025 rad, 4 ms at the median RR
% interval), with the baseline of the mean beat aligned on zero. The mean beat is then fitted by six
% Gaussian kernels $\alpha_i \exp(-(\theta - \theta_i)^2 / 2b_i^2)$ (`ecg_beat_fitter_gmm_gui`,
% without interaction). The initial kernels are example inputs read off the mean beat: P, Q, R and
% S waves, the T wave, and one wide negative kernel for the level of the PR and ST segments, which
% lie below the TP baseline in this lead (with five kernels the fit was poor: about 10% error).
bins = 250; % phase bins over [-pi, pi)
[ECGmean, ECGsd, meanphase] = avg_beat_calculator_phase_domain(x, phase, bins, 1);
names = {'P', 'Q', 'R', 'S', 'PR/ST level', 'T'};
init_alpha = [0.1, -0.3, 1.5, -0.5, -0.1, 0.4]; % mV
init_b = [0.15, 0.06, 0.06, 0.06, 0.3, 0.3]; % rad
init_theta = [-1.1, -0.1, 0.0, 0.1, 0.6, 1.7]; % rad
[params, ~, error_pct] = ecg_beat_fitter_gmm_gui(ECGmean, ECGsd, meanphase, '', '', ...
    struct('init_params', [init_alpha, init_b, init_theta], 'interactive', false));
L = length(params)/3; % number of Gaussian kernels
alphai = params(1:L); bi = params(L+1:2*L); tetai = params(2*L+1:3*L);
fprintf('fit error %.2f%% of the mean-beat power\n', error_pct);
fprintf('%-12s %10s %8s %11s %10s\n', 'kernel', 'alpha (mV)', 'b (rad)', 'theta (rad)', 'theta (ms)');
for k = 1 : L
    fprintf('%-12s %10.3f %8.3f %11.3f %10.0f\n', names{k}, alphai(k), bi(k), tetai(k), 1000*tetai(k)/(2*pi)*median(rr));
end

% What to look for: each kernel shapes one wave of the beat, and their sum (red) follows the mean
% beat (black) closely; the grey band is the beat-to-beat standard deviation of each phase bin.
% (The times in ms are the kernel centres at the median RR interval.)
[ph, order] = sort(meanphase(:)');
mn = ECGmean(order); mn = mn(:)'; sd = ECGsd(order); sd = sd(:)';
figure('Units', 'inches', 'Position', [1 1 14 5]);
fill([ph, fliplr(ph)], [mn - sd, fliplr(mn + sd)], [0.85 0.85 0.85], 'EdgeColor', 'none'); hold on;
plot(ph, mn, 'k', 'LineWidth', 2);
lbl = {'mean beat +/- 1 SD', 'mean beat'};
for k = 1 : L
    plot(ph, ecg_gen_gmm(ph, 0, alphai(k), bi(k), tetai(k)), '--', 'Color', line_colors(k, :), 'LineWidth', 1.2);
    lbl{end+1} = ['kernel ', names{k}]; %#ok<SAGROW>
end
plot(ph, ecg_gen_gmm(ph, 0, alphai, bi, tetai), 'r', 'LineWidth', 1.5);
lbl{end+1} = 'sum of the kernels';
xlabel('Cardiac phase (rad)'); ylabel('Amplitude (mV)');
title(sprintf('Six Gaussian kernels model the mean beat (fit error %.1f%%)', error_pct));
xlim([-pi pi]); grid on;
legend(lbl, 'Location', 'eastoutside');

% The P and T kernels are wide and low, the Q, R and S kernels narrow. The kernels are fitted
% shapes, not the waves themselves: the Q kernel is much deeper than the small Q wave, because with
% the R kernel it shapes the steep upstroke of the QRS, and the wide negative kernel lowers the PR
% and ST segments. The small dip after the T wave is not modeled (no kernel was placed there).

%% Synthetic ECG along the real phase
% The kernel model is evaluated along the phase of the real ECG, so every synthetic beat has the
% length of the real beat at the same place.
ECG = ecg_gen_gmm(phase, 0, alphai, bi, tetai);
ECG = ECG(:)';
res = x - ECG;
fprintf('residual RMS %.3f mV (ECG RMS %.3f mV); median residual %.3f mV\n', sqrt(mean(res.^2)), sqrt(mean(x.^2)), median(res));

% What to look for: over three beats the synthetic ECG (red) lies on the real one (black). The
% residual has three parts: the high-frequency noise of the record; a small negative offset between
% the beats (the median residual), because the mean beat was aligned on zero in the TP segment while
% the TP level of the baseline-removed record is slightly below zero; and short deflections at the
% QRS complexes and T waves, where small beat-to-beat changes of shape or timing give large sample
% differences.
t1 = t(r(11)) - 0.5; t2 = t(r(13)) + 0.5; % three beats (s)
figure('Units', 'inches', 'Position', [1 1 14 6]);
ax1 = subplot(2, 1, 1);
plot(t, x, 'k', 'LineWidth', 1); hold on;
plot(t, ECG, 'r', 'LineWidth', 1.2);
ylabel('Amplitude (mV)'); title('The synthetic ECG follows the real ECG beat by beat'); grid on;
legend({'real ECG (lead II)', 'synthetic ECG'}, 'Location', 'eastoutside');
yl = ylim;
ax2 = subplot(2, 1, 2);
plot(t, res, 'b', 'LineWidth', 0.8);
ylabel('Amplitude (mV)'); xlabel('Time (s)');
title('Residual: noise and beat-to-beat morphology changes'); grid on;
ylim(yl); % same scale as the ECG
legend({'residual (real - synthetic)'}, 'Location', 'eastoutside');
linkaxes([ax1 ax2], 'x'); xlim([t1 t2]);

% The residual is drawn on the scale of the ECG: it is small next to the beat. The model has a
% single beat shape, so a synthetic ECG built this way has none of the morphological variability of
% the real record (see example_ecg_gen_stochastic for random beat-to-beat variations).
