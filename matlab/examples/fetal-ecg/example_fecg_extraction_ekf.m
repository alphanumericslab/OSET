% example_fecg_extraction_ekf - Single-channel fetal ECG extraction: the
%   maternal ECG of an abdominal channel is estimated by the extended Kalman
%   filter/smoother of its Gaussian-kernel model and subtracted.
%
% Revision History:
%   2006: First release (testFECGExtractionByEKF)
%   2026: Renamed (snake_case); the Gaussian kernels start at the prominent
%       extrema of the mean beat and are fitted without interaction (the
%       legacy example opened the interactive beat fitter); baseline_sliding_window_twice,
%       peak_det_local_search, phase_calculator, phase_shifter and
%       avg_beat_calculator_phase_domain replace BaseLine2, PeakDetection,
%       PhaseCalculation, PhaseShifting and MeanECGExtraction.
%   2026: peak_det_likelihood for the maternal and fetal R-peaks; the residuals are
%       compared with the reference fetal ECG fetal_ecg_0007. Python twin:
%       python/examples/fetal-ecg/example_fecg_extraction_ekf.py
%   2026: Renamed from test_fecg_extraction_ekf (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2006
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Single-channel fetal ECG extraction: the maternal ECG is estimated by the EKF/EKS and subtracted
% Single-channel fetal ECG extraction: the maternal ECG of an abdominal channel is estimated by the
% EKF/EKS of the Gaussian-kernel ECG model, synchronized with the maternal R-peaks of a reference
% (thoracic) channel, and subtracted. The residual contains the fetal ECG and noise.
%
% The steps are: maternal R-peaks of the reference channel, cardiac phase, baseline removal of the
% abdominal channel (two median filters), the EKF/EKS estimate of the maternal ECG (the local helper
% `ekf_beat_model`: average beat, Gaussian-kernel fit, EKF/EKS), its subtraction, and the fetal
% R-peaks of the residual. The record comes with a fetal ECG extracted from the same channel by
% another method (fetal_ecg_0007, method not documented), used here as a reference: it is not a
% ground truth, but it measures the agreement of the residuals with an independent extraction.
%
% What to look for: the fetal beats in the residual between and under the maternal beats; the
% residual maternal QRS complexes, where the model does not follow the beat changes; and, against
% the reference, the correlation of the EKF (causal) and EKS (smoothed) residuals and their fetal
% R-peaks. In this run the EKS residual is closer to the reference (correlation about 0.92, against
% 0.85 for the EKF), but the fetal R-peak detector misses two fetal beats of the EKS residual that it
% finds in the EKF residual and in the reference.

clear
close all
clc

%% Data and maternal R-peaks
% 10 s (16000 samples at 1600 Hz) of an abdominal channel and of a maternal reference ECG (units
% not documented). The maternal R-peaks of the reference, after baseline wander removal (zero-phase
% lowpass at 0.5 Hz subtracted), are detected with `peak_det_likelihood`: `filter_type` 'WAVELET'
% (the QRS-band wavelet details, the detector's filter for raw ECG) and `PEAK_SIGN` 'POS' (the
% maternal R-peaks of this reference are positive).
N = 16000; % segment length (samples)
rec = load('fetal_ecg_0006.mat');
fs = rec.fs;
data = rec.data(1:N);
rec = load('ecg_0013.mat');
ref = rec.data(1:N);
ref = ref - lp_filter_zero_phase(ref, .5/fs);
rec = load('fetal_ecg_0007.mat');
fref = rec.data(1:N); % reference fetal ECG (another extraction)
t = (0:N-1)/fs;
[~, ~, mpk] = peak_det_likelihood(ref, fs, struct('filter_type', 'WAVELET', 'PEAK_SIGN', 'POS'));
peaks = zeros(1, N);
peaks(mpk) = 1; % impulse train at the maternal R-peaks
fprintf('%d maternal R-peaks, median RR %.0f ms\n', length(mpk), 1000 * median(diff(mpk)) / fs);

%% Maternal ECG estimation and cancellation
% The phase domain uses fs/4 bins; the baseline is the cascade of two median filters of 0.2 and
% 0.6 s (longer than the QRS complex and the T wave); the maternal ECG estimate is subtracted from
% the abdominal channel together with the baseline.
[phase, phasepos] = phase_calculator(peaks);
pphase = phase_shifter(phase, 0);
bins = fs/4; % number of phase bins
bsline = baseline_sliding_window_twice(data, fs*.2, fs*.6, 'md');
x = data - bsline;
[ECG_ekf, ~, ECG_eks] = ekf_beat_model(x, peaks, pphase, phase, fs, bins, [.1 .05 .05 .01], .7);
Denoised_ekf = data - ECG_ekf - bsline; % the maternal ECG removed, by EKF
Denoised_eks = data - ECG_eks - bsline; % the maternal ECG removed, by EKS

%% Fetal R-peaks and the comparison with the reference
% The fetal R-peaks of each residual and of the reference, with `peak_det_likelihood`:
% `min_peak_distance` 0.15 s (fetal RR intervals stay above 0.3 s, so two fetal beats cannot fall
% in one window; the default, 0.2 s, is set for adult heart rates) and `PEAK_SIGN` 'AUTO'. A
% detected fetal R-peak matches the reference when it is within 50 ms of a reference R-peak.
fparams = struct('filter_type', 'WAVELET', 'PEAK_SIGN', 'AUTO', 'min_peak_distance', 0.15);
names = {'reference', 'EKF', 'EKS'};
sigs = {fref, Denoised_ekf, Denoised_eks};
fpk = cell(1, 3);
for k = 1 : 3
    [~, ~, fpk{k}] = peak_det_likelihood(sigs{k}, fs, fparams);
end
corr_ = zeros(1, 3);
for k = 2 : 3
    c = corrcoef(sigs{k}, fref);
    corr_(k) = c(1, 2);
    matched = sum(arrayfun(@(p) min(abs(fpk{1} - p)) <= 0.05 * fs, fpk{k}));
    fprintf('%s residual: correlation with the reference %.2f; %d fetal R-peaks, %d within 50 ms of the %d of the reference\n', ...
        names{k}, corr_(k), length(fpk{k}), matched, length(fpk{1}));
end

%% The extraction step by step
% **Figure: the extraction step by step, 2 to 5 s.** (1) The maternal reference and its R-peaks;
% (2) the abdominal channel and its baseline; (3) the baseline-free channel and the EKS estimate of
% its maternal ECG; (4) the EKS residual, with its fetal R-peaks, against the reference fetal ECG.
% The maternal R-peaks (dotted lines) define the phase that the EKF follows.
z = t >= 2 & t <= 5;
zm = mpk(t(mpk) >= 2 & t(mpk) <= 5);
zf = fpk{3}(t(fpk{3}) >= 2 & t(fpk{3}) <= 5);
figure('Position', [100 100 1400 1100]);
ax = gobjects(1, 4);
ax(1) = subplot(4, 1, 1); hold on;
plot(t(z), ref(z), 'k', 'LineWidth', 0.8);
plot(t(zm), ref(zm), 'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
title('(1) Maternal R-peaks of the reference channel (peak\_det\_likelihood)');
legend('maternal reference', 'maternal R-peaks', 'Location', 'northeastoutside');
ax(2) = subplot(4, 1, 2); hold on;
plot(t(z), data(z), 'Color', 0.4 * [1 1 1], 'LineWidth', 0.8);
plot(t(z), bsline(z), 'Color', [1 0.5 0.05], 'LineWidth', 2);
title('(2) Abdominal channel: maternal and fetal ECG on a baseline');
legend('abdominal channel', 'baseline (two median filters)', 'Location', 'northeastoutside');
ax(3) = subplot(4, 1, 3); hold on;
plot(t(z), x(z), 'Color', 0.6 * [1 1 1], 'LineWidth', 1);
plot(t(z), ECG_eks(z), 'Color', [0.84 0.15 0.16], 'LineWidth', 1.5);
title('(3) The EKS estimate of the maternal ECG');
legend('baseline-free channel', 'EKS maternal estimate', 'Location', 'northeastoutside');
ax(4) = subplot(4, 1, 4); hold on;
plot(t(z), fref(z), 'Color', [0.12 0.47 0.71 0.5], 'LineWidth', 2);
plot(t(z), Denoised_eks(z), 'k', 'LineWidth', 0.8);
plot(t(zf), Denoised_eks(zf), 'g^', 'MarkerFaceColor', 'g', 'MarkerSize', 7);
title('(4) The residual: the fetal ECG'); xlabel('time (s)');
legend('reference fetal ECG', 'EKS residual', 'fetal R-peaks', 'Location', 'northeastoutside');
for k = 1 : 4
    xline(ax(k), t(zm), 'r:', 'HandleVisibility', 'off');
    ylabel(ax(k), 'amplitude (a.u.)'); grid(ax(k), 'on'); box(ax(k), 'on');
end
linkaxes(ax, 'x'); xlim(ax(1), [2 5]);

%% The EKF and EKS residuals over 10 s
% **Figure: the EKF (top) and EKS (bottom) residuals over the 10 s, with their fetal R-peaks.**
% Residual maternal QRS complexes remain at some maternal beats (dotted lines), larger in the
% causal EKF; the smoothed EKS residual is cleaner, but two of its smaller fetal beats are missed
% by the detector: they are among its candidates, and its refinement vote rejects them (with
% `REFINE_PEAKS` False all 23 are kept).
figure('Position', [100 100 1400 650]);
ax = gobjects(1, 2);
for k = 2 : 3
    ax(k - 1) = subplot(2, 1, k - 1); hold on;
    plot(t, sigs{k}, 'k', 'LineWidth', 0.6);
    plot(t(fpk{k}), sigs{k}(fpk{k}), 'g^', 'MarkerFaceColor', 'g', 'MarkerSize', 6);
    xline(t(mpk), 'r:', 'HandleVisibility', 'off');
    title(sprintf('%s residual (%d fetal R-peaks)', names{k}, length(fpk{k})));
    ylabel('amplitude (a.u.)'); grid on; box on;
    legend(sprintf('%s residual', names{k}), 'fetal R-peaks', 'Location', 'northeastoutside');
end
xlabel('time (s)'); linkaxes(ax);

%% Agreement with the reference fetal ECG
% **Figure: the fetal RR series of the two residuals and of the reference (left) and the
% correlation of each residual with the reference (right).** Both RR series follow the reference;
% each missed beat of the EKS residual shows as a doubled RR interval.
colors = {[0 0 0], [1 0.5 0.05], [0.12 0.47 0.71]};
styles = {'-', 's--', 'o--'};
figure('Position', [100 100 1400 450]);
subplot(1, 4, 1 : 3); hold on;
for k = 1 : 3
    p = fpk{k};
    plot(t(p(2:end)), 1000 * diff(p) / fs, styles{k}, 'Color', colors{k});
end
xlabel('time (s)'); ylabel('fetal RR interval (ms)'); title('Fetal RR series');
legend(names, 'Location', 'northwest'); grid on; box on;
subplot(1, 4, 4);
b = bar(categorical({'EKF', 'EKS'}), corr_(2:3), 'FaceColor', 'flat');
b.CData = [colors{2}; colors{3}];
ylim([0 1]); ylabel('correlation with the reference'); title('Residual against the reference'); grid on;

function [Xekf, Phat, Xeks, PSmoothed] = ekf_beat_model(x, peaks, beat_phase, phase, fs, bins, qscale, gamma)
% EKF/EKS of the ECG x with the Gaussian-kernel model of its mean beat
% (kernels initialized at the prominent extrema of the mean beat and fitted
% without interaction)
[ECGmean, ECGsd, meanphase] = avg_beat_calculator_phase_domain(x, beat_phase, bins, 1);
params = ecg_beat_fitter_gmm_gui(ECGmean, ECGsd, meanphase, '', '', struct('init_phases', 'extrema', 'interactive', false));
N = length(params)/3; % number of Gaussian kernels
fm = fs./diff(find(peaks)); % heart rate
w = mean(2*pi*fm); % average heart rate (rad/s)
wsd = std(2*pi*fm, 1); % heart rate standard deviation (rad/s)
sd0 = mean(ECGsd(1:round(length(ECGsd)/10)));
y = [phase ; x];
X0 = [-pi 0]';
P0 = [(2*pi)^2 0 ; 0 (10*max(abs(x))).^2];
Q = diag([(qscale(1)*params(1:N)).^2 (qscale(2)*ones(1,N)).^2 (qscale(3)*ones(1,N)).^2 wsd^2, (qscale(4)*sd0)^2]);
R = [(w/fs).^2/12 0 ; 0 sd0.^2];
[Xekf, Phat, Xeks, PSmoothed] = ecg_den_ekf_smoother(y, X0, P0, Q, R, [params w 0]', [0 0]', [params w fs], ...
    0.5, [], gamma, 3, 0); % innovation monitoring and observation covariance adaptation windows (s)
Xekf = Xekf(2,:);
Phat = squeeze(Phat(2,2,:))';
Xeks = Xeks(2,:);
PSmoothed = squeeze(PSmoothed(2,2,:))';
end
