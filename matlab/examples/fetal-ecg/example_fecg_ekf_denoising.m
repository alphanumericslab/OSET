% example_fecg_ekf_denoising - Extended Kalman filter/smoother (EKF/EKS) of the
%   Gaussian-kernel ECG model: the maternal ECG of an abdominal channel, a
%   fetal ECG after maternal cancellation, and an abdominal channel in colored
%   noise (with the error envelopes and their coverage).
%
% Revision History:
%   2006: First release (testFECGKalmanFilter1, testFECGKalmanFilter2 and
%       testMECGKalmanFilterRemoval)
%   2018: Modified
%   2026: The three legacy scripts are one example (snake_case); the
%       Gaussian kernels start at the prominent extrema of the mean beat and
%       are fitted without interaction (the legacy examples opened the
%       interactive beat fitter);
%       biosignal_noise_gen, peak_det_likelihood (2026, in place of peak_det_local_search: the same
%       R-peaks), phase_calculator and
%       avg_beat_calculator_phase_domain replace NoiseGenerator,
%       PeakDetection, PhaseCalculation and MeanECGExtraction. The maternal
%       R-peaks of channel 8 are detected after baseline wander removal (on
%       the raw channel, the baseline gave two false peaks and the EKF did
%       not follow the beats). Python twin:
%       python/examples/fetal-ecg/example_fecg_ekf_denoising.py
%   2026: Renamed from test_fecg_ekf_denoising (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2006
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% The extended Kalman filter (EKF) and smoother (EKS) of the Gaussian-kernel ECG model (Sameni et
% al., 2007) denoise an ECG beat by beat: each beat is modeled as a sum of Gaussian kernels in the
% cardiac phase domain, and the filter tracks the deviations of the actual beats from the model. The
% filter also returns the error covariance of the estimate, which gives confidence envelopes.
%
% The example applies the method (wrapped in the local helper `ekf_beat_model`: average beat,
% Gaussian-kernel fit and EKF/EKS) to three cases:
%
% 1. the maternal ECG of an abdominal channel;
% 2. a fetal ECG after the maternal ECG was cancelled (a low-SNR signal);
% 3. abdominal channel 1 (maternal and fetal ECG) with added colored noise at 15 dB SNR, where the
%    noiseless channel is known, so that the output SNR and the coverage of the error envelopes can be
%    measured.
%
% What to look for: in part 1, the EKS estimate of the maternal ECG (red) covers the channel, and
% the residual (blue: the channel minus the estimate) keeps the fetal ECG and the noise. In part 3,
% compare the SNR of the EKF (causal) and EKS (smoothed) outputs, and the percentage of the clean
% samples inside the 1, 2 and 3 sigma envelopes (about 68%, 95% and 99.7% for a well-calibrated
% Gaussian error). In this run both outputs are at about 7.7 to 7.9 dB, below the 15 dB of the noisy
% input, and the coverages are only about 30% to 85% (the decimals differ between MATLAB and Python,
% whose noise draws agree only statistically): the reference contains the fetal ECG of the abdominal
% channel, which the maternal beat model does not follow and removes with the noise, so the output
% is an estimate of the maternal ECG rather than of the whole channel. Try other process noise
% scales (`qscale`, the 7th argument of `ekf_beat_model`), or a thoracic channel (6 to 8), where the
% maternal ECG dominates.

clear
close all
clc

%% Maternal R-peaks
% The EKF needs the R-peaks: they define the cardiac phase (0 at each R-peak, growing linearly to
% $2\pi$ until the next one, wrapped to $(-\pi, \pi]$), the first state of the model, which tells the
% filter where each Gaussian kernel of the beat must appear. The maternal R-peaks are detected with
% `peak_det_likelihood` on the thoracic channel 8, where the maternal ECG dominates, after baseline
% wander removal (zero-phase lowpass at 0.7 Hz subtracted); they are used in parts 1 and 3. The
% detector settings: `filter_type` 'WAVELET' (the QRS-band wavelet details, its filter for raw ECG)
% and `PEAK_SIGN` 'AUTO' (the R-peak polarity is taken from the data).
%
% **Figure: the maternal R-peaks and the cardiac phase they define.** Top: the thoracic channel
% with the detected R-peaks; bottom: the phase, which drives the EKF.
rec = load('fetal_ecg_0001.mat');
fs = rec.fs;
mref = rec.data(8,:) - lp_filter_zero_phase(rec.data(8,:), .7/fs);
[~, ~, mind] = peak_det_likelihood(mref, fs, struct('filter_type', 'WAVELET', 'PEAK_SIGN', 'AUTO')); % consensus R-peaks
mpeaks = zeros(1, length(mref));
mpeaks(mind) = 1; % impulse train at the R-peaks
mphase = phase_calculator(mpeaks);
t = (0 : length(mref) - 1) / fs;
fprintf('%d maternal R-peaks, median RR %.0f ms\n', length(mind), 1000 * median(diff(mind)) / fs);
figure('Position', [100 100 1400 600]);
subplot(2, 1, 1);
plot(t, mref, 'k', 'LineWidth', 0.8); hold on;
plot(t(mind), mref(mind), 'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
ylabel('amplitude (units not documented)');
title('Maternal R-peaks (peak\_det\_likelihood) on the thoracic channel');
legend('thoracic channel 8', 'maternal R-peaks', 'Location', 'eastoutside'); grid on;
subplot(2, 1, 2);
plot(t, mphase, 'Color', [0.12 0.47 0.71]); hold on;
xline(t(mind), 'r', 'LineWidth', 0.5);
ylabel('cardiac phase (rad)'); xlabel('time (s)');
title('Cardiac phase defined by the R-peaks (0 at each R-peak): the first state of the EKF');
legend('cardiac phase', 'Location', 'eastoutside'); grid on;

%% Part 1: the maternal ECG of an abdominal channel
% The Gaussian-kernel model of the maternal beat, driven by the maternal phase, is tracked on
% abdominal channel 2.
%
% **Figure: the EKS estimate of the maternal ECG and the residual, 2 to 5 s.** Top: the channel and
% the EKS estimate, which follows each maternal beat (R-peaks marked); bottom: the residual (the
% channel minus the estimate), where the fetal beats (about every 0.45 s) and the noise remain.
data = rec.data(2,:);
x1 = data - lp_filter_zero_phase(data, .7/fs);
peaks = mpeaks;
phase = mphase;
[~, ~, Xeks1] = ekf_beat_model(x1, peaks, phase, phase, fs, 250, [.1 .05 .05 .01], 1);
z = t >= 2 & t <= 5;
zr = mind(t(mind) >= 2 & t(mind) <= 5);
figure('Position', [100 100 1400 650]);
ax1 = subplot(2, 1, 1);
plot(t(z), x1(z), 'Color', 0.6 * [1 1 1], 'LineWidth', 1.5); hold on;
plot(t(z), Xeks1(z), 'r', 'LineWidth', 1.5);
plot(t(zr), x1(zr), 'kv', 'MarkerFaceColor', 'k');
title('Maternal ECG estimated by the EKS');
legend('abdominal channel 2', 'EKS estimate of the maternal ECG', 'maternal R-peaks', 'Location', 'eastoutside');
ax2 = subplot(2, 1, 2);
plot(t(z), x1(z) - Xeks1(z), 'Color', [0.12 0.47 0.71]);
title('Residual: the fetal ECG and the noise'); xlabel('time (s)');
legend('residual (channel minus EKS estimate)', 'Location', 'eastoutside');
for ax = [ax1, ax2]
    ylabel(ax, 'amplitude (units not documented)'); grid(ax, 'on');
end
linkaxes([ax1, ax2]);
ax2.Position([1 3]) = ax1.Position([1 3]);

%% Part 2: a fetal ECG after maternal ECG cancellation
% The fetal R-peaks are detected on the fetal ECG itself, with `peak_det_likelihood`:
% `min_peak_distance` 0.15 s (fetal RR intervals stay above 0.3 s, so two fetal beats cannot fall in
% one window; the default, 0.2 s, is set for adult heart rates) and no zero padding at the record
% ends (`left_pad_len`, `right_pad_len` 0: this signal does not start at zero, and with the padding
% its first samples were taken for a beat).
%
% **Figure: the EKS estimate of the fetal ECG with its confidence envelopes, 3 s.** The envelopes
% (shaded: 1 sigma; dashed: 3 sigma) are narrow on the QRS complexes, where the model is
% well-defined, and wide between the beats, where the noise dominates.
rec2 = load('fetal_ecg_0025.mat');
data = rec2.data;
fs2 = rec2.fs;
time = (0:length(data)-1)/fs2;
x2 = data - lp_filter_zero_phase(data, .7/fs2);
[~, ~, fpk] = peak_det_likelihood(data, fs2, struct('filter_type', 'WAVELET', 'min_peak_distance', 0.15, ...
    'PEAK_SIGN', 'AUTO', 'left_pad_len', 0, 'right_pad_len', 0));
peaks = zeros(1, length(data));
peaks(fpk) = 1;
phase = phase_calculator(peaks);
[~, ~, Xeks2, PSmoothed2] = ekf_beat_model(x2, peaks, phase, phase, fs2, fs2/2, [.5 .2 .2 .2], 1);
fprintf('%d fetal R-peaks, median RR %.0f ms\n', length(fpk), 1000 * median(diff(fpk)) / fs2);
z = time >= 2 & time <= 5;
zr = fpk(time(fpk) >= 2 & time(fpk) <= 5);
sd = sqrt(PSmoothed2);
figure('Position', [100 100 1400 500]); hold on;
tz = time(z);
fill([tz, fliplr(tz)], [Xeks2(z) - sd(z), fliplr(Xeks2(z) + sd(z))], [0.84 0.15 0.16], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
plot(tz, x2(z), 'Color', 0.6 * [1 1 1], 'LineWidth', 1.5);
plot(tz, Xeks2(z), 'k', 'LineWidth', 2);
plot(tz, Xeks2(z) + 3 * sd(z), 'b--');
plot(tz, Xeks2(z) - 3 * sd(z), 'b--', 'HandleVisibility', 'off');
plot(time(zr), x2(zr), 'rv', 'MarkerFaceColor', 'r');
xlabel('time (s)'); ylabel('amplitude (units not documented)');
title('Fetal ECG denoised by the EKS, with confidence envelopes');
legend('\pm 1 sigma envelope', 'noisy fetal ECG', 'EKS output', '\pm 3 sigma envelope', 'fetal R-peaks', ...
    'Location', 'eastoutside'); grid on; box on;

%% Part 3: an abdominal channel in colored noise
% Colored noise (`biosignal_noise_gen`) at 15 dB SNR on abdominal channel 1, with the maternal
% phase of part 1; the output SNRs and the envelope coverages are printed.
%
% **Figure: the noisy channel and the EKF and EKS outputs against the original channel, 2 to 5 s.**
% Top: the noisy input; bottom: the outputs follow the maternal beats of the original channel but
% not its fetal beats (between the maternal beats), which is why their SNR stays below the input's.
s = rec.data(1,:) - lp_filter_zero_phase(rec.data(1,:), .7/fs);
SNR = 15;
SignalPower = mean(s.^2);
x3 = s + biosignal_noise_gen(1, SignalPower, SNR, length(s), fs, 1, 0)';
peaks = mpeaks;
phase = mphase;
[Xekf3, Phat3, Xeks3, PSmoothed3] = ekf_beat_model(x3, peaks, phase, phase, fs, 250, [.1 .05 .05 .05], 1);
coverage3 = zeros(2, 3); % percentage of the samples within 1, 2, 3 sigma (rows: EKF, EKS)
for k = 1 : 3
    coverage3(1, k) = 100*mean(abs(s - Xekf3) <= k*sqrt(Phat3));
    coverage3(2, k) = 100*mean(abs(s - Xeks3) <= k*sqrt(PSmoothed3));
end
coverage3
EKFsnr = 10*log10(mean(s.^2)/mean((s - Xekf3).^2))
EKSsnr = 10*log10(mean(s.^2)/mean((s - Xeks3).^2))
z = t >= 2 & t <= 5;
figure('Position', [100 100 1400 650]);
ax1 = subplot(2, 1, 1);
plot(t(z), x3(z), 'Color', 0.6 * [1 1 1]); hold on;
plot(t(z), s(z), 'k');
title('Abdominal channel 1 in colored noise');
legend(sprintf('noisy channel (%d dB SNR)', SNR), 'original channel', 'Location', 'eastoutside');
ax2 = subplot(2, 1, 2);
plot(t(z), s(z), 'k'); hold on;
plot(t(z), Xekf3(z), 'Color', [0.17 0.63 0.17], 'LineWidth', 1.5);
plot(t(z), Xeks3(z), 'Color', [0.84 0.15 0.16], 'LineWidth', 1.5);
title('EKF and EKS outputs: the maternal ECG of the channel'); xlabel('time (s)');
legend('original channel', sprintf('EKF output (%.1f dB)', EKFsnr), sprintf('EKS output (%.1f dB)', EKSsnr), ...
    'Location', 'eastoutside');
for ax = [ax1, ax2]
    ylabel(ax, 'amplitude (units not documented)'); grid(ax, 'on');
end
linkaxes([ax1, ax2]);
ax2.Position([1 3]) = ax1.Position([1 3]);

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
