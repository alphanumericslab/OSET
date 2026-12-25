% example_ecg_ekf_denoising - ECG denoising with the extended Kalman filter and
%   smoother (EKF/EKS) of the Gaussian-kernel ECG model, with the error
%   envelopes and their coverage.
%
%   Reference: R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford,
%   "A nonlinear Bayesian filtering framework for ECG denoising," IEEE
%   Trans. Biomed. Eng., 54(12):2172-2185, 2007.
%   https://doi.org/10.1109/TBME.2007.897817
%
% Revision History:
%   2006: First release (testECGKalmanFilter)
%   2026: Renamed (snake_case). The model parameters are fitted by
%       ecg_beat_fitter_gmm_auto_segments (the legacy example opened the
%       interactive beat fitter GUI; ecg_beat_fitter_gmm_gui can still be
%       used to adjust them). R-peaks by peak_det_likelihood; figures of the
%       noisy ECG, the kernel model, 3-beat and one-QRS zooms with the error
%       envelopes, the SNR and coverage bars and the effect of scaling Q.
%       Python twin: python/examples/ecg/example_ecg_ekf_denoising.py
%   2026: Renamed from test_ecg_ekf_denoising (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2006
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% ECG denoising with the extended Kalman filter and smoother of the Gaussian-kernel ECG model
% ECG denoising with the extended Kalman filter (EKF) and smoother (EKS) of the Gaussian-kernel ECG
% model (Sameni et al., 2007). This is the reference example of the method:
%
% 1. the R-peaks give the cardiac phase (`phase_calculator`), which is part of the observations;
% 2. the mean beat in the phase domain is modeled by Gaussian kernels
%    (`ecg_beat_fitter_gmm_auto_segments`);
% 3. the state of the filter is the phase and the ECG amplitude; the dynamical model moves the phase
%    at the heart rate and generates the ECG from the kernels, and the process noise (covariance `Q`)
%    allows random deviations of the kernel parameters and of the heart rate;
% 4. the EKF (causal) and EKS (forward-backward) estimate the clean ECG and its error variance.
%
% What to look for: the EKF and EKS outputs follow the clean ECG; the EKS is smoother and has a
% higher SNR. The error envelopes (1 and 3 standard deviations) contain the clean ECG most of the
% time; for a well-calibrated filter about 68%, 95% and 99.7% of the samples would lie within 1, 2
% and 3 sigma, and here the coverage is higher (the envelopes are conservative). The last figure
% shows the effect of scaling `Q`.
%
% Reference: R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear Bayesian
% filtering framework for ECG denoising," IEEE Trans. Biomed. Eng., 54(12):2172-2185, 2007,
% doi:10.1109/TBME.2007.897817.

clear
close all
clc

%% Noisy ECG
% Lead I of a 15-lead ECG (sample record ecg_0011, 1 kHz, in mV, first 15 s), baseline removed
% (zero-phase lowpass at 0.7 Hz subtracted), plus white Gaussian noise at 10 dB SNR (the noise
% power is a tenth of the ECG power). The R-peaks are detected on the noisy ECG by
% `peak_det_likelihood` (consensus peaks).
%
% What to look for: at 10 dB the P and T waves are buried in the noise, while the R-peaks are still
% detected on every beat.
rec = load('ecg_0011.mat');
data = rec.data(1, 1:15000);
fs = rec.fs;
t = (0:length(data)-1)/fs;
data1 = data - lp_filter_zero_phase(data, .7/fs); % baseline wander removal
SNR = 10; % noisy ECG at 10 dB SNR
NoisePower = mean(data1.^2) / 10^(SNR/10);
x = data1 + sqrt(NoisePower)*randn(size(data1));
[~, ~, r_peaks] = peak_det_likelihood(x, fs); % consensus R-peaks (1-based)
peaks = zeros(size(x));
peaks(r_peaks) = 1;

zoom = t >= 3 & t <= 6; % three beats
rz = r_peaks(zoom(r_peaks));
figure('Position', [50 50 1400 450]);
plot(t(zoom), x(zoom), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8); hold on;
plot(t(zoom), data1(zoom), 'k', 'LineWidth', 1.2);
plot(t(rz), x(rz), 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
grid on; xlabel('time (s)'); ylabel('amplitude (mV)'); axis tight; ylim(ylim + [-1 1]*0.2*diff(ylim));
legend(sprintf('noisy ECG (%d dB SNR)', SNR), 'clean ECG', 'R-peaks (peak\_det\_likelihood, noisy ECG)', 'Location', 'northeast', 'Orientation', 'horizontal');
title(sprintf('Lead I with white noise at %d dB SNR (3-6 s): the R-peaks are still detected', SNR));

%% Cardiac phase and the Gaussian-kernel model
% The mean beat of the noisy ECG over 250 phase bins and its Gaussian-kernel model
% (`ecg_beat_fitter_gmm_auto_segments`), the dynamical model of the filter.
%
% What to look for: averaging over the 15 beats removes most of the noise (the shaded band is the
% beat-to-beat standard deviation, dominated by the noise); the kernels (thin lines) add up to the
% model of the beat. The R-peak of the model is lower than that of the mean beat because the fitter
% models a smoothed copy of the beat (see `example_ecg_beat_fitter_gmm`); the filter corrects it with
% the observations.
phase = phase_calculator(peaks);
pphase = phase_shifter(phase, 0);
[ECGmean, ECGsd, meanphase] = avg_beat_calculator_phase_domain(x, pphase, 250, 1);
OptimumParams = ecg_beat_fitter_gmm_auto_segments(ECGmean, meanphase); % Gaussian-kernel model
N = length(OptimumParams)/3; % number of Gaussian kernels
fprintf('%d R-peaks; %d Gaussian kernels\n', numel(r_peaks), N);

figure('Position', [50 50 1000 600]);
fill([meanphase fliplr(meanphase)], [ECGmean - ECGsd fliplr(ECGmean + ECGsd)], [0.85 0.85 0.85], 'EdgeColor', 'none'); hold on;
h = plot(meanphase, ECGmean, 'k', 'LineWidth', 1.5);
for k = 1 : N
    hk = plot(meanphase, ecg_gen_from_phase(OptimumParams([k, N + k, 2*N + k]), meanphase), 'b', 'LineWidth', 0.6);
end
hm = plot(meanphase, ecg_gen_from_phase(OptimumParams, meanphase), 'r--', 'LineWidth', 1.5);
grid on; xlabel('cardiac phase (rad)'); ylabel('amplitude (mV)');
legend([findobj(gca, 'Type', 'patch'); h; hk; hm], {'mean beat \pm 1 SD', 'mean beat (noisy ECG)', 'Gaussian kernels', sprintf('model (%d kernels)', N)}, 'Location', 'northwest');
title('The mean beat and its Gaussian-kernel model: the dynamical model of the EKF/EKS');

%% EKF/EKS parameters and filtering
% The observation noise variance of the phase is that of a uniform quantization of the phase step,
% and that of the ECG is the variance of the mean beat in its first 10% (an isoelectric segment). The
% process noise covariance `Q` allows 10% deviations of the kernel amplitudes, 0.05 rad of the widths
% and centers, the beat-to-beat deviation of the heart rate and 5% of the isoelectric noise level,
% all variances scaled by `q_scale` = 10.
JJ = find(peaks);
fm = fs./diff(JJ); % heart rate
w = mean(2*pi*fm); % average heart rate (rad/s)
wsd = std(2*pi*fm, 1); % heart rate standard deviation (rad/s)
y = [phase ; x];
X0 = [-pi 0]';
P0 = [(2*pi)^2 0 ;0 (10*max(abs(x))).^2];
sd0 = mean(ECGsd(1:round(length(ECGsd)/10)));
q_scale = 10; % scale of the process noise variances
Q0 = diag([(.1*OptimumParams(1:N)).^2 (.05*ones(1,N)).^2 (.05*ones(1,N)).^2 (wsd)^2 , (.05*sd0)^2]);
Q = q_scale*Q0;
R = [(w/fs).^2/12 0 ;0 sd0.^2];
Wmean = [OptimumParams w 0]';
Vmean = [0 0]';
Inits = [OptimumParams w fs];
innov_wlen_s = 0.5; % innovations monitoring window length (s)
tau = []; % Kalman filter forgetting time ([]: no forgetting factor)
gamma = 1; % observation covariance adaptation rate (1: no adaptation)
r_adapt_wlen_s = 3; % window length for observation covariance adaptation (s)
[Xekf, Phat, Xeks, PSmoothed] = ecg_den_ekf_smoother(y, X0, P0, Q, R, Wmean, Vmean, Inits, innov_wlen_s, tau, gamma, r_adapt_wlen_s, 1);
Xekf = Xekf(2,:);
Phat = squeeze(Phat(2,2,:))';
Xeks = Xeks(2,:);
PSmoothed = squeeze(PSmoothed(2,2,:))';

%% Denoised ECG
% Three beats (3-6 s): (a) the EKF output and (b) the EKS output, each over the noisy ECG (gray) and
% the clean ECG (black).
%
% What to look for: both outputs recover the P and T waves that are hidden in the noisy ECG; the EKF
% output keeps more of the noise (it uses the past samples only), the EKS output is smoother.
figure('Position', [50 50 1400 700]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
outs = {Xekf, Xeks}; cols = {'g', 'r'}; names = {'EKF', 'EKS'};
ttl = {'(a) EKF (causal) output', '(b) EKS (forward-backward) output'};
for k = 1 : 2
    ax(k) = nexttile; %#ok<SAGROW>
    plot(t(zoom), x(zoom), 'Color', [0.75 0.75 0.75], 'LineWidth', 0.8); hold on;
    plot(t(zoom), data1(zoom), 'k', 'LineWidth', 2);
    plot(t(zoom), outs{k}(zoom), cols{k}, 'LineWidth', 1);
    grid on; ylabel('amplitude (mV)'); axis tight; ylim(ylim + [-1 1]*0.15*diff(ylim));
    legend('noisy ECG', 'clean ECG', [names{k} ' output'], 'Location', 'northeast', 'Orientation', 'horizontal');
    title(ttl{k});
end
linkaxes(ax, 'xy');
xlabel('time (s)');
sgtitle('ECG denoising with the EKF and EKS (3-6 s)');

%% Error envelopes
% (a) One QRS complex (0.1 s before to 0.15 s after an R-peak): the EKS output with its 1 and 3 sigma
% envelopes ($\pm\sqrt{P}$ and $\pm 3\sqrt{P}$, `PSmoothed` being the smoother's error variance of the
% ECG state) and the clean ECG. (b) The EKS error (clean minus EKS) over 3-6 s with the same
% envelopes centered on zero.
%
% What to look for: the clean ECG stays inside the 3 sigma envelope, which widens on the QRS complex
% where the model is least certain (outside the QRS the envelopes are about 0.02 and 0.06 mV, too
% thin to see at the scale of a whole beat); the error stays mostly within 1 sigma.
[~, i0] = min(abs(t(r_peaks) - 4.5));
r0 = r_peaks(i0); % the R-peak closest to 4.5 s
beat = t >= t(r0) - 0.1 & t <= t(r0) + 0.15;
sd_eks = sqrt(PSmoothed);
band = @(tt, lo, hi, col, a) fill([tt fliplr(tt)], [lo fliplr(hi)], col, 'FaceAlpha', a, 'EdgeColor', 'none');
figure('Position', [50 50 1400 800]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile;
band(t(beat), Xeks(beat) - 3*sd_eks(beat), Xeks(beat) + 3*sd_eks(beat), 'm', 0.15); hold on;
band(t(beat), Xeks(beat) - sd_eks(beat), Xeks(beat) + sd_eks(beat), 'c', 0.4);
plot(t(beat), data1(beat), 'k', 'LineWidth', 1.5);
plot(t(beat), Xeks(beat), 'r', 'LineWidth', 1);
grid on; xlabel('time (s)'); ylabel('amplitude (mV)'); axis tight; ylim(ylim + [-1 1]*0.25*diff(ylim));
legend('EKS \pm 3\sigma', 'EKS \pm 1\sigma', 'clean ECG', 'EKS output', 'Location', 'northeast', 'NumColumns', 2);
title('(a) One QRS complex: the EKS output and its error envelopes');
nexttile;
band(t(zoom), -3*sd_eks(zoom), 3*sd_eks(zoom), 'm', 0.15); hold on;
band(t(zoom), -sd_eks(zoom), sd_eks(zoom), 'c', 0.4);
plot(t(zoom), data1(zoom) - Xeks(zoom), 'k', 'LineWidth', 0.8);
grid on; xlabel('time (s)'); ylabel('amplitude (mV)'); axis tight; ylim(ylim + [-1 1]*0.25*diff(ylim));
legend('\pm 3\sigma', '\pm 1\sigma', 'error: clean ECG minus EKS output', 'Location', 'northeast', 'Orientation', 'horizontal');
title('(b) EKS error and its envelopes (3-6 s)');

%% Envelope coverage and SNR
% The percentage of the clean ECG samples within the k sigma envelopes (k = 1, 2, 3) of the EKF and
% EKS, and the output SNRs (clean ECG power over the power of the error), printed and drawn.
coverage = zeros(2, 3); % rows: EKF, EKS; columns: 1, 2, 3 sigma
for k = 1 : 3
    coverage(1, k) = 100*mean(abs(data1 - Xekf) <= k*sqrt(Phat));
    coverage(2, k) = 100*mean(abs(data1 - Xeks) <= k*sqrt(PSmoothed));
end
EKFsnr = 10*log10(mean(data1.^2)/mean((data1-Xekf).^2));
EKSsnr = 10*log10(mean(data1.^2)/mean((data1-Xeks).^2));
disp('coverage (%) within 1, 2, 3 sigma (rows: EKF, EKS) ='); disp(round(coverage, 2));
fprintf('input SNR = %d dB, EKFsnr = %.2f dB, EKSsnr = %.2f dB\n', SNR, EKFsnr, EKSsnr);
fprintf('RMS error of the EKS / mean envelope sigma = %.2f\n', sqrt(mean((data1 - Xeks).^2))/sqrt(mean(PSmoothed)));

% What to look for: (a) the EKF improves the SNR by about 8 dB and the EKS by about 10 dB; (b) the
% coverage is above the 68/95/99.7% of a calibrated Gaussian error: the envelopes are conservative
% (the estimated error variance is larger than the actual one, as the printed RMS error over the
% mean envelope shows), partly because `Q` is scaled up by `q_scale`.
figure('Position', [50 50 1200 450]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile;
snrs = [SNR EKFsnr EKSsnr];
hb = bar(categorical({'noisy input', 'EKF output', 'EKS output'}, {'noisy input', 'EKF output', 'EKS output'}), snrs, 'FaceColor', 'flat');
hb.CData = [0.6 0.6 0.6; 0 0.5 0; 1 0 0];
text(1:3, snrs, compose('%.1f dB', snrs), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
ylabel('SNR (dB)'); ylim([0 1.2*max(snrs)]); grid on;
title('(a) Output SNR');
nexttile;
cov3 = [68.27 95.45 99.73; coverage(1,:); coverage(2,:)]';
hb = bar(1:3, cov3);
hb(1).FaceColor = [0.7 0.7 0.7]; hb(2).FaceColor = [0 0.5 0]; hb(3).FaceColor = [1 0 0];
for j = 1 : 3
    text(hb(j).XEndPoints, hb(j).YEndPoints, compose('%.1f', hb(j).YData), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
end
set(gca, 'XTickLabel', {'1 sigma', '2 sigma', '3 sigma'});
ylabel('samples within the envelope (%)'); ylim([50 112]); grid on;
legend('calibrated Gaussian', 'EKF', 'EKS', 'Location', 'northwest', 'Orientation', 'horizontal');
title('(b) Envelope coverage');

%% Effect of scaling Q
% The EKF and EKS are run again with `Q` = `q_scale` x the base covariance, for `q_scale` from 0.1
% to 1000 (10 is the value used above).
%
% What to look for: a small `Q` trusts the model (the mean beat) and smooths the beat-to-beat changes
% away, a large `Q` trusts the observations and lets the noise through; the output SNR is largest
% in between, here at `q_scale` = 1 (about 2 dB above the value 10 of the legacy demo, which is kept
% above). The best `Q` depends on the record and on the noise level.
q_scales = [0.1 1 10 100 1000];
snr_q = zeros(numel(q_scales), 2); % columns: EKF, EKS
for i = 1 : numel(q_scales)
    [xf, ~, xs] = ecg_den_ekf_smoother(y, X0, P0, q_scales(i)*Q0, R, Wmean, Vmean, Inits, innov_wlen_s, tau, gamma, r_adapt_wlen_s, 1);
    snr_q(i, :) = [10*log10(mean(data1.^2)/mean((data1 - xf(2,:)).^2)), 10*log10(mean(data1.^2)/mean((data1 - xs(2,:)).^2))];
    fprintf('q_scale = %7g: EKF %5.2f dB, EKS %5.2f dB\n', q_scales(i), snr_q(i, 1), snr_q(i, 2));
end

figure('Position', [50 50 700 450]);
semilogx(q_scales, snr_q(:, 1), 'go-', q_scales, snr_q(:, 2), 'rs-'); hold on;
yline(SNR, '--', 'Color', [0.5 0.5 0.5]);
xline(q_scale, 'k:');
grid on; xlabel('q\_scale (Q = q\_scale x base covariance)'); ylabel('output SNR (dB)');
title('Output SNR versus the process noise scale');
legend('EKF', 'EKS', 'input SNR', sprintf('q\\_scale used above (%d)', q_scale), 'Location', 'southwest');
