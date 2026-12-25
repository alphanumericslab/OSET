% example_ecg_removal_from_eeg - Removal of the ECG artifact from an EEG channel
%   (AF8) by the extended Kalman filter/smoother of the Gaussian-kernel model
%   of the artifact, synchronized with the R-peaks of the ECG channel.
%
% Revision History:
%   2008: First release (testECGRemovalFromEEG)
%   2026: Renamed (snake_case); the Gaussian kernels start at the prominent
%       extrema of the mean artifact beat and are fitted without interaction
%       (the legacy example opened the interactive beat fitter);
%       baseline_sliding_window_twice, peak_det_local_search,
%       phase_calculator, phase_shifter and avg_beat_calculator_phase_domain
%       replace BaseLine2, PeakDetection, PhaseCalculation, PhaseShifting and
%       MeanECGExtraction. Python twin:
%       python/examples/eeg/example_ecg_removal_from_eeg.py
%   2026: Zoom on a few beats and beat-locked average of AF8 before and
%       after the removal (the reduction of the artifact, in dB); axis labels
%   2026: Renamed from test_ecg_removal_from_eeg (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Removal of the ECG artifact from an EEG channel (AF8) by the EKF/EKS of its Gaussian-kernel model
% The ECG is a common artifact of EEG recordings, in particular on electrodes close to large
% vessels or with a reference near the neck. Because the ECG is quasi-periodic, its contribution to
% an EEG channel can be modeled and estimated beat by beat, and then subtracted.
%
% This example models the ECG artifact of channel AF8 with the Gaussian-kernel ECG model and
% estimates it with the extended Kalman filter and smoother (EKF/EKS, `ecg_den_ekf_smoother`). The
% model is driven by the cardiac phase, computed from the R-peaks of the simultaneously recorded
% ECG channel:
%
% 1. baseline removal and R-peak detection on the ECG channel;
% 2. cardiac phase (`phase_calculator`), shifted so that the beat is centered (`phase_shifter`);
% 3. the average artifact beat of AF8 in the phase domain (`avg_beat_calculator_phase_domain`) and its
%    Gaussian-kernel model (`ecg_beat_fitter_gmm_gui`, used non-interactively, with kernels
%    initialized at the extrema of the average beat);
% 4. the EKF/EKS estimate of the artifact, which follows the beat-to-beat changes of the ECG.
%
% What to look for: the 3-D plots of each channel versus the cardiac phase (the artifact appears as a
% repeating pattern along the phase axis), AF8 with and without its estimated artifact, the zoom on
% a few beats where the cancelled deflections follow each R-peak, and the beat-locked average of AF8,
% whose reduction quantifies the removal. Try the EKF estimate (`artifact_ekf`, causal) instead of the
% EKS one (`artifact_eks`, smoothed) in the zoom and the average.

clear
close all
clc

%% Data, baseline removal and R-peaks
% Three channels (Cz, AF8 and the ECG); the baseline of each channel is removed by two median
% filters (`baseline_sliding_window_twice`, 0.3 and 0.6 s), and the R-peaks are detected on the ECG
% channel.
rec = load('eeg_ecg_0001.mat');
dat = rec.data(:, 1:25000); % the channels Cz, AF8 and ECG
fs = rec.fs;
t = (0:size(dat, 2)-1)/fs;
dat1 = dat(1,:) - baseline_sliding_window_twice(dat(1,:), fs*.3, fs*.6, 'md'); % Cz
dat2 = dat(2,:) - baseline_sliding_window_twice(dat(2,:), fs*.3, fs*.6, 'md'); % AF8
dat3 = dat(3,:) - baseline_sliding_window_twice(dat(3,:), fs*.3, fs*.6, 'md'); % ECG

%% Cardiac phase and the artifact model
% The cardiac phase goes from $-\pi$ to $\pi$ between consecutive R-peaks. The artifact beat of AF8
% is averaged in the phase domain and modeled by a sum of Gaussian kernels (amplitude, width and
% center in phase of each kernel).
peaks = peak_det_local_search(dat3, 1.2/fs);
phase = phase_calculator(peaks);
phase1 = phase_shifter(phase, -pi/2.5);

% Gaussian-kernel model of the ECG artifact of AF8
[mn2, sd2, Phasemn2] = avg_beat_calculator_phase_domain(dat2, phase1, fs, 1);
ParamsChannel2 = ecg_beat_fitter_gmm_gui(mn2, sd2, Phasemn2, '', '', struct('init_phases', 'extrema', 'interactive', false));
N = length(ParamsChannel2)/3; % number of Gaussian kernels

%% EKF/EKS of the artifact
% The state of the Kalman filter is the cardiac phase and the artifact amplitude; the process noise
% covariance `Q` allows small changes of the kernel parameters and of the heart rate, and the
% observation noise covariance `R` is set from the variance of the beats.
% EKF/EKS of the artifact
fm = fs./diff(find(peaks)); % heart rate
w = mean(2*pi*fm); % average heart rate (rad/s)
wsd = std(2*pi*fm, 1); % heart rate standard deviation (rad/s)
y = [phase1 ; dat2]; % observation vector
X0 = [-pi 0]'; % initial state vector
P0 = [(2*pi)^2 0 ;0 (10*max(abs(dat2))).^2]; % covariance matrix of the initial state vector
Q = diag([(.1*ParamsChannel2(1:N)).^2 (.05*ones(1,N)).^2 (.05*ones(1,N)).^2 (wsd)^2, (.01*mean(sd2(1:round(end/10))))^2]); % process noise covariance matrix
R = [(w/fs).^2/12 0 ;0 (mean(sd2(1:round(end/10)))).^2]; % observation noise covariance matrix
Wmean = [ParamsChannel2 w 0]'; % mean of the process noise vector
Vmean = [0 0]'; % mean of the observation noise vector
Inits = [ParamsChannel2 w fs]; % parameters for initializing the KF
innov_wlen_s = 0.5; % innovations monitoring window length (s)
tau = []; % Kalman filter forgetting time ([]: no forgetting factor)
gamma = 1; % observation covariance adaptation rate (1: no adaptation)
r_adapt_wlen_s = 3; % window length for observation covariance adaptation (s)
[Xekf, Phat, Xeks, PSmoothed] = ecg_den_ekf_smoother(y, X0, P0, Q, R, Wmean, Vmean, Inits, innov_wlen_s, tau, gamma, r_adapt_wlen_s, 1);
artifact_ekf = Xekf(2,:);
artifact_eks = Xeks(2,:);

%% Results
% Each channel versus the cardiac phase (the angle of the horizontal plane) and its amplitude
% (vertical axis): the ECG artifact appears as a pattern that repeats at the same phase in every
% beat. It is strong on the ECG channel, visible on AF8, and much weaker on Cz.
channels = {dat1, dat2, dat3};
names = {'Cz', 'AF8', 'the ECG'};
for k = 1 : 3
    [X, Y, Z] = pol2cart(phase1, 1, channels{k});
    figure('Units', 'inches', 'Position', [1 1 6 5]);
    plot3(X, Y, Z, 'LineWidth', 0.5);
    grid on
    xlabel('cos(cardiac phase)'); ylabel('sin(cardiac phase)'); zlabel('Amplitude (record units)');
    title([names{k} ' versus the cardiac phase']);
end

%%
% AF8 before and after the removal of its ECG artifact over the 100 s, without and with the removal
% of the baseline wander (the artifact model is fitted on the baseline-removed channel).
sigs = {dat(2,:), dat2};
titles = {'without', 'with'};
for k = 1 : 2
    figure('Units', 'inches', 'Position', [1 1 14 4.5]);
    plot(t, sigs{k}); hold on
    plot(t, sigs{k} - artifact_ekf, 'g');
    plot(t, sigs{k} - artifact_eks, 'r');
    grid on
    legend('Noisy', 'Denoised with EKF', 'Denoised with EKS', 'Location', 'eastoutside');
    xlabel('Time (s)'); ylabel('AF8 (record units)');
    title(['AF8, EKF and EKS denoising, ' titles{k} ' baseline wander removal']);
end

%% Zoom on a few beats
% Three seconds of the record: the ECG channel with its R-peaks (dashed lines, repeated on every
% panel), AF8 before and after the removal (EKS), and the removed artifact. The artifact of AF8 is a
% slow wave about 100 to 250 ms after each R-peak (the R-peaks are the sharp negative deflections of
% this ECG lead); after the removal, these deflections are largely removed and the EEG between the
% beats is unchanged.
zoom = [60, 63]; % s
iz = t >= zoom(1) & t < zoom(2);
r_times = (find(peaks) - 1)/fs;
r_zoom = r_times(r_times >= zoom(1) & r_times < zoom(2));
figure('Units', 'inches', 'Position', [1 1 14 7.5]);
tl = tiledlayout(3, 1);
ax1 = nexttile; plot(t(iz), dat3(iz), 'k');
ylabel('ECG (record units)'); title('ECG channel and its R-peaks');
ax2 = nexttile; plot(t(iz), dat2(iz), 'Color', [0.6 0.6 0.6]); hold on
plot(t(iz), dat2(iz) - artifact_eks(iz), 'r');
ylabel('AF8 (record units)'); title('AF8 before and after the ECG removal');
legend('AF8 before', 'AF8 after (EKS)', 'Location', 'eastoutside');
ax3 = nexttile; plot(t(iz), artifact_eks(iz), 'b');
ylabel('Artifact (record units)'); title('Removed ECG artifact (EKS estimate)');
xlabel('Time (s)');
for a = [ax1, ax2, ax3]
    for r = r_zoom
        xline(a, r, 'k--', 'LineWidth', 0.7, 'HandleVisibility', 'off');
    end
    grid(a, 'on');
end
linkaxes([ax1, ax2, ax3], 'x');

%% Beat-locked average
% The average of AF8 over all the beats, time-locked to the R-peaks (-0.3 to 0.5 s), before and after
% the removal: the averaging keeps what is synchronous with the heart beat, i.e. the artifact and its
% residual. The ratio of their RMS values quantifies the reduction of the artifact (6.5 dB here); a
% residual remains at the largest deflection of the artifact, about 170 ms after the R-peak.
b_pre = round(0.3*fs); b_post = round(0.5*fs);
r_idx = find(peaks);
r_idx = r_idx(r_idx - b_pre >= 1 & r_idx + b_post - 1 <= length(dat2));
tb_ms = (-b_pre : b_post-1)/fs*1000;
clean2 = dat2 - artifact_eks;
seg_before = zeros(numel(r_idx), b_pre + b_post); seg_after = seg_before;
for k = 1 : numel(r_idx)
    seg_before(k, :) = dat2(r_idx(k) - b_pre : r_idx(k) + b_post - 1);
    seg_after(k, :) = clean2(r_idx(k) - b_pre : r_idx(k) + b_post - 1);
end
avg_before = mean(seg_before, 1);
avg_after = mean(seg_after, 1);
reduction_db = 20*log10(std(avg_before)/std(avg_after));
fprintf('%d beats; RMS of the beat-locked average of AF8 reduced by %.1f dB\n', numel(r_idx), reduction_db);
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
plot(tb_ms, avg_before, 'Color', [0.5 0.5 0.5], 'LineWidth', 2); hold on
plot(tb_ms, avg_after, 'r', 'LineWidth', 2);
xline(0, 'k--', 'LineWidth', 0.7);
xlabel('Time re R-peak (ms)'); ylabel('AF8, beat average (record units)');
title(sprintf('Beat-locked average of AF8: the artifact is reduced by %.1f dB', reduction_db));
legend('before', 'after (EKS)', 'Location', 'eastoutside'); grid on
