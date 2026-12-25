% example_ar_noise_synthesis - Synthetic ECG noise from a time-variant AR model:
%   the AR coefficients of a real noise template (a mixture of MIT-BIH Noise
%   Stress Test Database records) are tracked by a Kalman filter and
%   smoother, and drive white noise.
%
% Revision History:
%   2008: First release (testSyntheticNoiseGenerator)
%   2026: Renamed (snake_case); biosignal_noise_gen and
%       tvar_identify_kalman replace NoiseGenerator and TimeVariantAR.
%       Python twin: python/examples/modeling/example_ar_noise_synthesis.py
%   2026: The template is resampled to 500 Hz before it is compared with
%       the synthetic noises (it was plotted at 360 Hz on a 500 Hz time
%       axis); spectrograms, band power, PSDs and tracked AR coefficients
%   2026: Renamed from test_ar_noise_synthesis (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Synthetic ECG noise from a time-variant AR model of a real noise template (Kalman filter/smoother)
% Realistic ECG noise (baseline wander, electrode movement and muscle artifacts) is non-stationary.
% To synthesize new noise with the same time-varying spectral content as a real noise record, a
% time-variant AR model is fitted to it: the AR coefficients are the state of a Kalman filter
% (`tvar_identify_kalman`), which tracks them sample by sample (random-walk model of the
% coefficients), and a Rauch-Tung-Striebel smoother refines them with the whole record. White noise
% filtered by the time-varying AR model then gives new noise realizations (Sameni et al., 2007).
%
% What to look for: the synthetic noises have new waveforms but the same kind of time-varying
% spectrum as the real template; the smoother gives smoother coefficient tracks than the filter. Try
% another AR order or another coefficient variance `q`.
%
% References: R. Sameni, G. D. Clifford, C. Jutten and M. B. Shamsollahi (2007), Multichannel ECG and
% noise modeling: application to maternal and fetal ECG signals, EURASIP Journal on Advances in Signal
% Processing, 2007, 043407, doi:10.1155/2007/43407. G. B. Moody, W. E. Muldrow and R. G. Mark (1984), A
% noise stress test for arrhythmia detectors, Computers in Cardiology, 11, 381-384 (the MIT-BIH Noise
% Stress Test Database, https://physionet.org/content/nstdb/1.0.0/).

clear
close all
clc

%% Parameters and the real noise template
% The noise template is a weighted mixture (weights 5, 1, 1) of the baseline wander, electrode
% movement and muscle artifact records of the MIT-BIH Noise Stress Test Database (NSTDB, 360 Hz),
% 30 s starting at sample 1000 (1-based). `biosignal_noise_gen` returns it with zero mean and unit
% power (signal power 1, SNR 0 dB), so the template and the synthetic noises below are in normalized
% units (n.u.: unit power), not in mV.
N = 10000; % number of samples: 20 s of synthetic noise per channel at 500 Hz
NumCh = 8; % number of channels
fs = 500; % sampling rate of the synthetic noise (Hz)
M = 10800; % the template: 30 s at 360 Hz
fs_template = 360; % sampling rate of the template (Hz)
w_bw = 5; % weight of the baseline wander noise in the template
w_em = 1; % weight of the electrode movement noise in the template
w_ma = 1; % weight of the muscle artifact noise in the template
template = biosignal_noise_gen(5, 1, 0, M, fs_template, [w_bw, w_em, w_ma], 1000);

%% Time-variant AR model
% A global AR(12) model (Yule-Walker) initializes the Kalman filter; the variance of the coefficient
% random walk `q` is the square of 5% of the largest global coefficient, the observation noise
% variance is `R` = 1 (n.u.^2) and the initial state covariance `p0` = 1e6 `q` (an uninformative
% prior around the global model).
order = 12; % AR model order
a0 = aryule(template, order); % a global AR model
q = (.05*max(abs(a0(2:end))))^2; % AR coefficients covariance
R = 1; % observation noise variance (n.u.^2)
p0 = 1e6*q; % covariance of the KF initial state
alpha = 1; % KF forgetting factor (no forgetting)
[Ahat, Asmoothed] = tvar_identify_kalman(template, order, a0(2:end)', q, R, p0, alpha);

%% Synthetic noise
% Eight channels of white noise filtered by the time-variant AR models (the filter and the smoother
% coefficients), normalized to unit variance and resampled from 360 Hz to 500 Hz. The template is
% resampled to 500 Hz too, and the same 20 s (after the first 100 samples) of all signals are kept.
noise1 = zeros(NumCh, N);
noise2 = zeros(NumCh, N);
for j = 1 : NumCh
    x = randn(1, M);
    y1 = zeros(M, 1);
    y2 = zeros(M, 1);
    for i = order+1 : M-1
        y1(i) = x(i) - Ahat(:, i)'*y1(i-1:-1:i-order); % KF
        y2(i) = x(i) - Asmoothed(:, i)'*y2(i-1:-1:i-order); % KS
    end
    n1 = resample((y1 - mean(y1))/std(y1), fs, fs_template);
    n2 = resample((y2 - mean(y2))/std(y2), fs, fs_template);
    noise1(j,:) = n1(101:N+100);
    noise2(j,:) = n2(101:N+100);
end
ref = resample(template(:)/std(template), fs, fs_template); % the template at 500 Hz
ref = ref(101:N+100)';
t = (0:N-1)/fs;

%% The template and two synthetic noises
% What to look for: the three traces share the same mixture of a slow baseline wander and bursts of
% faster noise, but the synthetic waveforms are new realizations, not copies of the template.
sigs = {ref, noise1(1,:), noise2(1,:)};
clr = {'k', [0 0.447 0.741], [0.85 0.325 0.098]};
lbls = {'(a) Real NSTDB noise template', '(b) Synthetic noise, channel 1 (Kalman filter AR model)', ...
    '(c) Synthetic noise, channel 1 (Kalman smoother AR model)'};
figure('Units', 'inches', 'Position', [1 1 14 7.5]);
for k = 1 : 3
    ax(k) = subplot(3, 1, k); %#ok<SAGROW>
    plot(t, sigs{k}, 'Color', clr{k}, 'LineWidth', 0.6);
    title(lbls{k});
    ylabel('amplitude (n.u.)');
    grid on
end
linkaxes(ax, 'xy');
xlabel('time (s)');
sgtitle('Synthetic noises look like the real template without copying it');

%% Time-varying spectra
% All three signals have unit variance. The template is a single deterministic record; each
% synthetic channel is a new realization of the same time-variant AR process.
%
% (a-c) Spectrograms (1 s Hamming windows, 50% overlap, 1024-point DFT, PSD in dB re 1 n.u.^2/Hz) of
% the template and of channel 1 of the two synthetic noises, 0 to 60 Hz. (d) The power of the
% 10-60 Hz band (electrode movement and muscle noise) in each 1 s window, for the template and for the
% eight channels of the Kalman smoother noise.
%
% What to look for: whether the changes of the wideband noise power of the template (louder at
% 0-2 s and 13-17 s, much quieter after 17 s) appear at the same times in the synthetic noises, i.e.
% whether the AR model tracks the non-stationarity of the template.
win = hamming(fs); % 1 s, symmetric
band = [10, 60]; % Hz
lbls = {'(a) Real template', '(b) Synthetic, Kalman filter', '(c) Synthetic, Kalman smoother'};
figure('Units', 'inches', 'Position', [1 1 14 11]);
ax = gobjects(4, 1);
for k = 1 : 3
    ax(k) = subplot(4, 1, k);
    [~, f, tt, P] = spectrogram(sigs{k}, win, fs/2, 1024, fs);
    imagesc(tt, f, 10*log10(P), [-60 10]);
    axis xy
    ylim([0 60]);
    ylabel('frequency (Hz)');
    title(lbls{k});
    cb = colorbar;
    cb.Label.String = 'PSD (dB re 1 n.u.^2/Hz)';
end
bp_ref = band_power(ref, win, fs, band);
bp_syn = zeros(NumCh, numel(bp_ref));
r1 = zeros(NumCh, 1);
r2 = zeros(NumCh, 1);
for j = 1 : NumCh
    bp_syn(j, :) = band_power(noise2(j, :), win, fs, band);
    c = corrcoef(bp_ref, band_power(noise1(j, :), win, fs, band));
    r1(j) = c(1, 2);
    c = corrcoef(bp_ref, bp_syn(j, :));
    r2(j) = c(1, 2);
end
ax(4) = subplot(4, 1, 4);
hold on
plot(tt, bp_syn', 'Color', [0.85 0.325 0.098 0.5], 'LineWidth', 0.6, 'HandleVisibility', 'off');
h1 = plot(tt, mean(bp_syn, 1), 'Color', [0.85 0.325 0.098], 'LineWidth', 2);
h2 = plot(tt, bp_ref, 'k', 'LineWidth', 2);
ylabel(sprintf('%d-%d Hz power (dB)', band));
title(sprintf('(d) Power of the %d-%d Hz band in 1 s windows', band));
xlabel('time (s)');
grid on
legend([h1, h2], {'synthetic (Kalman smoother), mean of 8 channels', 'real template'}, ...
    'Location', 'southwest', 'Orientation', 'horizontal');
linkaxes(ax, 'x');
xlim([tt(1), tt(end)]);
sgtitle('The synthetic noises follow the time-varying spectrum of the template');
fprintf(['correlation of the %d-%d Hz band power with the template, 8 channels: ', ...
    'Kalman filter %.2f to %.2f, Kalman smoother %.2f to %.2f\n'], band, min(r1), max(r1), min(r2), max(r2));

%% Average spectra
% The single-window spectrograms (a-c) are speckled by the variance of the estimate itself; the band
% power in (d) shows the point: the synthetic channels follow the slow changes of the template (the
% loud start, the peak at 16 s, the drop after 17 s), with correlations of about 0.5 to 0.85
% (printed above). They do not reproduce the fast 1 s fluctuations of the template, which are
% specific to this one record: the synthetic band power varies over a smaller range. A stationary
% AR model would give a flat band power.
%
% Welch PSDs (2 s Hamming windows, 50% overlap) of the template and of the eight synthetic channels
% (thin lines), with the mean of the eight synthetic PSDs (thick), on log-log axes.
%
% What to look for: whether the synthetic PSDs follow the template over the whole band.
[Pt, f] = pwelch(ref, 2*fs, fs, 2*fs, fs);
noises = {noise1, noise2};
names = {'Kalman filter', 'Kalman smoother'};
figure('Units', 'inches', 'Position', [1 1 14 5]);
ax2 = gobjects(2, 1);
for m = 1 : 2
    ax2(m) = subplot(1, 2, m);
    P = zeros(NumCh, numel(f));
    for j = 1 : NumCh
        P(j, :) = pwelch(noises{m}(j, :), 2*fs, fs, 2*fs, fs);
    end
    loglog(f(2:end), P(:, 2:end)', 'Color', [clr{m+1}, 0.4], 'LineWidth', 0.4, 'HandleVisibility', 'off');
    hold on
    loglog(f(2:end), mean(P(:, 2:end), 1), 'Color', clr{m+1}, 'LineWidth', 2);
    loglog(f(2:end), Pt(2:end), 'k', 'LineWidth', 1.5);
    xlim([0.5, fs/2]);
    xlabel('frequency (Hz)');
    title(['Synthetic noise from the ', names{m}, ' AR model']);
    grid on
    legend({['mean of the 8 synthetic channels (', names{m}, ')'], 'real template'}, 'Location', 'southwest');
end
linkaxes(ax2, 'y');
ylabel(ax2(1), 'PSD (n.u.^2/Hz)');
sgtitle('The synthetic noises have the average spectrum of the template');

%% Tracked AR coefficients
% The synthetic channels scatter around their mean, as independent realizations of a random process
% should. The means follow the template above 10 Hz, including the bump around 30 Hz, and the steep
% low-frequency slope of the baseline wander; between 1 and 8 Hz they lie above the template (by up
% to about a factor 5): an AR(12) model cannot fit the dip of the template there. Above 180 Hz (half
% the 360 Hz rate of the template) there is no energy left after the resampling.
%
% The first two AR coefficients a1(n) and a2(n) of the 30 s template (360 Hz) estimated by the Kalman
% filter and by the smoother, with the global Yule-Walker values (dotted).
%
% What to look for: the coefficients vary in time (the noise is non-stationary); the filter estimate
% is noisier and lags, the smoother estimate is smoother and uses the whole record.
t_template = (0:M-1)/fs_template;
figure('Units', 'inches', 'Position', [1 1 14 5.5]);
ax3 = gobjects(2, 1);
for k = 1 : 2
    ax3(k) = subplot(2, 1, k);
    plot(t_template, Ahat(k, :), 'Color', clr{2}, 'LineWidth', 0.6);
    hold on
    plot(t_template, Asmoothed(k, :), 'Color', clr{3}, 'LineWidth', 1.5);
    yline(a0(k+1), 'k:', 'LineWidth', 1.2);
    ylabel(sprintf('a%d (no unit)', k));
    title(sprintf('AR coefficient a%d', k));
    grid on
end
linkaxes(ax3, 'x');
xlabel('time (s)');
legend({'Kalman filter', 'Kalman smoother', 'global AR model (Yule-Walker)'}, ...
    'Location', 'southoutside', 'Orientation', 'horizontal');
sgtitle('The AR coefficients of the template change in time: the smoother tracks them with less noise');

%% Reading the coefficient tracks
% The global (dotted) values are the averages a stationary model would use; the tracked coefficients
% wander around them, and this time variation gives the changing noise power seen in the
% spectrograms. The filter estimate jumps at the start (the uninformative prior `p0`) and follows
% every local change; the smoother, which also uses the future samples, gives the slow trend.

function bp = band_power(sig, win, fs, band)
% Power of a band (dB re 1 n.u.^2) in each window of the spectrogram
[~, f, ~, P] = spectrogram(sig, win, fs/2, 1024, fs);
inband = f >= band(1) & f <= band(2);
bp = 10*log10(sum(P(inband, :), 1)*(f(2) - f(1)));
end
