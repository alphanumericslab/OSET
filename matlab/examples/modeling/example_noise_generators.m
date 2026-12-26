% example_noise_generators - The noise models of biosignal_noise_gen added to an
%   ECG: white, colored (1/f^beta), real muscle artifact, electrode motion
%   and baseline wander (MIT-BIH Noise Stress Test Database) and their mixture.
%
% Revision History:
%   2007: First release (testNoiseGenerator and testNoiseGenerator2)
%   2026: The two legacy scripts are one example (snake_case);
%       biosignal_noise_gen replaces NoiseGenerator and the inline noise
%       models of testNoiseGenerator (the same models). Python twin:
%       python/examples/modeling/example_noise_generators.py
%   2026: Lead II of ecg_0011 (mV) replaces ecg_0001 (undocumented units);
%       noisy ECGs and noises in separate 3 s panels, noise spectra and the
%       share of the noise power per band
%   2026: Renamed from test_noise_generators (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2007
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% `biosignal_noise_gen` generates the noise types commonly used to test ECG processing methods, scaled
% to a given SNR with respect to a signal power (Sameni et al., 2007):
%
% * 0: white Gaussian noise;
% * 1: colored Gaussian noise with a $1/f^\beta$ spectrum;
% * 2, 3, 4: real muscle artifact, electrode movement and baseline wander records of the MIT-BIH Noise
%   Stress Test Database (NSTDB; Moody et al., 1984), starting at a given sample;
% * 5: a weighted mixture of the three real noises.
%
% What to look for: all six noises have the same power (5 dB below the ECG), yet they corrupt the ECG
% very differently, because they put that power in different frequency bands.
%
% References: G. B. Moody, W. E. Muldrow and R. G. Mark (1984), A noise stress test for arrhythmia
% detectors, Computers in Cardiology, 11, 381-384 (database: https://physionet.org/content/nstdb/1.0.0/).
% R. Sameni, G. D. Clifford, C. Jutten and M. B. Shamsollahi (2007), Multichannel ECG and noise
% modeling: application to maternal and fetal ECG signals, EURASIP Journal on Advances in Signal
% Processing, 2007, 043407, doi:10.1155/2007/43407.

clear
close all
clc

%% ECG and noise parameters
% Lead II of the sample record ecg_0011 (PTB Diagnostic ECG Database, 1 kHz, in mV), the first 20 s,
% with its baseline removed (zero-phase lowpass at 0.7 Hz subtracted). Each noise is scaled so that
% its power is 5 dB below the power of this ECG; the noises are therefore in mV too.
rec = load('ecg_0011.mat');
fs = rec.fs;
N = round(20*fs); % 20 s
ecg = rec.data(strcmp(strsplit(rec.channel_names, ','), 'ii'), 1:N);
data = ecg - lp_filter_zero_phase(ecg, .7/fs); % baseline wander removal
t = (0:N-1)/fs;
SNR = 5; % dB
SignalPower = mean(data.^2); % mV^2
beta = 1.5; % noise color (for the colored noise)
w_bw = 1; % weight of the baseline wander noise in the mixture
w_em = 1; % weight of the electrode movement noise in the mixture
w_ma = 1; % weight of the muscle artifact noise in the mixture

%% The six noise types
noise0 = biosignal_noise_gen(0, SignalPower, SNR, N, 1);
noise1 = biosignal_noise_gen(1, SignalPower, SNR, N, fs, beta, 10);
noise2 = biosignal_noise_gen(2, SignalPower, SNR, N, fs, 1);
noise3 = biosignal_noise_gen(3, SignalPower, SNR, N, fs, 100);
noise4 = biosignal_noise_gen(4, SignalPower, SNR, N, fs, 100);
noise5 = biosignal_noise_gen(5, SignalPower, SNR, N, fs, [w_bw, w_em, w_ma], 1000);
noises = {noise0(:)', noise1(:)', noise2(:)', noise3(:)', noise4(:)', noise5(:)'};
names = {'White Gaussian noise', sprintf('Colored Gaussian noise (1/f^{%g})', beta), 'Real muscle artifact (MA)', ...
    'Real electrode movement (EM)', 'Real baseline wander (BW)', 'Mixture of BW, EM and MA'};
pw = cellfun(@(n) 10*log10(mean(n.^2)/SignalPower), noises);
fprintf('noise power / ECG power (dB): %s\n', strjoin(compose('%.1f', pw), ', '));

%% The noisy ECGs
% A 3 s window (10-13 s) of the clean ECG and of the ECG plus each noise, on the same amplitude
% scale.
%
% What to look for: in this 3 s excerpt at 5 dB SNR, compare the high-frequency fluctuations between
% beats and the visibility of the P, QRS and T waves. White noise adds fluctuations at all
% frequencies, which obscure the P waves; the muscle artifact and the mixture add bursts of fast
% oscillations that can be mistaken for small waves; the baseline wander, the electrode movement and
% the colored noise mainly shift the trace slowly, and the P, QRS and T waves remain visible in this
% short window.
win = t >= 10 & t <= 13;
colors = lines(7);
figure('Units', 'inches', 'Position', [1 1 14 15.4]);
ax = gobjects(7, 1);
ax(1) = subplot(7, 1, 1);
plot(t(win), data(win), 'k', 'LineWidth', 1);
title('Clean ECG (lead II)');
for k = 1 : 6
    ax(k+1) = subplot(7, 1, k+1);
    plot(t(win), data(win) + noises{k}(win), 'Color', colors(k, :), 'LineWidth', 0.8);
    title(sprintf('ECG + %s, SNR %d dB', names{k}, SNR));
end
for k = 1 : 7
    ylabel(ax(k), 'amplitude (mV)');
    grid(ax(k), 'on');
end
linkaxes(ax, 'xy');
xlabel('time (s)');
sgtitle(sprintf('The same SNR (%d dB) has very different effects on the ECG', SNR));

%% The noises alone
% All six noisy ECGs carry exactly the same noise power (printed above), and the QRS complexes stay
% visible in every case, but the P and T waves are blurred by some noises and untouched by others: an
% SNR alone does not say how hard a noisy ECG is to process.
%
% The six noises over the same 3 s, without the ECG, on the same scale as above.
%
% What to look for: the waveforms that the eye could not separate from the ECG above: fast
% fluctuations (white), bursts of oscillations on a slow drift (muscle artifact, mixture), slow
% drifts (baseline wander, electrode movement, colored noise).
figure('Units', 'inches', 'Position', [1 1 14 13.2]);
ax = gobjects(6, 1);
for k = 1 : 6
    ax(k) = subplot(6, 1, k);
    plot(t(win), noises{k}(win), 'Color', colors(k, :), 'LineWidth', 0.8);
    title(names{k});
    ylabel('amplitude (mV)');
    grid on
end
linkaxes(ax, 'xy');
xlabel('time (s)');
sgtitle(sprintf('The six noises at the same power (%d dB below the ECG)', SNR));

%% Noise spectra
% The real NSTDB noises are deterministic segments of the 30 s records (the same start sample gives
% the same noise); the white and colored noises are random (seeded here).
%
% Welch PSDs (4 s Hamming windows, 50% overlap) of the six noises and of the clean ECG, on log-log
% axes, with a $1/f^{1.5}$ reference slope (dotted) through the colored noise.
%
% What to look for: the white noise is flat, the colored noise follows the $1/f^\beta$ slope, the
% baseline wander falls steeply above 1 Hz, and the muscle artifact keeps a plateau over 10-200 Hz,
% overlapping the QRS band of the ECG.
L = round(4*fs);
figure('Units', 'inches', 'Position', [1 1 14 6]);
lbl = {};
for k = 1 : 6
    [p, f] = pwelch(noises{k}, L, L/2, L, fs);
    loglog(f(2:end), p(2:end), 'Color', colors(k, :), 'LineWidth', 1.2);
    hold on
    lbl{end+1} = names{k}; %#ok<SAGROW>
    if k == 2
        [~, i10] = min(abs(f - 10));
        loglog(f(2:end), p(i10)*(f(2:end)/f(i10)).^-beta, 'k:', 'LineWidth', 1.5);
        lbl{end+1} = sprintf('reference slope 1/f^{%g}', beta); %#ok<SAGROW>
    end
end
[p, f] = pwelch(data, L, L/2, L, fs);
loglog(f(2:end), p(2:end), 'k', 'LineWidth', 2);
lbl{end+1} = 'clean ECG';
xlim([0.25, fs/2]);
ylim([1e-10, 1]);
xlabel('frequency (Hz)');
ylabel('PSD (mV^2/Hz)');
grid on
legend(lbl, 'Location', 'eastoutside');
title('Equal noise powers, very different spectra');

%% Where the noise power goes
% All the noises have the same total power, but the white noise spreads it evenly up to 500 Hz, far
% above the ECG, while the real NSTDB noises and the colored noise put most of it below 1 Hz. The real
% noises vanish above 180 Hz: the NSTDB records are sampled at 360 Hz (resampled to 1 kHz here).
%
% The share of the power of each noise below 0.7 Hz (removed by the usual baseline filter), in the
% 0.7-40 Hz band of the ECG waves, and above 40 Hz (removed by the usual lowpass filter), from the
% PSDs above.
%
% What to look for: the share of each noise that falls in the band of the ECG, which a filter cannot
% remove without distorting the ECG.
edges = [0, 0.7, 40]; % lower band edges (Hz); the last band ends at fs/2
band_names = {'below 0.7 Hz', '0.7-40 Hz (ECG band)', 'above 40 Hz'};
share = zeros(6, 3);
for k = 1 : 6
    [p, f] = pwelch(noises{k}, L, L/2, L, fs);
    share(k, :) = [sum(p(f < edges(2))), sum(p(f >= edges(2) & f < edges(3))), sum(p(f >= edges(3)))]/sum(p);
end
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
hb = barh(1:6, 100*share, 'stacked');
hb(1).FaceColor = [0.75 0.75 0.75];
hb(2).FaceColor = [0.839 0.153 0.157];
hb(3).FaceColor = [0.122 0.467 0.706];
set(gca, 'YTick', 1:6, 'YTickLabel', names, 'YDir', 'reverse');
xlim([0 100]);
xlabel('share of the noise power (%)');
legend(band_names, 'Location', 'northoutside', 'Orientation', 'horizontal');
title('Share of the noise power in the band of the ECG waves');
for k = 1 : 6
    fprintf('%-34s %5.1f%%  %5.1f%%  %5.1f%%\n', names{k}, 100*share(k, :));
end

%% Conclusion
% The noise that looks worst in the first figure, white noise, has only 8% of its power in the band of
% the ECG waves: a 40 Hz lowpass filter removes most of it. Baseline wander is almost entirely below
% 0.7 Hz and is removed by a baseline filter. The real muscle artifact has the largest share in the
% ECG band (26%; this NSTDB record also has a strong slow component, the 71% below 0.7 Hz), which no
% linear filter can remove without distorting the ECG: this is why the noise type matters as much as
% the SNR when a method is benchmarked.
