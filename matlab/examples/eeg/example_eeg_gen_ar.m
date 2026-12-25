% example_eeg_gen_ar - Synthetic EEG from piecewise-stationary AR models of a
%   real EEG (an AR model per window, driven by white noise).
%
% Revision History:
%   2017: First release (Test_Synth_EEG of the EEG phase analysis toolbox)
%   2026: Renamed (snake_case); the legacy recording (EEG.mat, 160 Hz) is
%       not available: the example uses the sample record eeg_0001
%       (250 Hz; eeg_gen_ar needs an integer sampling rate); the spectra are
%       drawn with pwelch outputs. Python twin:
%       python/examples/eeg/example_eeg_gen_ar.py
%   2026: eeg_gen_ar scales the driving noise from the Burg prediction
%       error (default 'stationary-power'): the spectra are at the level of
%       the real EEG.
%   2026: No alpha peak claimed (the record has none); 2-s zoom,
%       spectrograms, AR orders 20 and 4, and the moving RMS of the
%       'stationary-power' and 'track-power' synthetic EEGs.
%   2026: Renamed from test_eeg_gen_ar (the test_ prefix is reserved for the unit tests).
%
% Esmaeil Seraj and Reza Sameni, 2017
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Synthetic EEG from piecewise-stationary AR models of a real EEG (one AR model per window)
% Synthetic EEG is useful to test algorithms with a known ground truth. A simple and realistic
% model of the background EEG is a piecewise-stationary autoregressive (AR) process: the EEG is
% divided into windows short enough to be considered stationary, an AR model is fitted to each
% window, and white noise is filtered by the AR models to synthesize a new signal with the same
% time-varying spectrum (`eeg_gen_ar`).
%
% What to look for: the synthetic EEG is a different realization (the waveforms do not match), but
% its power spectral density (Welch estimate) follows that of the real EEG: in this record, a
% smoothly decreasing spectrum dominated by the delta and theta bands, with no distinct alpha peak.
% The default power mode 'stationary-power' gives every window the power of the whole real EEG, so
% the synthetic EEG does not reproduce the high-amplitude stretch of the real one around 9-12 s;
% 'track-power' follows the power of the real EEG window by window. A lower AR order (4) smooths the
% spectrum. The units of the record are not documented (a.u.).

clear
close all
clc

%% Data and model parameters
% 32 s of a single-channel EEG at 250 Hz; one AR model of order 20 per 4-s window. Two variants are
% also generated: the same model with the power tracked window by window ('track-power'), and a
% model of order 4.
rec = load('eeg_0001.mat');
fs = rec.fs; % sampling frequency (Hz)
duration = 32; % total signal duration (s)
win = 4; % window length of a stationary segment (s)
AR_ord = 20; % order of the AR models
sig = rec.data(1, 1:duration*fs);
eeg_synth = eeg_gen_ar(sig, fs, duration, win, AR_ord);
eeg_track = eeg_gen_ar(sig, fs, duration, win, AR_ord, 'track-power');
AR_low = 4; % a low AR order, for comparison
eeg_low = eeg_gen_ar(sig, fs, duration, win, AR_low);
t = (0:length(sig)-1)/fs;

%% Real and synthetic EEG in time
% What to look for: (a) the whole 32 s (dotted lines: the 4-s windows of the AR models): the real
% EEG has a high-amplitude stretch around 9-12 s, which the synthetic EEG ('stationary-power') does
% not have; (b) a 2-s zoom: the waveforms differ, as expected from a new realization of the same
% random process, but their rhythm and roughness are alike.
figure('Position', [50 50 1400 760]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
sigs = {sig, eeg_synth};
ttl = {'(a) real EEG, 32 s', '(a) synthetic EEG (AR order 20, stationary-power), 32 s'};
cols = {[0 0 0], [0.12 0.47 0.71]};
ax = gobjects(1, 2);
for k = 1 : 2
    ax(k) = nexttile; hold on
    plot(t, sigs{k}, 'Color', cols{k}, 'LineWidth', 0.6);
    for w = win : win : duration - win
        xline(w, ':', 'Color', [0.5 0.5 0.5]);
    end
    ylabel('EEG (a.u.)'); title(ttl{k}, 'FontWeight', 'normal'); grid on; box on
end
xlabel(ax(2), 'time (s)');
linkaxes(ax, 'xy');
z = t >= 20 & t < 22;
nexttile; hold on
plot(t(z), sig(z), 'k', 'LineWidth', 1);
plot(t(z), eeg_synth(z), 'Color', [0.12 0.47 0.71], 'LineWidth', 1);
xlabel('time (s)'); ylabel('EEG (a.u.)'); title('(b) 2-s zoom (20-22 s)', 'FontWeight', 'normal');
legend('real EEG', 'synthetic EEG', 'Location', 'eastoutside'); grid on; box on
title(tl, 'A new realization with the same statistics, not a copy of the waveform');

%% Power spectral densities
% Welch estimates (512-sample Hamming windows, 2.05 s, 50 % overlap), 0-40 Hz, in dB of a.u.$^2$/Hz.
%
% What to look for: the synthetic EEG of order 20 follows the real spectrum closely; the order-4
% model keeps its overall slope but smooths its details.
figure('Position', [50 50 1400 460]); hold on
xs = {sig, eeg_synth, eeg_low};
lbl = {'real EEG', sprintf('synthetic, AR order %d', AR_ord), sprintf('synthetic, AR order %d', AR_low)};
cols = {[0 0 0], [0.12 0.47 0.71], [1 0.5 0.05]};
lws = [2 1.2 1.2];
for k = 1 : 3
    [p, f] = pwelch(xs{k}, 512, 256, 512, fs);
    plot(f, 10*log10(p), 'Color', cols{k}, 'LineWidth', lws(k));
end
xlim([0 40]); xlabel('frequency (Hz)'); ylabel('PSD (dB re 1 a.u.^2/Hz)');
title('The AR models reproduce the spectrum of the real EEG (no distinct alpha peak in this record)');
legend(lbl, 'Location', 'northeast'); grid on; box on

%%
% Most of the power is below 8 Hz (delta and theta); there is no alpha peak to reproduce here, and
% the spectrum of the order-4 model is the smoother of the two.

%% Spectrograms
% Short-time spectra (2-s Hann windows, 50 % overlap), 0-30 Hz, in dB of a.u.$^2$/Hz, on a shared
% colour scale.
%
% What to look for: the real EEG has a burst of low-frequency power around 9 s (the large slow
% wave); the synthetic EEG (stationary-power) has no such burst, since each AR model is driven to
% the overall power of the record.
nper = round(2*fs);
figure('Position', [50 50 1400 440]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
S = cell(1, 2);
for k = 1 : 2
    [~, f_s, t_s, P] = spectrogram(sigs{k}, hann(nper), floor(nper/2), nper, fs);
    S{k} = 10*log10(P);
end
vmax = max(max(S{1}(f_s <= 40, :), [], 'all'), max(S{2}(f_s <= 40, :), [], 'all'));
ttl = {'real EEG', 'synthetic EEG (AR 20, stationary-power)'};
for k = 1 : 2
    nexttile;
    imagesc(t_s, f_s, S{k}, [vmax - 40, vmax]); axis xy
    ylim([0 30]); xlabel('time (s)'); title(ttl{k});
    if k == 1, ylabel('frequency (Hz)'); end
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'PSD (dB re 1 a.u.^2/Hz)';
title(tl, 'Spectrograms: the real EEG changes over time, the stationary-power synthetic EEG barely');

%% Following the power of the real EEG
% The RMS envelope (moving RMS over 1 s) of the real EEG and of the two synthetic EEGs of order 20.
%
% What to look for: with 'stationary-power' the envelope of the synthetic EEG stays at the overall
% level; with 'track-power' it follows the real envelope window by window, including the
% high-amplitude stretch around 9-12 s.
n_rms = round(fs);
moving_rms = @(x, n) sqrt(conv(x.^2, ones(1, n)/n, 'same')); % centred moving RMS over n samples
figure('Position', [50 50 1400 420]); hold on
plot(t, moving_rms(sig, n_rms), 'k', 'LineWidth', 2);
plot(t, moving_rms(eeg_synth, n_rms), 'Color', [0.12 0.47 0.71], 'LineWidth', 1.2);
plot(t, moving_rms(eeg_track, n_rms), 'Color', [0.84 0.15 0.16], 'LineWidth', 1.2);
for w = win : win : duration - win
    xline(w, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
end
xlabel('time (s)'); ylabel('moving RMS over 1 s (a.u.)');
title('''track-power'' follows the power of the real EEG window by window');
legend('real EEG', 'synthetic, stationary-power', 'synthetic, track-power', 'Location', 'eastoutside'); grid on; box on

%%
% In the 8-12 s window the stationary-power synthetic EEG is even quieter than elsewhere: the AR
% model of that window is shaped by the slow, large wave of the real EEG, so most of its power lies
% at frequencies so low that a single 4-s realization reaches only part of it. With 'track-power'
% the power of that window is raised to the real one, but spread over the whole window, not at the
% moment of the real wave.
%
% Choose 'track-power' when the synthetic EEG must reproduce the slow power changes of the record
% (artefacts, state changes), and 'stationary-power' for a stationary background.
