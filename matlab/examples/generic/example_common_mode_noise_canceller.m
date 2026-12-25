% example_common_mode_noise_canceller - Common-mode noise cancellation of a
%   synthetic 4-channel recording with a common 50 Hz interference.
%
% Revision History:
%   2024: First release
%   2026: The private recording (CSV file) is replaced by a synthetic
%       recording with known components (activity, 50 Hz interference with
%       channel gains, drifts); five figures show the input, the estimated
%       reference, the channels before and after, the spectra, and the
%       interference reduction and activity loss per channel.
%       Python twin: python/examples/generic/example_common_mode_noise_canceller.py
%   2026: Renamed from test_common_mode_noise_canceller (the test_ prefix is reserved for the unit tests).
%
%   Reza Sameni, 2024
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

%% Common-mode noise cancellation of a multichannel recording: powerline interference on four channels
% In multichannel recordings, a noise shared by all channels (common-mode noise) appears in each
% channel with its own gain: powerline (50/60 Hz) pickup by the body and the cables, a moving
% reference electrode, or motion. `common_mode_noise_canceller` models the data as
% $X = \alpha s + X_{den}$: a single common-mode signal $s$ seen by channel $i$ with the gain
% $\alpha_i$, plus the channel-specific activity. It removes the baseline of each channel (a
% zero-phase lowpass filter of cutoff `fc`), fits $\alpha$ and $s$ by alternating least squares (the
% best rank-one approximation of the data, on an optional subset of the samples) and subtracts
% $\alpha s$. Unlike a notch filter, it needs no model of the interference waveform, so it also
% removes a modulated or non-sinusoidal interference; but it removes everything along the gain
% vector $\alpha$, including the part of the channels' own activity that lies in that direction. Use
% it when one interference dominates all the channels with fixed gains, and the channels are many
% enough for that loss to be small.
%
% The original example used a private recording; this one uses a synthetic recording (fs = 500 Hz,
% 10 s, in uV), so that every component is known: four channels of independent activity (uniform noise
% lowpass filtered at 30 Hz, 10 uV RMS), a 50 Hz interference whose amplitude varies between 20 and
% 40 uV at 0.2 Hz (gains 1, 0.8, 1.2 and 0.6), and a different linear drift per channel.

clear
close all
clc

%% Synthetic recording
% The channel activity, the common-mode interference and the drifts are kept separately, to measure
% the cancellation afterwards.
rng(1);
fs = 500; % sampling frequency (Hz)
n = 10*fs; % 10 s
t = (0 : n - 1)/fs;
L = 4; % number of channels
gains = [1; 0.8; 1.2; 0.6]; % gains of the common-mode interference
activity = lp_filter_zero_phase(rand(L, n) - 0.5, 30/fs); % independent activity, below 30 Hz
activity = 10*activity./std(activity, 0, 2); % 10 uV RMS
f_pl = 50; % powerline frequency (Hz)
powerline = (30 + 10*sin(2*pi*0.2*t)).*sin(2*pi*f_pl*t); % 20 to 40 uV
interference = gains*powerline;
drift = (1 : L)'*linspace(0, 20, n); % linear drifts (uV)
x = activity + interference + drift;

%% Figure 1: the input channels
% What to look for: the same 50 Hz interference, with a different amplitude, dominates the 10 uV
% activity of every channel (0.5 s shown, the same vertical scale in all the panels).
excerpt = t >= 4 & t < 4.5; % 0.5 s, for the time plots
figure('Units', 'inches', 'Position', [0, 0, 13, 8]);
tl = tiledlayout(L, 1, 'TileSpacing', 'compact');
for i = 1 : L
    ax(i) = nexttile; %#ok<SAGROW>
    plot(t(excerpt), x(i, excerpt) - mean(x(i, excerpt)), 'k', 'linewidth', 0.8);
    ylabel(sprintf('Channel %d (uV)', i));
    grid on
end
linkaxes(ax);
xlabel(tl, 'Time (s)');
title(tl, 'Figure 1. Input channels (mean of the excerpt removed): a common 50 Hz interference with channel gains 1, 0.8, 1.2 and 0.6');

%% Common-mode noise cancellation
% The baseline filter (`fc` = 0.5 Hz) removes the drifts. All the samples are used to fit the gains
% (`optim_indexes` empty), in 10 iterations, and no smoothing is applied to the output (`lambda` =
% 0): the channel activity extends to 30 Hz, and a smoothing would distort it.
fc = 0.5; % cutoff frequency of the baseline filter (Hz)
itr = 10; % number of iterations
lambda = 0; % no smoothing of the output
[x_den, ~, s, alpha, bl] = common_mode_noise_canceller(x, fs, fc, itr, lambda, [], false);
alpha = alpha(:);
s = s(:)';
fprintf('estimated gains relative to channel 1: %s (true: 1, 0.8, 1.2, 0.6)\n', mat2str(round(alpha'/alpha(1), 3)));

%% Figure 2: the estimated common-mode reference
% What to look for: the common-mode signal, scaled by the gain of channel 1, follows the true
% interference of channel 1, its amplitude modulation over the 10 s (top) and its waveform (bottom).
% The small deviations are the part of the channel activity that lies along the gain vector, which
% the least-squares fit cannot tell from the interference.
cm1 = alpha(1)*s; % the common-mode component of channel 1 (uV)
figure('Units', 'inches', 'Position', [0, 0, 13, 7]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile
plot(t, cm1, 'color', [0.85 0.325 0.098], 'linewidth', 0.5);
hold on
plot(t, interference(1, :), 'k:', 'linewidth', 0.5);
title('The whole record');
xlabel('Time (s)'); ylabel('Amplitude (uV)');
legend('estimated (\alpha_1 s)', 'true interference', 'Location', 'northeast');
grid on
nexttile
plot(t(excerpt), cm1(excerpt), 'color', [0.85 0.325 0.098], 'linewidth', 1.5);
hold on
plot(t(excerpt), interference(1, excerpt), 'k:', 'linewidth', 1.5);
xlim([4, 4.2]);
title('Zoom on 0.2 s');
xlabel('Time (s)'); ylabel('Amplitude (uV)');
legend('estimated (\alpha_1 s)', 'true interference', 'Location', 'northeast');
grid on
title(tl, 'Figure 2. Estimated common-mode reference, in the units of channel 1');

%% Figure 3: before and after, on three channels
% What to look for: after the cancellation (blue), each channel follows its own activity (black
% dotted, baseline removed) instead of the input (gray); the removed component $\alpha_i s$ (orange,
% drawn 80 uV lower for clarity) is the 50 Hz interference.
activity_hp = activity - lp_filter_zero_phase(activity, fc/fs); % the activity seen through the baseline filter
zoom = t >= 4 & t < 4.4;
offset = 80; % vertical offset of the removed component (uV), for clarity
figure('Units', 'inches', 'Position', [0, 0, 13, 9]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
chans = [1, 2, 4];
clear ax
for k = 1 : 3
    i = chans(k);
    ax(k) = nexttile; %#ok<SAGROW>
    plot(t(zoom), x(i, zoom) - bl(i, zoom), 'color', [0.7 0.7 0.7], 'linewidth', 1);
    hold on
    plot(t(zoom), alpha(i)*s(zoom) - offset, 'color', [0.85 0.325 0.098], 'linewidth', 1);
    plot(t(zoom), x_den(i, zoom), 'color', [0 0.447 0.741], 'linewidth', 1.5);
    plot(t(zoom), activity_hp(i, zoom), 'k:', 'linewidth', 1.5);
    ylabel(sprintf('Channel %d (uV)', i));
    grid on
end
linkaxes(ax);
legend(ax(1), 'input, baseline removed', 'removed (\alpha_i s), 80 uV lower', 'output', 'true activity', ...
    'Location', 'northeast', 'NumColumns', 4);
xlabel(tl, 'Time (s)');
title(tl, 'Figure 3. Channels 1, 2 and 4 before and after the cancellation (0.4 s)');

%% Figure 4: the spectrum before and after
% What to look for: the 50 Hz line (shaded band) of channel 1 drops by about 30 dB, to the level of
% the activity, while the rest of the spectrum is lowered by a few dB only (the activity lost along
% the gain vector, see Figure 5).
wlen = 2*fs; % 2-s Welch windows (0.5 Hz resolution)
[P_in, f] = pwelch(x(1, :) - bl(1, :), wlen, wlen/2, wlen, fs);
P_out = pwelch(x_den(1, :), wlen, wlen/2, wlen, fs);
P_act = pwelch(activity_hp(1, :), wlen, wlen/2, wlen, fs);
figure('Units', 'inches', 'Position', [0, 0, 13, 5]);
patch([f_pl - 2, f_pl + 2, f_pl + 2, f_pl - 2], [-30, -30, 40, 40], [0.85 0.325 0.098], ...
    'FaceAlpha', 0.25, 'EdgeColor', 'none');
hold on
plot(f, 10*log10(P_in), 'color', [0.5 0.5 0.5]);
plot(f, 10*log10(P_out), 'color', [0 0.447 0.741]);
plot(f, 10*log10(P_act), 'k');
xlim([0, 100]);
ylim([min(10*log10(P_out(f <= 100))) - 5, max(10*log10(P_in)) + 5]);
xlabel('Frequency (Hz)');
ylabel('PSD (dB re 1 uV^2/Hz)');
legend('50 Hz interference band', 'input, baseline removed', 'output', 'true activity');
grid on
title('Figure 4. Power spectral density of channel 1 (Welch, 2-s windows)');

%% Figure 5: interference reduction and activity loss per channel
% The output is the input projected away from the gain vector, $P = I - \alpha \alpha^{+}$, so the
% remaining interference is $P$ times the true interference, and the lost activity is the part of the
% (baseline-removed) activity along $\alpha$, $(I - P)$ times the activity.
% What to look for: the interference power drops by 35 to 55 dB in every channel; the price is the loss
% of the activity along $\alpha$, 4 to 10 dB below the activity power with four channels (it
% decreases with more channels).
P_perp = eye(L) - alpha*pinv(alpha);
residual = P_perp*interference;
lost = activity_hp - P_perp*activity_hp;
reduction_db = 10*log10(mean(interference.^2, 2)./mean(residual.^2, 2));
loss_db = 10*log10(mean(lost.^2, 2)./mean(activity_hp.^2, 2));
fprintf('interference power reduction (dB): %s\n', mat2str(round(reduction_db', 1)));
fprintf('lost activity relative to the activity (dB): %s\n', mat2str(round(loss_db', 1)));
figure('Units', 'inches', 'Position', [0, 0, 10, 5]);
bar(1 : L, [reduction_db, -loss_db]);
set(gca, 'XTick', 1 : L, 'XTickLabel', arrayfun(@(i) sprintf('Channel %d', i), 1 : L, 'UniformOutput', false));
ylabel('dB');
legend('interference power reduction', 'activity loss, below the activity power');
grid on
title('Figure 5. Interference reduction and activity loss per channel');
