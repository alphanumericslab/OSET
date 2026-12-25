% example_eog_cancel_erp_ext_rwa - EOG cancellation followed by ERP extraction
%   (robust weighted averaging), before vs after.
%
% Revision History:
%   2019: First release.
%   2024: Documentation update.
%   2026: Narrated example: highpass, power-line notch (f_line) and ERP
%       lowpass (f_lowpass) preprocessing with its spectrum, a blink before
%       and after the cancellation, trials from -200 to +800 ms, the ERPs
%       before and after, the three estimators, the running integral of the
%       grand average. The EOG-cancelled data are no longer rescaled (the
%       cancellation keeps the units). The private EDF case study was
%       removed. Python twin: python/examples/eeg/example_eog_cancel_erp_ext_rwa.py
%   2026: Renamed from test_eog_cancel_erp_ext_rwa (the test_ prefix is reserved for the unit tests).
%
% References:
%   R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising algorithm
%   for removing electroencephalogram ocular artifacts," Journal of
%   Neuroscience Methods, 225:97-105, 2014, doi:10.1016/j.jneumeth.2014.01.024.
%   R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for
%   subspace decomposition," IEEE Transactions on Signal Processing,
%   58(4):2363-2374, 2010, doi:10.1109/TSP.2009.2037353.
%   J. M. Leski, "Robust weighted averaging," IEEE Transactions on
%   Biomedical Engineering, 49(8):796-804, 2002, doi:10.1109/TBME.2002.800757.
%
% Reza Sameni, 2019-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% EOG cancellation followed by ERP extraction (robust weighted averaging), before vs after
% Eye blinks and movements produce the electro-oculogram (EOG), a large, slow artifact of the frontal
% EEG channels that can mask event-related potentials (ERPs). This example chains two OSET methods:
%
% 1. EOG cancellation by iterative nonstationary component analysis (`eog_canceller_nsca`, Sameni
%    and Gouy-Pailler, 2014): the periods of high EOG power are detected on a reference channel; a
%    generalized eigenvalue decomposition finds the linear combinations of the channels whose energy
%    is concentrated in these periods (the ocular subspace); these components are denoised by
%    wavelet shrinkage and the EEG is reconstructed;
% 2. ERP extraction by robust weighted averaging (`erp_extractor_rwa`, Leski, 2002): the trials are
%    averaged with weights inversely proportional to their residual variance, which reduces the
%    influence of the noisy trials.
%
% The ERPs of the target and non-target stimuli of a P300 experiment are compared before and after
% the EOG cancellation.
%
% What to look for: the blinks are removed from the frontal channels while the faster EEG activity is
% kept; the cancellation also removes slow activity shared with the ocular subspace, on all
% channels, which changes the slow trends of the ERPs. Try `f_line` = 60 for a recording made in the
% Americas, or the 'top-few-gevd' reference adaptation of `example_eog_removal`.

clear
close all
clc

%% Data and preprocessing
% The first 110 s of a P300 recording (16 EEG channels, 512 Hz) with the target and non-target
% stimuli (the large electrode artifact at 137 s of the record is left out: it would dominate the
% EOG detection). The record has no EOG channel: the first EEG channel, the one with the largest
% blinks, serves as the EOG reference. The amplitude units of the record are not documented (its
% background EEG is of the order of $30 \cdot 10^{-6}$, the magnitude of an EEG stored in volts); the
% amplitudes are plotted in $10^{-6}$ record units.
%
% Three zero-phase filters (no latency shift) prepare the data:
%
% * a highpass at 0.1 Hz (the lowpass baseline at `f_highpass` subtracted): the electrode drifts
%   would otherwise dominate the covariance matrices of the EOG cancellation;
% * a notch at the power-line frequency `f_line` (50 Hz in Europe, Asia, Africa and Oceania, 60 Hz
%   in the Americas); this record has a 50 Hz line, 8 to 30 dB above the neighbouring frequencies
%   in every channel, and nothing at 60 Hz;
% * a lowpass at `f_lowpass` = 30 Hz (a fourth-order zero-phase Butterworth,
%   `lp_filter_zero_phase_2nd`): the ERP components have their energy below about 20 Hz, and
%   the cut removes the muscle activity and what remains of the line.
rec = load('eeg_0004.mat'); % Sample ERP data provided by Dr. Marco Congedo
fs = rec.fs;
n = round(110 * fs) - 1; % the first 110 s
x_raw = rec.data(1:16, 1:n);
target_indexes = find(rec.data(17, 1:n) == 33285); % target stimuli
nontarget_indexes = find(rec.data(17, 1:n) == 33286); % non-target stimuli
f_highpass = 0.1; % highpass cutoff (Hz)
f_line = 50.0;    % power-line frequency (Hz): 50 Hz (Europe, Asia, Africa, Oceania) or 60 Hz (Americas)
q_notch = 30.0;   % quality factor of the notch: -3 dB bandwidth f_line / q_notch = 1.7 Hz
f_lowpass = 30.0; % ERP lowpass cutoff (Hz)
x_raw = x_raw - mean(x_raw, 2);
x = x_raw - lp_filter_zero_phase(x_raw, f_highpass / fs);
x = notch_filter_iir(x, fs, f_line, 'q', q_notch);
x = lp_filter_zero_phase_2nd(x, f_lowpass / fs);
eog = x(1, :); % first EEG channel as EOG reference
scale = 1e6;   % amplitudes plotted in 1e-6 record units

%% Spectrum before and after the preprocessing
% Welch power spectral density of the first channel (2-s Hamming windows, 50% overlap): the 50 Hz
% line is removed and the spectrum falls above the 30 Hz lowpass; the EEG band (below 30 Hz) is
% unchanged, apart from the drift below 0.1 Hz.
wlen = round(2.0 * fs);
[P0, f] = pwelch(x_raw(1, :), wlen, wlen / 2, wlen, fs);
P1 = pwelch(x(1, :), wlen, wlen / 2, wlen, fs);
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
plot(f, 10 * log10(P0), 'color', 0.5 * [1 1 1]);
hold on
plot(f, 10 * log10(P1), 'k');
xline(f_line, 'r--');
xline(f_lowpass, 'b:');
xlim([0, 100]);
xlabel('Frequency (Hz)'); ylabel('PSD (dB re 1 record unit^2/Hz)');
title('Channel 1 spectrum before and after the preprocessing');
legend('raw (mean removed)', 'preprocessed', sprintf('power line (%g Hz)', f_line), sprintf('lowpass cutoff (%g Hz)', f_lowpass), 'Location', 'eastoutside');
grid on; box on

%% EOG cancellation
% Three NSCA iterations. The EOG power envelope is the moving RMS of the reference over $w$ = 0.3 s
% (the duration of a blink); the active (EOG) epochs are where it exceeds its 75th percentile; the
% number of ocular components of each iteration is estimated from the eigenvalues of the EEG in
% the active epochs ('opt'), and these components are shrunk by wavelet denoising (Stein's unbiased
% risk estimate, soft thresholding, 5 levels of a symlet-5 decomposition). The reference is kept
% across iterations ('no'). `Delta`, the fraction of the EEG energy in the active epochs, decreases
% as the EOG is removed.
w_env = 0.3;      % EOG power envelope window (s)
num_itr = 3;      % number of iterations
th_prctile = 75;  % active epochs: envelope above its 75th percentile
shrinkage = struct('TPTR', 'heursure', 'SORH', 's', 'SCAL', 'mln', 'NUM', 5, 'WNAME', 'sym5');
[x_post, Delta, delta] = eog_canceller_nsca(x, eog, fs, w_env, num_itr, 'envelope-prctile', th_prctile, 'opt', ...
    'wden', shrinkage, 'no', 0);
fprintf('Delta per iteration: [%s]\n', strjoin(compose('%.3f', Delta), ' '));
fprintf('variance after / before, channels 1, 2 and 16: [%s]\n', strjoin(compose('%.3f', var(x_post([1 2 16], :), 1, 2) ./ var(x([1 2 16], :), 1, 2)), ' '));

%% A blink before and after the cancellation
% Three seconds around the largest blink of the reference, on the two frontal channels and on the
% last channel: the blink is removed from channels 1 and 2 and the faster EEG activity is kept; on
% channel 16 the slow waves that the ocular components also carry are reduced.
t = (0 : size(x, 2) - 1) / fs;
[~, k_blink] = max(eog);
I = t >= t(k_blink) - 1.5 & t < t(k_blink) + 1.5;
figure('Units', 'inches', 'Position', [1 1 14 7.5]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
chs = [1 2 16];
for i = 1 : 3
    c = chs(i);
    nexttile;
    plot(t(I), scale * x(c, I), 'color', 0.6 * [1 1 1], 'linewidth', 1.5);
    hold on
    plot(t(I), scale * x_post(c, I), 'k', 'linewidth', 1);
    ylabel(sprintf('Ch. %d (10^{-6} r.u.)', c));
    grid on; box on; axis tight
    if i == 1
        lgd = legend('before', 'after EOG cancellation'); lgd.Layout.Tile = 'east';
        title(sprintf('The largest blink of the reference (%.1f s)', t(k_blink)));
    end
end
xlabel('Time (s)');

%% ERPs before and after the cancellation
% Trials from 200 ms before to 800 ms after each stimulus, offset-aligned on their 200 ms
% pre-stimulus part (the data are already highpass filtered, hence no baseline filter here). The RWA
% of the targets (red) and non-targets (blue), before (thin) and after (thick) the EOG
% cancellation, on the two frontal channels and two other channels; shaded: the P300 window. The
% ERPs of all channels change, mainly in their slow trends (e.g. the late drift of channel 8): the slow
% activity of the ocular subspace is removed with the blinks. Whether it is ocular or cerebral cannot
% be decided from this record alone, which is a reason to inspect what a cancellation removes.
pre = round(0.2 * fs);      % pre-stimulus part of the trials (samples)
erp_wlen = round(1.0 * fs); % trial length: -200 ms to +800 ms
params = struct('verbose', false, 'plot_results', false, 'baseline_filter', 'NONE', ...
    'erp_vertical_offset_alignment', 'ZERO-MEAN-FRACTION', 'erp_vertical_offset_fraction', pre / erp_wlen);
sigs = {x, x_post}; idxs = {target_indexes, nontarget_indexes};
res = cell(2, 2, 6); % (raw / EOG removed, target / non-target, output of erp_extractor_rwa)
for a = 1 : 2
    for b = 1 : 2
        [res{a, b, 1}, res{a, b, 2}, res{a, b, 3}, res{a, b, 4}, res{a, b, 5}, res{a, b, 6}] = ...
            erp_extractor_rwa(sigs{a}, fs, idxs{b} - pre, erp_wlen, params);
    end
end
tt = 1000 * ((0 : erp_wlen - 1) - pre) / fs; % time relative to the stimulus (ms)
p300_win = [250.0, 500.0];                     % P300 window (ms)
figure('Units', 'inches', 'Position', [1 1 14 7]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact');
chs = [1 2 8 16]; cols = {'r', 'b'}; kinds = {'target', 'nontarget'};
for i = 1 : 4
    c = chs(i);
    nexttile;
    hold on
    xregion(p300_win(1), p300_win(2), 'FaceColor', 0.9 * [1 1 1], 'HandleVisibility', 'off');
    for b = 1 : 2
        plot(tt, scale * res{1, b, 1}(c, :), 'color', [cols{b} == 'r', 0, cols{b} == 'b'] * 0.6 + 0.4, 'linewidth', 0.8, 'DisplayName', [kinds{b} ', before']);
        plot(tt, scale * res{2, b, 1}(c, :), cols{b}, 'linewidth', 2, 'DisplayName', [kinds{b} ', after']);
    end
    title(sprintf('Channel %d', c));
    if i > 2, xlabel('Time after the stimulus (ms)'); end
    if mod(i, 2) == 1, ylabel('RWA (10^{-6} record units)'); end
    if i == 1, lgd = legend; lgd.Layout.Tile = 'east'; end
    grid on; box on; axis tight
end
title(tl, 'RWA ERPs before (thin) and after (thick) the EOG cancellation');

%% Mean, RWMD and RWA after the cancellation
% The three estimators side by side on channel 2 (31 target and 159 non-target trials). The first
% 110 s hold no large artifact, so the trials are about equally noisy and the three estimators nearly
% coincide: the robust averages matter when a few trials are much noisier than the others (see
% `example_erp_extractor_rwa`, where one artifact trial ruins the mean).
ch = 2;
figure('Units', 'inches', 'Position', [1 1 14 4]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
outs = [2 3 1]; names = {'mean', 'RWMD', 'RWA'};
for i = 1 : 3
    nexttile;
    hold on
    xregion(p300_win(1), p300_win(2), 'FaceColor', 0.9 * [1 1 1], 'HandleVisibility', 'off');
    plot(tt, scale * res{2, 1, outs(i)}(ch, :), 'r', 'linewidth', 2);
    plot(tt, scale * res{2, 2, outs(i)}(ch, :), 'b', 'linewidth', 2);
    title(sprintf('%s, channel %d', names{i}, ch));
    xlabel('Time after the stimulus (ms)');
    if i == 1, ylabel('10^{-6} record units'); lgd = legend('target', 'non-target'); lgd.Layout.Tile = 'east'; end
    grid on; box on; axis tight
end

%% Running integral of the grand-average ERP
% The cumulative sum over time (times the sampling period: a running integral, in $10^{-6}$ record
% units x ms) of the ERP averaged over all trials and channels, after the EOG cancellation. Where
% the ERP is near zero the curve is flat; a sustained deflection gives a slope. The target and
% non-target curves separate after about 250 ms: the integral accumulates the P300 difference and
% shows it more clearly than the noisy averages.
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
hold on
xregion(p300_win(1), p300_win(2), 'FaceColor', 0.9 * [1 1 1], 'HandleVisibility', 'off');
lbls = {'targets', 'non-targets'};
for b = 1 : 2
    stacked = res{2, b, 6};
    plot(tt, scale * cumsum(squeeze(mean(stacked, [1, 2]))) * 1000 / fs, cols{b}, 'DisplayName', lbls{b});
end
xlabel('Time after the stimulus (ms)'); ylabel('10^{-6} record units x ms');
title('Running integral of the grand-average ERP (all channels and trials)');
legend('Location', 'eastoutside'); grid on; box on
