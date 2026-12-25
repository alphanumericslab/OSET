% example_erp_analysis - Basic ERP analysis of a P300 recording: epochs,
%   artefact rejection, target and non-target averages with their SEM, the
%   difference wave, the P300 peak amplitude and latency, the convergence of
%   the average with the number of trials, and the band power (ERD/ERS)
%   around the stimulus (trigger_avg_erp, trigger_avg_tf_erp,
%   erp_quantification).
%
%   The original study used BioSemi BDF recordings of hand and tongue
%   movements (not public); the example uses the P300 recording eeg_0004.
%
% Revision History:
%   2018: First release (test_ERPanalysis_main of the ERP connectivity EMG
%       analysis toolbox, on private BDF recordings)
%   2026: Renamed (snake_case); trials from the sample record
%       eeg_0004 (the BDF recordings are not available). Python twin:
%       python/examples/eeg/example_erp_analysis.py
%   2026: Moved from examples/emg to examples/eeg; rewritten as a tutorial
%       of the basic ERP pipeline (notch and band-pass, epochs, rejection,
%       SEM, difference wave, P300 measures, convergence, ERSP map)
%   2026: Renamed from test_erp_analysis (the test_ prefix is reserved for the unit tests).
%
% Esmaeil Seraj and Karthiga Mahalingam, 2018
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Basic ERP analysis of a P300 recording: epochs, artefact rejection, averages, difference wave, P300 peak measures, convergence with the number of trials, and the band power (ERD/ERS) around the stimulus.
% An event-related potential (ERP) is the part of the EEG that is time-locked to a stimulus. It is
% much weaker than the ongoing EEG, so it is estimated by averaging many epochs (trials) cut around
% the stimuli: the activity that is phase-locked to the stimulus adds up, the rest averages out, and
% the residual noise decreases as $1/\sqrt{K}$ for $K$ trials. This example goes through the basic
% pipeline on a P300 recording, where target stimuli (rare, attended) are mixed with non-target
% stimuli (frequent):
%
% 1. preprocessing: a powerline notch and a 0.1-35 Hz band-pass;
% 2. epoching from -200 to 800 ms around each stimulus, with baseline correction on the
%    pre-stimulus 200 ms;
% 3. rejection of the epochs with an abnormally large peak-to-peak amplitude;
% 4. the target and non-target averages with their standard error of the mean (SEM), and the
%    target minus non-target difference wave, where the P300 (a positive wave about 250-500 ms
%    after a target) stands out;
% 5. the P300 peak amplitude and latency of every channel;
% 6. the single trials as an image, and the convergence of the average with the number of trials;
% 7. the band power around the stimulus, which also keeps the activity that is not phase-locked
%    (event-related desynchronization and synchronization, ERD/ERS): `trigger_avg_erp` for one band,
%    `trigger_avg_tf_erp` for a time-frequency map, and `erp_quantification` for the ERD/ERS areas.
%
% The robust averages of `erp_extractor_rwa` (eeg/example_erp_extractor_rwa) and the spatial filters
% of nonstationary component analysis (eeg/example_erp_nsca) improve on the plain average used here.
%
% What to look for: the difference wave is positive in the P300 window on most channels; the SEM
% bands show where target and non-target differ beyond the trial-to-trial variability; a single
% trial is dominated by the ongoing EEG, and the average of half of the target trials is already well
% correlated with the average of all of them. Try a 60 Hz notch on a
% recording made in the Americas, a stricter rejection factor, or another channel.
%
% The amplitudes are in the units of the record (eeg_0004: not documented); the 16 channels are
% numbered 1 to 16 (the montage is not documented).
%
% References: T. W. Picton et al., "Guidelines for using human event-related potentials to study
% cognition: recording standards and publication criteria," Psychophysiology, vol. 37, no. 2,
% pp. 127-152, 2000. G. Pfurtscheller and F. H. Lopes da Silva, "Event-related EEG/MEG
% synchronization and desynchronization: basic principles," Clinical Neurophysiology, vol. 110,
% no. 11, pp. 1842-1857, 1999, doi:10.1016/s1388-2457(99)00141-8. E. Seraj and K. Mahalingam,
% "Essential Motor Cortex Signal Processing: an ERP and functional connectivity MATLAB toolbox -
% User Guide, Version 1.0," arXiv:1907.02862, 2019.

clear
close all
clc
rng(0); % the random trial subsets of the convergence section (the same draws as Python)

%% Data and preprocessing
% 16 EEG channels at 512 Hz and the stimulus channel (33285: target, 33286: non-target). The
% powerline line is removed by a zero-phase IIR notch at `f0` (50 Hz for this European recording; 60
% Hz in the Americas), and the EEG is band-pass filtered between 0.1 Hz (removes the slow drifts but
% keeps the slow P300) and 35 Hz (the ERP band; it also attenuates the muscle activity). The spectra
% of channel 1 before and after show the effect: the 50 Hz line and the power above 35 Hz are
% removed, the ERP band is unchanged.
rec = load('eeg_0004.mat');
fs = rec.fs;
raw = rec.data(1:16, :);
stim = rec.data(17, :);
f0 = 50;            % powerline frequency (Hz): 50 Hz in Europe/Asia, 60 Hz in the Americas
notch_q = 30;       % notch quality factor: -3 dB width f0 / q = 1.7 Hz
band = [0.1, 35];   % ERP band (Hz)
x = notch_filter_iir(raw, fs, f0, q=notch_q, axis=2);
x = butterworth_filter_zero_phase(x, fs, band, btype='bandpass', order=2, axis=2);

nfft = 2*fs; % 2-s Welch segments: 0.5-Hz resolution
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
sigs = {raw, x};
lbls = {'raw', 'notch + 0.1-35 Hz band-pass'};
for k = 1 : 2
    [P, f] = pwelch(sigs{k}(1, :) - mean(sigs{k}(1, :)), nfft, nfft/2, nfft, fs);
    semilogy(f, P, 'DisplayName', lbls{k}); hold on
end
xline(f0, 'r:', 'DisplayName', sprintf('powerline (%g Hz)', f0));
xlim([0 100]);
xlabel('Frequency (Hz)'); ylabel('PSD (record units^2/Hz)');
title('Channel 1: the notch removes the powerline line, the band-pass the power above 35 Hz');
legend('Location', 'eastoutside'); grid on

%% Epochs and baseline correction
% Epochs from -200 to 800 ms around each stimulus; the mean of the 200 ms before the stimulus is
% subtracted from each epoch and channel (baseline correction). In this recording the stimuli come
% every 180 to 830 ms, so the epochs of consecutive stimuli overlap: the pre-stimulus baseline
% contains the end of the response to the previous stimulus, on average the same for the target and
% the non-target epochs.
pre = round(0.2*fs); post = round(0.8*fs); % samples before / after the stimulus
t_ms = (-pre : post-1)/fs*1000;            % time re stimulus (ms)
E_t = erp_epochs(x, stim, 33285, pre, post);
E_n = erp_epochs(x, stim, 33286, pre, post);

%% Artefact rejection
% An epoch is rejected when its largest peak-to-peak amplitude over the channels exceeds
% `reject_factor` times the median of this measure over all the epochs: a relative threshold, which
% needs no assumption on the amplitude units. The factor 3 rejects the epochs with blinks or
% movements, which are several times larger than the EEG, and keeps the others.
reject_factor = 3;
p2p_t = squeeze(max(max(E_t, [], 2) - min(E_t, [], 2), [], 1));
p2p_n = squeeze(max(max(E_n, [], 2) - min(E_n, [], 2), [], 1));
th = reject_factor * median([p2p_t; p2p_n]);
n_t = numel(p2p_t); n_n = numel(p2p_n);
E_t = E_t(:, :, p2p_t <= th); E_n = E_n(:, :, p2p_n <= th);
n_kept = [size(E_t, 3), size(E_n, 3)];
fprintf('targets: %d of %d epochs kept; non-targets: %d of %d kept\n', n_kept(1), n_t, n_kept(2), n_n);

%% Averages, SEM and the difference wave
% The average of the kept epochs and its standard error, $\mathrm{SEM} = s / \sqrt{K}$ (s: the
% standard deviation over the K epochs). The four channels with the largest mean target minus
% non-target difference in the P300 window (250-500 ms, shaded) are shown, then the difference waves
% of all the channels.
erp_target = mean(E_t, 3); erp_nontarget = mean(E_n, 3);
sem_t = std(E_t, 0, 3) / sqrt(size(E_t, 3));
sem_n = std(E_n, 0, 3) / sqrt(size(E_n, 3));
diff_wave = erp_target - erp_nontarget;
p300_win = [250, 500]; % ms
win = t_ms >= p300_win(1) & t_ms <= p300_win(2);
[~, best] = sort(mean(diff_wave(:, win), 2), 'descend');
best = best(1:4); % channels

figure('Units', 'inches', 'Position', [1 1 14 7]);
tiledlayout(2, 2);
ms = {erp_target, erp_nontarget}; ss = {sem_t, sem_n}; cs = {'r', 'b'}; ls = {'target', 'non-target'};
for i = 1 : 4
    nexttile; ch = best(i); hold on
    yl = [min(erp_nontarget(best, :) - 3*sem_n(best, :), [], 'all'), max(erp_target(best, :) + 3*sem_t(best, :), [], 'all')];
    patch([p300_win, fliplr(p300_win)], [yl(1) yl(1) yl(2) yl(2)], [0.88 0.88 0.88], 'EdgeColor', 'none', 'HandleVisibility', 'off');
    for c = 1 : 2
        m = ms{c}(ch, :); s = ss{c}(ch, :);
        fill([t_ms, fliplr(t_ms)], [m - s, fliplr(m + s)], cs{c}, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(t_ms, m, cs{c}, 'DisplayName', [ls{c} ' (mean +/- SEM)']);
    end
    xline(0, 'k', 'HandleVisibility', 'off');
    title(sprintf('Channel %d', ch)); ylabel('Amplitude (record units)'); grid on; box on
    if i > 2, xlabel('Time re stimulus (ms)'); end
    if i == 1, lg = legend; end
end
lg.Layout.Tile = 'east';
sgtitle('Target vs non-target averages: in the P300 window (shaded) they differ beyond the SEM');

figure('Units', 'inches', 'Position', [1 1 14 4.5]); hold on
yl = [min(diff_wave, [], 'all'), max(diff_wave, [], 'all')];
patch([p300_win, fliplr(p300_win)], [yl(1) yl(1) yl(2) yl(2)], [0.88 0.88 0.88], 'EdgeColor', 'none', 'HandleVisibility', 'off');
for ch = 1 : 16
    if ~ismember(ch, best)
        plot(t_ms, diff_wave(ch, :), 'Color', [0.65 0.65 0.65], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    end
end
for i = 1 : 4
    plot(t_ms, diff_wave(best(i), :), 'LineWidth', 1.8, 'DisplayName', sprintf('channel %d', best(i)));
end
xline(0, 'k', 'HandleVisibility', 'off');
xlabel('Time re stimulus (ms)'); ylabel('Target - non-target (record units)');
title('Difference waves: all channels (gray) and the four channels above');
legend('Location', 'eastoutside'); grid on; box on

%% P300 peak amplitude and latency
% The P300 of each channel: the maximum of the difference wave in the 250-500 ms window and its
% latency.
iw = find(win);
[~, k] = max(diff_wave(:, iw), [], 2);
p300_amp = diff_wave(sub2ind(size(diff_wave), (1:16)', iw(k)'));
p300_lat = t_ms(iw(k))';
fprintf('channel   P300 amplitude (record units)   latency (ms)\n');
for ch = 1 : 16
    fprintf('%7d   %29.3e   %12.0f\n', ch, p300_amp(ch), p300_lat(ch));
end

%% Single trials and convergence
% The target epochs of the channel with the largest P300 as an image (one row per epoch, color
% range +/- 3 standard deviations of the epochs): a single epoch is dominated by the ongoing EEG
% and the P300 is hardly visible in it, which is why the epochs are averaged. Then the correlation
% of the average of K randomly chosen target epochs with the average of all of them, versus K (20
% random subsets per K): it rises steadily with K (about 0.7 for 20 epochs and 0.8 for 40 here), the
% $1/\sqrt{K}$ decrease of the residual EEG.
ch0 = best(1);
figure('Units', 'inches', 'Position', [1 1 14 5]);
Et0 = squeeze(E_t(ch0, :, :));
lim = 3*std(Et0(:)); % robust color range (a few epochs have large peaks)
% every 4th sample (128 Hz, above twice the 35-Hz band edge): a lighter image, the same content
imagesc(t_ms(1:4:end), 1:size(E_t, 3), Et0(1:4:end, :)', [-lim lim]); axis xy
colormap(gca, redblue_map()); cb = colorbar; cb.Label.String = 'Amplitude (record units)';
xline(0, 'k');
xlabel('Time re stimulus (ms)'); ylabel('Target epoch');
title(sprintf('Channel %d: single target epochs are dominated by the ongoing EEG', ch0));

K_all = size(E_t, 3);
K_list = [1, 2, 5, 10, 20, 40, K_all];
n_rep = 20;
conv = zeros(n_rep, numel(K_list));
ref = erp_target(ch0, :);
for r = 1 : n_rep
    [~, order] = sort(rand(1, K_all)); % a random permutation of the epochs
    for j = 1 : numel(K_list)
        c = corrcoef(mean(Et0(:, order(1:K_list(j))), 2), ref);
        conv(r, j) = c(1, 2);
    end
end
conv_median = median(conv, 1);
figure('Units', 'inches', 'Position', [1 1 10 4.5]);
semilogx(repmat(K_list, n_rep, 1), conv, '.', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off'); hold on
semilogx(K_list(1), conv(1, 1), '.', 'Color', [0.6 0.6 0.6], 'DisplayName', 'random subsets');
semilogx(K_list, conv_median, 'ko-', 'DisplayName', 'median of 20 subsets');
set(gca, 'XTick', K_list);
xlabel('Number of averaged target epochs K'); ylabel('Correlation with the all-epoch average');
title(sprintf('Channel %d: the average converges as the number of trials grows', ch0));
legend('Location', 'eastoutside'); grid on
fprintf('K = %s\nmedian correlation = %s\n', mat2str(K_list), mat2str(round(conv_median, 3)));

%% Band power around the stimulus (ERD/ERS)
% The power of a rhythm around the stimulus keeps the activity that is not phase-locked, which the
% plain average cancels. Twenty 6-s trials of channel 8 (preprocessed above), starting 3 to 3.5 s before a
% target stimulus, are aligned on the stimulus by `trigger_avg_erp`, filtered in the alpha (8-12 Hz)
% and beta (12-32 Hz) bands, squared and averaged; `trigger_avg_tf_erp` gives the time-frequency map
% of the same trials (analytic Morlet wavelets, 1-40 Hz, 10 per octave), shown in dB relative to its
% mean over the second before the stimulus (an ERSP map). In this visual P300 task there is no
% clear alpha or beta desynchronization: the band power fluctuates by a few tens of percent, and the
% power increase below about 8 Hz after the stimulus is the evoked response itself.
targets = find(stim == 33285);
targets = targets(6:25);
pre_s = round(3*fs) + mod((0:19)*37, round(0.5*fs)); % 3 to 3.5 s before
trials = cell(1, 20);
for k = 1 : 20
    trials{k} = x(8, targets(k) - pre_s(k) : targets(k) - pre_s(k) + 6*fs - 1); % 6-s trials of channel 8
end
onset = pre_s/fs;
[erp_beta, ~, trig_sec, tvec] = trigger_avg_erp(trials, fs, 'beta', onset, 2, []);
erp_alpha = trigger_avg_erp(trials, fs, 'alpha', onset, 2, []);
[erp_tf, ~, trig_tf, t_tf, f_tf] = trigger_avg_tf_erp(trials, fs, onset, 2, 'CWT', [], [], [], [], [], [1, 40], 10);
t_tf = t_tf(:)' - trig_tf;
ref_tf = t_tf >= -1 & t_tf < 0;
ersp = 10*log10(erp_tf ./ mean(erp_tf(:, ref_tf), 2));

figure('Units', 'inches', 'Position', [1 1 14 4.5]);
subplot(121)
tb = tvec(:)' - trig_sec;
kb = tb >= -2.5 & tb <= 1.5; % away from the trial ends (filter edges)
plot(tb(kb), erp_beta(kb), 'DisplayName', 'beta (12-32 Hz)'); hold on
plot(tb(kb), erp_alpha(kb), 'DisplayName', 'alpha (8-12 Hz)');
xline(0, 'k:', 'HandleVisibility', 'off');
xlabel('Time re stimulus (s)'); ylabel('Band power (record units^2)');
title('trigger\_avg\_erp: band power, 20 target trials, channel 8');
legend('Location', 'eastoutside'); grid on
subplot(122)
keep = t_tf >= -2.5 & t_tf <= 1.5;
pcolor(t_tf(keep), f_tf(:), ersp(:, keep)); shading flat
set(gca, 'YScale', 'log'); clim([-6 6]); colormap(gca, redblue_map());
cb = colorbar; cb.Label.String = 'Power change (dB)';
xline(0, 'k:');
xlabel('Time re stimulus (s)'); ylabel('Frequency (Hz)');
title('trigger\_avg\_tf\_erp (CWT): power re the second before the stimulus');

%% ERD/ERS areas
% `erp_quantification` detects the ERD (power below the reference band, mean +/- 3 SD over -1.3 to
% -0.3 s) and the ERS (above it) after the event and returns their areas. In a P300 speller the
% stimuli follow each other every few hundred milliseconds, so the band power above has no clean
% reference period; the areas are illustrated on a synthetic motor band-power curve (5 s at 512 Hz,
% event at 2 s, a power dip at 2.4 s and a rebound at 3.4 s).
te = (0:5*512-1)/512;
erp_motor = 10 + 0.2*sin(2*pi*3*te) - 4*exp(-((te - 2.4)/0.15).^2) + 5*exp(-((te - 3.4)/0.2).^2);
[erd, ers, quant] = erp_quantification(erp_motor, 512, 2);
erd_area = erd{1}
ers_area = ers{1}
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
patch([-1.3 -0.3 -0.3 -1.3], [min(quant) min(quant) max(quant) max(quant)], [0.88 0.88 0.88], 'EdgeColor', 'none', 'DisplayName', 'reference period'); hold on
plot(te - 2, quant, 'LineWidth', 1.5, 'DisplayName', 'band power');
yline(100, 'k', 'HandleVisibility', 'off');
xlabel('Time re event (s)'); ylabel('Band power (% of the reference mean)');
title(sprintf('Synthetic motor band power: ERD (dip) area %.2f, ERS (rebound) area %.2f', erd_area, ers_area));
legend('Location', 'eastoutside'); grid on

%% Local functions
function E = erp_epochs(x, stim, code, pre, post)
% Epochs (channels x time x epochs) of the stimuli of one code, baseline-corrected on the pre samples
s = find(stim == code);
s = s(s - pre >= 1 & s + post - 1 <= size(x, 2));
E = zeros(size(x, 1), pre + post, numel(s));
for k = 1 : numel(s)
    E(:, :, k) = x(:, s(k) - pre : s(k) + post - 1);
end
E = E - mean(E(:, 1:pre, :), 2);
end

function c = redblue_map()
% Diverging colormap (64 levels): dark blue (negative), white (zero), dark red (positive)
n = 32;
lo = [0.02 0.19 0.38]; hi = [0.40 0.00 0.12]; w = [1 1 1];
c = [lo + (w - lo).*linspace(0, 1, n)'; w + (hi - w).*linspace(0, 1, n)'];
end
