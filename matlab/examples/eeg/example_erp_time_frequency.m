% example_erp_time_frequency - Trials synchronized on a stimulus, their
%   time-frequency maps, and the instantaneous phase of the alpha rhythm.
%
%   trigger_synch, trigger_avg_tf_erp (STFT, CWT and narrow-band channels)
%   and phase_est on trials of a P300 recording.
%
% Revision History:
%   2026: First release. Python twin: python/examples/eeg/example_erp_time_frequency.py
%   2026: Trial images before and after trigger_synch; averaged ERPs of the
%       target and non-target stimuli with their SEM and the P300 latency.
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Trials synchronized on a stimulus, their time-frequency maps, and the alpha phase
% An event-related analysis starts by cutting the trials so that the events (stimuli or movement onsets) fall
% at the same time: trigger_synch keeps, in every trial, the same number of samples before and after its
% event and stacks them (one row per trial). The averaged time-frequency power of the synchronized trials,
% trigger_avg_tf_erp, shows which rhythms change after the event; three maps are available: the short-time
% Fourier transform (STFT), the analytic Morlet continuous wavelet transform (CWT) and narrow-band channels of
% 1 Hz from 1 to 40 Hz (NBCH). Finally, phase_est estimates the instantaneous phase, frequency and envelope of
% a rhythm (here the alpha band around 10 Hz) from the analytic signal of the band, averaged over a few
% randomly perturbed band-pass filters for robustness.
%
% The data are twenty 6-s trials of channel 8 of a P300 recording (eeg_0004, 512 Hz, units not documented),
% starting 3 to 3.5 s before a target stimulus, as in example_erp_analysis.
%
% What to look for: the event at the same time in all the synchronized trials; the averaged event-related
% potential (ERP) of the target stimuli against that of non-target stimuli, with the positive P300 wave
% after the targets; the change of the alpha-band
% power after the stimulus in the three maps; the alpha envelope and the instantaneous frequency close to
% 10 Hz where the alpha rhythm is strong. phase_est draws randn (a dither) and rand (the filter
% perturbations); MATLAB's randn has no NumPy equivalent, so the twins agree closely (within about 1 %), not
% sample by sample. Try a 2-s STFT window for a finer
% frequency resolution, or the beta band (13-30 Hz) in phase_est.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Trials around target stimuli
% Twenty 6-s trials of channel 8, starting 3 to 3.5 s before a target stimulus (code 33285 of the stimulation
% channel 17); the start offsets are spread deterministically (steps of 37 samples, modulo 0.5 s), and
% onset holds the stimulus time in each trial (s).
rec = load('eeg_0004.mat');
fs = rec.fs;
n_trials = 20; trial_s = 6.0; % number of trials, trial length (s)
targets = find(rec.data(17, :) == 33285);
targets = targets(6 : 5 + n_trials);
pre = round(3*fs) + mod((0 : n_trials - 1)*37, round(0.5*fs)); % samples before each stimulus
trials = cell(1, n_trials);
for k = 1 : n_trials
    trials{k} = rec.data(8, targets(k) - pre(k) : targets(k) - pre(k) + round(trial_s*fs) - 1);
end
onset = pre/fs;
fprintf('%d trials of %d samples, fs = %g Hz; onsets from %.3f to %.3f s\n', numel(trials), ...
    numel(trials{1}), fs, min(onset), max(onset));

%% Synchronized trials
% trigger_synch keeps 2 s after each stimulus and, before it, as many samples as the earliest onset: every
% stimulus then falls at trigger_time_sec on the common time axis.
after_s = 2.0; % seconds kept after the stimulus
[ens, synch, trig_sec, tvec] = trigger_synch(trials, fs, onset, after_s, []);
fprintf('ensemble: %d trials x %d samples; stimulus at %.4f s\n', size(ens, 1), size(ens, 2), trig_sec);
fprintf(['stimulus at sample %d (1-based) of every synchronized trial; trial standard deviation %.4g ' ...
    '(units of the recording)\n'], round(trig_sec*fs), std(ens(:)));

%%
% What to look for: the trials as images (one row per trial, mean removed, colour clipped at 3 standard
% deviations), before and after `trigger_synch`. Before (left), the stimuli (white dots) are at different times
% in each trial; after (right), they are all on the dashed line.
trials_arr = cell2mat(trials(:));
clip = 3*std(trials_arr(:), 1);
t_trial = (0 : size(trials_arr, 2) - 1)/fs;
figure('Position', [50 50 1400 460]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; hold on
imagesc(t_trial, 1 : n_trials, trials_arr - mean(trials_arr, 2), [-clip clip]);
plot(onset, 1 : n_trials, 'o', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k');
axis ij tight; set(gca, 'YTick', [1 5 10 15 20]);
xlabel('time from the start of the trial (s)'); ylabel('trial');
title('(a) Cut trials: the stimulus moves from trial to trial');
colormap(gca, flipud(redblue_map()));
nexttile;
tv = tvec(:)';
imagesc(tv - trig_sec, 1 : n_trials, ens - mean(ens, 2), [-clip clip]);
xline(0.0, 'k--'); set(gca, 'YTick', [1 5 10 15 20]);
xlabel('time from the stimulus (s)'); ylabel('trial');
title('(b) After trigger\_synch: the stimuli are aligned');
colormap(gca, flipud(redblue_map()));
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'EEG, channel 8 (a.u.)';
title(tl, 'trigger\_synch aligns the trials on their stimulus');

%%
% Single trials are dominated by the background EEG: the response to the stimulus is not visible trial by
% trial, which is why the trials are averaged.

%% The averaged event-related potential
% Twenty trials are too few for a reliable ERP in this recording, so the ERP uses all the target stimuli
% and, for comparison, every fifth non-target stimulus (code 33286), a similar number. Every channel is
% band-pass filtered for the ERP (a zero-phase lowpass at `f_hp` = 0.5 Hz subtracted, against the slow
% drifts, then a zero-phase lowpass at `f_lp` = 10 Hz). Epochs from 0.2 s before to 0.8 s after each stimulus
% are cut and corrected by their mean over the 0.2 s before the stimulus; epochs whose peak-to-peak amplitude
% exceeds `reject` = 3 times the median peak-to-peak amplitude of their class (artefacts) are rejected. The
% mean over the epochs is the ERP, and its standard error (SEM) is the standard deviation over the epochs
% divided by the square root of their number. The P300 latency is the time, within 0.25-0.6 s, where the
% difference between the target and the non-target ERPs is largest relative to its standard error.
f_hp = 0.5; f_lp = 10.0; reject = 3.0; % Hz, Hz, multiple of the median peak-to-peak amplitude
eeg_f = rec.data(1 : 16, :) - lp_filter_zero_phase(rec.data(1 : 16, :), f_hp/fs);
eeg_f = lp_filter_zero_phase(eeg_f, f_lp/fs);
n_pre = round(0.2*fs); n_post = round(0.8*fs);
t_ep = (-n_pre : n_post - 1)/fs;
stim_t = find(rec.data(17, :) == 33285);
stim_n = find(rec.data(17, :) == 33286);
stim_n = stim_n(1 : 5 : end);
p3_win = t_ep >= 0.25 & t_ep <= 0.6;
chans = [3, 8];
erp = cell(1, 2);
for c = 1 : 2
    e_t = erp_epochs(eeg_f(chans(c), :), stim_t, n_pre, n_post, reject);
    e_n = erp_epochs(eeg_f(chans(c), :), stim_n, n_pre, n_post, reject);
    m_t = mean(e_t, 1); m_n = mean(e_n, 1);
    sem_t = std(e_t, 0, 1)/sqrt(size(e_t, 1));
    sem_n = std(e_n, 0, 1)/sqrt(size(e_n, 1));
    z_diff = (m_t - m_n)./sqrt(sem_t.^2 + sem_n.^2);
    zw = z_diff(p3_win); tw = t_ep(p3_win);
    [zmax, k] = max(zw);
    erp{c} = {m_t, sem_t, m_n, sem_n, tw(k), size(e_t, 1), size(e_n, 1)};
    fprintf('channel %d: %d target and %d non-target epochs kept; largest difference at %.0f ms, %.1f standard errors\n', ...
        chans(c), size(e_t, 1), size(e_n, 1), 1000*tw(k), zmax);
end

%%
% What to look for: the target ERP (red) and the non-target ERP (blue), each with a band of +/- 1 SEM, on
% channel 3 (left) and channel 8 (right, the channel of the rest of the example). On channel 3 the target ERP
% has a broad positive wave a few hundred milliseconds after the stimulus that the non-target ERP lacks: the
% P300 (dotted line at its latency), several standard errors above the non-target ERP. On channel 8 the two
% ERPs stay within a few SEMs of each other: the P300 is not equally visible on every channel.
figure('Position', [50 50 1400 480]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
red = [0.84 0.15 0.16]; blue = [0.12 0.47 0.71];
ax = gobjects(1, 2);
for c = 1 : 2
    [m_t, sem_t, m_n, sem_n, lat, n_t, n_n] = erp{c}{:};
    ax(c) = nexttile; hold on
    fill([t_ep fliplr(t_ep)], [m_t - sem_t fliplr(m_t + sem_t)], red, 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(t_ep, m_t, 'Color', red, 'LineWidth', 1.5, 'DisplayName', sprintf('targets (%d epochs)', n_t));
    fill([t_ep fliplr(t_ep)], [m_n - sem_n fliplr(m_n + sem_n)], blue, 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(t_ep, m_n, 'Color', blue, 'LineWidth', 1.5, 'DisplayName', sprintf('non-targets (%d epochs)', n_n));
    xline(0.0, 'k--', 'HandleVisibility', 'off');
    xline(lat, 'k:', 'LineWidth', 1.2, 'DisplayName', sprintf('largest difference, %.0f ms', 1000*lat));
    yline(0.0, 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    xlabel('time from the stimulus (s)'); title(sprintf('Channel %d', chans(c)));
    legend('Location', 'northwest', 'FontSize', 8); grid on; box on
end
ylabel(ax(1), 'ERP (a.u.), mean +/- SEM');
linkaxes(ax, 'y');
title(tl, 'Averaged ERPs: the P300 after the target stimuli stands out on channel 3, not on channel 8');

%%
% Averaging reveals what single trials hide, provided the trials are aligned on the stimulus; the number of
% trials sets the SEM, hence which differences can be trusted.

%% Averaged time-frequency maps
% The STFT uses its default 0.5-s Hamming window; the CWT 1 to 40 Hz with 10 voices per octave (the
% defaults); the NBCH map 1-Hz bands from 1 to 40 Hz. For each map, the ratio of the mean alpha-band (8-13 Hz)
% power in the second after the stimulus to that in the second before it is printed: below 1 is a decrease
% of the alpha power after the stimulus (a desynchronization). The figure shows, left, the CWT map from 1 to
% 40 Hz as an event-related change: at each frequency, the power in dB relative to its mean over the second
% before the stimulus (10 log10 of the ratio; blue: a decrease, red: an increase), which removes the 1/f
% shape of the EEG spectrum; and, right, the alpha-band (8-13 Hz) power of the three maps relative to the
% same baseline, from 1.5 s before to 1 s after the stimulus (away from the edges of the trials, where the
% moving averages of NBCH are distorted). This visual P300 task gives only a small alpha change (ratios of
% 0.92 to 1.00, within about 1 dB): the maps of a motor task, with its strong desynchronization, look very
% different. With 20 trials the CWT map is noisy; more trials smooth it.
methods = {'STFT', 'CWT', 'NBCH'};
maps = cell(1, 3);
ratios = zeros(1, 3);
for m = 1 : 3
    [tf, ~, trig_tf, t_tf, f_tf] = trigger_avg_tf_erp(trials, fs, onset, after_s, methods{m}, []);
    t_tf = t_tf(:)'; f_tf = f_tf(:)';
    maps{m} = {tf, t_tf, f_tf};
    alpha = f_tf >= 8.0 & f_tf <= 13.0;
    before = t_tf >= trig_sec - 1.0 & t_tf < trig_sec;
    after = t_tf > trig_sec & t_tf <= trig_sec + 1.0;
    a_after = tf(alpha, after);
    a_before = tf(alpha, before);
    ratios(m) = mean(a_after(:))/mean(a_before(:));
    fprintf('%s: %d frequencies x %d times; alpha power after / before the stimulus: %.3f\n', methods{m}, ...
        size(tf, 1), size(tf, 2), ratios(m));
end
change_db = 3.0;     % colour range of the event-related change (dB)
shown = [-1.5, 1.0]; % time range of the alpha-band curves, from the stimulus (s)
figure('Position', [100 100 1400 500]);
colororder(gcf, line_colors);
subplot(1, 2, 1);
tf = maps{2}{1}; t_tf = maps{2}{2}; f_tf = maps{2}{3};
band = f_tf >= 1.0 & f_tf <= 40.0;
before = t_tf >= trig_sec - 1.0 & t_tf < trig_sec;
rel = 10*log10(tf(band, :)./mean(tf(band, before), 2));
pcolor(t_tf - trig_sec, f_tf(band), rel);
shading flat
colormap(gca, flipud(redblue_map()));
clim([-change_db change_db]);
cb = colorbar; cb.Label.String = 'change from the baseline (dB)';
xline(0.0, 'k--');
title('CWT power relative to the second before the stimulus');
xlabel('time from the stimulus (s)'); ylabel('frequency (Hz)');
subplot(1, 2, 2);
hold on
for m = 1 : 3
    tf = maps{m}{1}; t_tf = maps{m}{2}; f_tf = maps{m}{3};
    alpha = f_tf >= 8.0 & f_tf <= 13.0;
    before = t_tf >= trig_sec - 1.0 & t_tf < trig_sec;
    p_alpha = mean(tf(alpha, :), 1);
    keep = t_tf - trig_sec >= shown(1) & t_tf - trig_sec <= shown(2);
    plot(t_tf(keep) - trig_sec, 10*log10(p_alpha(keep)/mean(p_alpha(before))), ...
        'DisplayName', sprintf('%s (after / before %.3f)', methods{m}, ratios(m)));
end
xline(0.0, 'k--', 'HandleVisibility', 'off');
yline(0.0, 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
ylim([-change_db change_db]);
title('Alpha-band (8-13 Hz) power: within about 1 dB of the baseline');
xlabel('time from the stimulus (s)'); ylabel('change from the baseline (dB)');
legend('Location', 'northwest');
sgtitle('The visual P300 task changes the alpha power by less than about 1 dB');

%% Instantaneous phase of the alpha rhythm
% phase_est on the first trial, band 10 Hz +/- 2 Hz (a 4-Hz bandwidth covering the alpha rhythm), averaged
% over 5 perturbed filters (a few are enough for this illustration; the default is 100). The random state is
% seeded as MATLAB's rng(0). The figure zooms on 2 s around the stimulus of the trial (from 2 to 4 s): the
% EEG, its alpha-band signal (the real part of the analytic signal) with its envelope, and the instantaneous
% frequency, which stays close to 10 Hz, with ripples where the alpha envelope dips.
rng(0);
f_alpha = 10.0; bw_alpha = 4.0; n_pert = 5; % centre (Hz), bandwidth (Hz), number of perturbations
[phase, freq, amp, z] = phase_est(trials{1}, fs, f_alpha, bw_alpha, n_pert);
fprintf('median instantaneous frequency: %.2f Hz; mean alpha envelope: %.4g\n', median(freq), mean(amp));
fprintf('phase advance over the trial: %.1f cycles\n', (phase(end) - phase(1))/(2*pi));

t = (0 : numel(trials{1}) - 1)/fs;
window = t >= 2.0 & t <= 4.0; % 2 s around the stimulus, so that the alpha cycles can be seen
eeg0 = trials{1} - mean(trials{1});
figure('Position', [50 50 1400 750]);
colororder(gcf, line_colors);
subplot(3, 1, 1);
plot(t(window), eeg0(window), 'Color', [0.4 0.4 0.4], 'LineWidth', 0.6);
xline(onset(1), 'k--');
ylabel('EEG (a.u.)'); grid on
title('Trial 1, channel 8 (mean removed): a slow drift and faster oscillations');
subplot(3, 1, 2);
plot(t(window), real(z(window)), 'Color', [0.12 0.47 0.71], 'LineWidth', 1.0);
hold on
plot(t(window), amp(window), 'Color', [0.84 0.15 0.16], 'LineWidth', 1.5);
xline(onset(1), 'k--', 'HandleVisibility', 'off');
ylabel('alpha (a.u.)'); grid on
title('phase\_est: the alpha-band signal and its envelope');
legend('alpha band (8-12 Hz)', 'alpha envelope', 'Location', 'eastoutside');
subplot(3, 1, 3);
plot(t(window), freq(window), 'Color', [0.58 0.40 0.74]);
hold on
yline(f_alpha, 'k:');
xline(onset(1), 'k--', 'HandleVisibility', 'off');
ylim([0 20]);
ylabel('frequency (Hz)');
xlabel('time (s)');
title('Instantaneous frequency: close to 10 Hz, with ripples where the envelope dips');
legend('instantaneous frequency', '10 Hz', 'Location', 'eastoutside'); grid on

function ep = erp_epochs(x, stims, n_pre, n_post, reject)
% Baseline-corrected epochs of the channel x around the stimulus samples stims, artefacts rejected.
stims = stims(stims > n_pre & stims <= numel(x) - n_post);
ep = zeros(numel(stims), n_pre + n_post);
for k = 1 : numel(stims)
    ep(k, :) = x(stims(k) - n_pre : stims(k) + n_post - 1);
end
ep = ep - mean(ep(:, 1 : n_pre), 2);
ptp = max(ep, [], 2) - min(ep, [], 2);
ep = ep(ptp < reject*median(ptp), :);
end

function c = redblue_map()
% Diverging blue-white-red colour map (256 colours), red for positive values once flipped.
n = 128;
up = linspace(0, 1, n)';
c = [[ones(n, 1), up, up]; [flipud(up), flipud(up), ones(n, 1)]];
end
