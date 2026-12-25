% example_eeg_phase_snr - Robust instantaneous phase and frequency of an EEG
%   alpha rhythm by randomized narrowband filters (dithering, center
%   frequency and bandwidth perturbations), the SNR of the analytic signal,
%   and Kalman smoothing of the average instantaneous frequency, in the
%   statistical framework of Sameni and Seraj (2017).
%
% Revision History:
%   2017: First release (Test_StstclFrmwrk_SNRver_KalmanSmooth of the EEG
%       phase analysis toolbox)
%   2026: Renamed (snake_case); the legacy recording (EEG.mat, 160 Hz) is
%       not available: the example uses 37 s of the sample record
%       eeg_0001 (250 Hz); nanmean and nanvar are mean and var with
%       'omitnan'; the final spectrum figure is a single plot. Python twin:
%       python/examples/eeg/example_eeg_phase_snr.py
%   2026: Narration tied to the statistical framework of the references
%       (cited in full); five captioned figures with units (the band and
%       its envelope, the frequency ensemble, the SNR versus the envelope,
%       the Kalman-smoothed frequency, the resonator tracking); the unused
%       shifted-center bands are removed.
%   2026: Renamed from test_eeg_phase_snr (the test_ prefix is reserved for the unit tests).
%
% Esmaeil Seraj and Reza Sameni, 2017
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% How reliable is the instantaneous phase of an EEG rhythm? In the statistical framework of Sameni
% and Seraj [2], the analytic signal of a narrowband EEG component is a deterministic part (the
% rhythm, of envelope A) plus a random part (the background activity that falls in the same band and
% the arbitrary details of the filter, of variance sigma^2). The ratio of the two, the SNR of the
% analytic signal, sets the statistics of the phase: at a high SNR the phase is close to that of the
% rhythm, and as the SNR drops its distribution widens towards a uniform one, which is why the phase
% of the low-amplitude epochs of the EEG is unreliable [1, 2]. The deterministic part and sigma^2
% are not observed; [2] estimates them by Monte Carlo, with an ensemble of analytic signals obtained
% from slightly randomized versions of the same narrowband filter:
%
% * dithering: a small noise limited to the band is added to the signal;
% * center frequency randomization;
% * bandwidth randomization;
% * all of them together.
%
% The ensemble mean estimates the deterministic part, the spread of the ensemble estimates sigma^2,
% and their ratio is an SNR of the analytic signal at every sample. The average instantaneous
% frequency of the ensemble is then smoothed by a Kalman smoother with a random-walk model
% (`tf_filter_kalman`) whose observation noise is the ensemble variance: the smoother trusts the
% frequency where the ensemble agrees and bridges the epochs where it does not. Finally the alpha
% rhythm is tracked by a resonator (AR) Kalman model (`notch_filter_kalman_ar`), another estimate of
% the rhythm.
%
% What to look for: the SNR of the analytic signal follows the envelope of the alpha band and drops
% in its low-amplitude epochs, where the ensemble frequencies spread; the Kalman smoother follows the
% frequency where the SNR is high and smooths over the low-SNR epochs. Try more iterations (`Itr`),
% larger randomizations (`bw_base_dev`, `f0_dev`) or a wider bandwidth (`bw_base`).
%
% References:
%
% 1. E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
%    brain-computer interface systems," Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017.
%    https://doi.org/10.1088/1361-6579/aa5bba
% 2. R. Sameni and E. Seraj, "A robust statistical framework for instantaneous electroencephalogram
%    phase and frequency estimation and analysis," Physiological Measurement, vol. 38, no. 12,
%    pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1

clear
close all
clc

%% Parameters and data
% 37 s of the single-channel EEG eeg_0001 (250 Hz; its amplitude unit is not documented, so the
% amplitudes are in arbitrary units, a.u.). The narrowband filter is `bp_filter_complex_ma` (a cascade
% of 6 moving averages applied to the frequency-shifted signal) at 10 Hz with a null-to-null bandwidth
% `bw_base` of 2 Hz: its -3 dB passband is about 10 $\pm$ 0.2 Hz. The ensemble has `Itr` = 10 randomized
% filters; the randomizations are small: a dither of standard deviation $10^{-4}$ a.u., center
% frequency offsets of at most $10^{-6}$ Hz and bandwidths widened by up to 0.1 Hz (the parameters of
% the legacy example). The first and last 3.5 s (filter transients) are removed.
rec = load('eeg_0001.mat');
fs = rec.fs;
f0 = 10; f0_dev = 1e-6;                      % alpha rhythm and its center frequency deviation (Hz)
bw_base = 2.0; bw_base_dev = 0.1;            % null-to-null bandwidth and its deviation (Hz)
dither_std = 1.0e-4; order = 6; Itr = 10;    % dither SD (a.u.), moving averages, filters
transient = round(3.5*fs);
s = rec.data(1, round(10*fs):round(47*fs));
N = length(s);

%% Reference narrowband signal
% The alpha band filtered with the unperturbed filter, and its analytic signal (Hilbert transform).
bp = @(x, fc, bw) bp_filter_complex_ma(x, fc/fs, bw/fs, order); % the band of x around fc (Hz), null-to-null bandwidth bw (Hz)
s_BP = bp(s, f0, bw_base);
s_a = hilbert(s_BP);

%% Randomized filters
% For each iteration: a dithered, a frequency-randomized, a bandwidth-randomized and a fully
% randomized analytic signal. A change of the filter acts on the EEG like an additive noise in the
% band; its effective power, relative to the band power of a white noise, is measured on a white noise
% `n0` filtered by the perturbed and the unperturbed filters. The bandwidth enters the filter through
% its integer moving-average length round(2 fs / bw), so a draw within about 0.004 Hz of 2 Hz gives the
% unperturbed filter: a zero effective power, and a 0/0 that the SNR below leaves out (nanmean).
xx_dith = zeros(Itr, N); xx_f = zeros(Itr, N); xx_bw = zeros(Itr, N); xx_all = zeros(Itr, N);
ph = zeros(Itr, N); freq = zeros(Itr, N);
bw = zeros(Itr, 1); f = zeros(Itr, 1);
effective_power_bw = zeros(Itr, 1); effective_power_all = zeros(Itr, 1);
n0 = randn(1, N);
n0_band_limited = hilbert(bp(n0, f0, bw_base));
n0_var = var(n0_band_limited);
for k = 1 : Itr
    dither = bp(randn(1, N), f0, bw_base);
    dither = dither_std*dither/std(dither);
    xx_dith(k, :) = hilbert(bp(s, f0, bw_base) + dither);
    bw(k) = bw_base + bw_base_dev*rand;                  % only wider deviations
    f(k) = f0 + f0_dev*(2*rand - 1);
    xx_f(k, :) = hilbert(bp(s, f(k), bw_base));          % center frequency randomization
    noise_bw = hilbert(bp(n0, f0, bw(k))) - n0_band_limited;
    noise_all = hilbert(bp(n0, f(k), bw(k))) - n0_band_limited;
    xx_bw(k, :) = hilbert(bp(s, f0, bw(k)));             % bandwidth randomization
    xx_all(k, :) = hilbert(bp(s, f(k), bw(k)) + dither); % all randomizations
    effective_power_bw(k) = var(noise_bw)/n0_var;
    effective_power_all(k) = var(noise_all)/n0_var;
    ph(k, :) = unwrap(atan2(imag(xx_all(k, :)), real(xx_all(k, :))));
    freq(k, :) = fs*diff([ph(k, 1) ph(k, :)])/(2*pi);    % instantaneous frequency (Hz)
end

%% Ensemble statistics
% The mean instantaneous frequency of the ensemble and its standard deviation at each sample, on the
% steady-state part (30 s).
keep = transient + 1 : N - transient;   % the steady-state part
s = s(keep); s_BP = s_BP(keep); s_a = s_a(keep);
ph = ph(:, keep); freq = freq(:, keep);
freq_mean = mean(freq, 1);              % Hz
freq_std = std(freq, [], 1);            % Hz

%% SNR of the analytic signal
% For each randomization, the power of the deterministic part, $|\bar{x}_a|^2/2$ (the ensemble mean
% $\bar{x}_a$, or the unperturbed analytic signal), over the power of the random part: the variance of
% the ensemble around it, normalized by the effective power of the randomization and corrected for the
% dither power. The four normalizations differ, so the four SNRs have different levels (tens of dB
% apart); what they share is their variation in time.
xx_dith = xx_dith(:, keep);
xx_dith_mean = mean(xx_dith, 1);
snr_dith = 10*log10((abs(xx_dith_mean).^2/2)./(var(xx_dith - xx_dith_mean, [], 1) - dither_std^2/2));
xx_f = xx_f(:, keep);
xx_f_mean = mean(xx_f, 1);
snr_f = 10*log10((abs(xx_f_mean).^2/2)./var((xx_f - xx_f_mean)/n0_var, [], 1, 'omitnan'));
xx_bw = xx_bw(:, keep);
noise_bw_normalized = (xx_bw - s_a)./sqrt(effective_power_bw); % 0/0 for the draws that give the unperturbed filter
snr_bw = 10*log10((abs(s_a).^2/2)./mean(abs(noise_bw_normalized).^2, 1, 'omitnan'));
xx_all = xx_all(:, keep);
xx_all_mean = mean(xx_all, 1);
noise_all_normalized = (xx_all - s_a)./sqrt(effective_power_all);
snr_all = 10*log10((abs(xx_all_mean).^2/2)./(mean(abs(noise_all_normalized).^2, 1, 'omitnan') - dither_std^2/2));

%% Kalman smoothing of the instantaneous frequency
% The average instantaneous frequency is the observation of a random walk, $f(n+1) = f(n) + v(n)$, with
% an observation noise variance R(n) equal to the ensemble variance (the ensemble SD smoothed by a
% 50-sample, 0.2-s moving average applied forward and backward, then squared),
% and two process noise variances Q, $10^{-5}$ and $10^{-3}$ Hz$^2$ per sample: the larger one follows
% faster frequency changes. The resonator Kalman model of `notch_filter_kalman_ar` tracks the 10 Hz
% rhythm in the band-limited signal (process noise variance Q = 1 a.u.$^2$, observation noise variance
% R fixed at 1000 times the variance of the band: with `gamma` = 1, R is not adapted and the 3-s
% adaptation window has no effect); the rhythm is the band minus the output of the notch.
wlen = 50;
R = filtfilt(ones(1, wlen), wlen, freq_std).^2;
[~, ys] = tf_filter_kalman(freq_mean, 1, [1 -1], 1e-5, R, [], round(0.5*fs)); % 0.5 s innovation monitoring window
[~, ys2] = tf_filter_kalman(freq_mean, 1, [1 -1], 1e-3, R, [], round(0.5*fs));
[y1, y2] = notch_filter_kalman_ar(s_BP, f0, fs, 3, 1, 1000*var(s_BP), 1); % gamma = 1: fixed R

%% Figure 1: the alpha band and its envelope
% The EEG over the 30 s of the steady state (top) and its 10 Hz band (blue) with the envelope of the
% band, the modulus of the analytic signal (black, bottom). The band is narrow ($\pm$0.2 Hz), so it
% holds a small part of the EEG power (RMS ratio printed). The alpha rhythm waxes and wanes; the
% low-amplitude epochs, where the envelope is below its 20th percentile, are shaded in red in all the
% figures.
t = (0 : length(s) - 1)/fs;
env = abs(s_a);                         % envelope of the band (a.u.)
low = env <= prctile(env, 20);          % low-amplitude epochs
fprintf('RMS of the 10 Hz band / RMS of the EEG (mean removed): %.3f\n', std(s_BP)/std(s));
figure('Units', 'inches', 'Position', [1 1 14 5.6]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(t, s - mean(s), 'Color', [0.4 0.4 0.4], 'LineWidth', 0.5);
title('EEG (mean removed)'); ylabel('Amplitude (a.u.)'); grid on
ax2 = nexttile; hold on
plot(t, s_BP, 'Color', [0.12 0.47 0.71], 'LineWidth', 0.5);
plot(t, env, 'k');
title('The 10 Hz band and its envelope; low-amplitude epochs shaded');
legend('10 Hz band', 'envelope', 'FontSize', 8, 'Location', 'eastoutside');
ylabel('Amplitude (a.u.)'); xlabel('Time (s)'); grid on
for a = [ax1 ax2], shade(a, low, t); end
linkaxes([ax1 ax2], 'x'); xlim(ax1, [t(1) t(end)]);

%% Figure 2: the ensemble of instantaneous frequencies
% The instantaneous frequencies of the 10 randomized analytic signals (grey) and their mean (black,
% top), and the standard deviation of the ensemble at each sample (bottom, logarithmic scale). The
% randomizations are small, so the ensemble is tight (hundredths of a Hz), but its spread is several
% times larger in the low-amplitude epochs than elsewhere (medians printed): there, filters that are
% equally acceptable give different frequencies, the signature of a low SNR.
fprintf('SD of the ensemble frequencies: median %.4f Hz in the low-amplitude epochs, %.4f Hz elsewhere\n', ...
    median(freq_std(low)), median(freq_std(~low)));
figure('Units', 'inches', 'Position', [1 1 14 5.6]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile; hold on
plot(t, freq, 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);
plot(t, freq_mean, 'k', 'LineWidth', 1);
ylim([f0 - 1.5, f0 + 1.5]); ylabel('Frequency (Hz)');
title(sprintf('Instantaneous frequency of the %d randomized filters (grey) and their mean (black)', Itr)); grid on
ax2 = nexttile;
semilogy(t, freq_std, 'k');
ylabel('SD (Hz)'); xlabel('Time (s)'); title('Standard deviation of the ensemble frequencies'); grid on
for a = [ax1 ax2], shade(a, low, t); end
linkaxes([ax1 ax2], 'x'); xlim(ax1, [t(1) t(end)]);

%% Figure 3: the SNR of the analytic signal follows the envelope
% The SNR of the analytic signal for each randomization (dB, left) and its relation to the envelope of
% the band for the full randomization (right; one dot per 10 samples). The four SNR curves are offset
% from each other by their normalizations but rise and fall together, with the envelope: the SNR of
% the analytic signal is a sample-by-sample measure of the reliability of the phase, low in the
% low-amplitude epochs (correlations with the envelope in dB printed).
env_db = 20*log10(env);
snrs = {snr_dith, snr_f, snr_bw, snr_all};
snr_names = {'dithering', 'center frequency', 'bandwidth', 'all'};
for k = 1 : 4
    ok = isfinite(snrs{k});
    c = corrcoef(snrs{k}(ok), env_db(ok));
    fprintf('SNR (%s): median %.1f dB; correlation with the envelope (dB) %.2f\n', snr_names{k}, median(snrs{k}(ok)), c(1, 2));
end
figure('Units', 'inches', 'Position', [1 1 14 4.8]);
tiledlayout(1, 3, 'TileSpacing', 'compact');
ax1 = nexttile([1 2]); hold on
for k = 1 : 4
    plot(t, snrs{k}, 'LineWidth', 0.8);
end
xlabel('Time (s)'); ylabel('SNR (dB)'); title('SNR of the analytic signal for each randomization');
legend(snr_names, 'FontSize', 8, 'Location', 'eastoutside'); grid on
xlim([t(1) t(end)]);
shade(ax1, low, t);
nexttile;
plot(env_db(1:10:end), snr_all(1:10:end), '.', 'MarkerSize', 5, 'Color', [0.84 0.15 0.16]);
xlabel('Envelope (dB re 1 a.u.)'); ylabel('SNR, all randomizations (dB)'); title('SNR versus envelope'); grid on

%% Figure 4: Kalman smoothing of the instantaneous frequency
% The mean instantaneous frequency of the ensemble (grey) and its Kalman-smoothed versions with the
% process noise variances $10^{-5}$ (red) and $10^{-3}$ Hz$^2$ (blue). Where the ensemble variance (the
% observation noise of the smoother) is small, both follow the mean frequency; in the low-amplitude
% epochs, where it is large, the smoother relies on its random-walk model and bridges the frequency
% excursions, more so with the smaller process noise.
figure('Units', 'inches', 'Position', [1 1 14 4]);
hold on
plot(t, freq_mean, 'Color', [0.6 0.6 0.6], 'LineWidth', 1.5);
plot(t, ys, 'r', 'LineWidth', 1.5);
plot(t, ys2, 'b', 'LineWidth', 1);
ylim([f0 - 1.5, f0 + 1.5]); xlim([t(1) t(end)]);
xlabel('Time (s)'); ylabel('Frequency (Hz)'); title('Instantaneous frequency of the alpha rhythm');
legend('ensemble mean', 'Kalman smoother, Q = 1e-5 Hz^2', 'Kalman smoother, Q = 1e-3 Hz^2', 'FontSize', 8, 'Location', 'eastoutside');
grid on
shade(gca, low, t);

%% Figure 5: tracking the rhythm with a resonator Kalman model
% The 10 Hz band (grey) and the rhythm tracked by the resonator model of `notch_filter_kalman_ar`, by
% the Kalman filter (causal, red) and by the smoother (black), over 3 s (top), and the tracking errors,
% the band minus the tracked rhythm, over the 30 s (bottom). Both follow the band closely. The error of
% the causal filter, a few percent of the band, is proportional to the rhythm (it follows the envelope
% of Figure 1): a small lag and amplitude error of the causal estimate. The smoother, which also uses the
% future samples, has an error more than ten times smaller (RMS errors printed, relative to the RMS of
% the band).
fprintf('RMS tracking error / RMS of the band: %.3f (filter), %.3f (smoother)\n', std(y1)/std(s_BP), std(y2)/std(s_BP));
zoom = t >= 10 & t < 13;
figure('Units', 'inches', 'Position', [1 1 14 5.6]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile; hold on
plot(t(zoom), s_BP(zoom), 'Color', [0.6 0.6 0.6], 'LineWidth', 3);
plot(t(zoom), s_BP(zoom) - y1(zoom), 'r');
plot(t(zoom), s_BP(zoom) - y2(zoom), 'k');
title('The alpha rhythm tracked by the resonator Kalman model (3 s)'); xlabel('Time (s)'); ylabel('Amplitude (a.u.)');
legend('10 Hz band', 'resonator, Kalman filter', 'resonator, Kalman smoother', 'FontSize', 8, 'Location', 'eastoutside'); grid on
ax2 = nexttile; hold on
plot(t, y1, 'r', 'LineWidth', 0.6);
plot(t, y2, 'k', 'LineWidth', 0.6);
title('Tracking error: band minus tracked rhythm'); xlabel('Time (s)'); ylabel('Amplitude (a.u.)');
legend('Kalman filter', 'Kalman smoother', 'FontSize', 8, 'Location', 'eastoutside'); grid on
xlim([t(1) t(end)]);
shade(ax2, low, t);

function shade(a, mask, tt)
% Shade the runs of mask on the time axis tt (s) of the axes a, behind the curves
d = diff([0, double(mask(:).'), 0]);
s0 = find(d == 1); s1 = find(d == -1) - 1;
yl = ylim(a);
for k = 1 : length(s0)
    h = patch(a, tt([s0(k) s1(k) s1(k) s0(k)]), yl([1 1 2 2]), 'r', 'FaceAlpha', 0.15, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
    uistack(h, 'bottom');
end
ylim(a, yl);
end
