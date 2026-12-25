% example_ecg_gen_stochastic - Single-channel synthetic ECG with beat-to-beat
%   variations of the Gaussian kernels and of the heart rate, its beats
%   stacked in the phase domain and their covariance.
%
% Revision History:
%   2023: First release (testSingleChannelECGGeneratorStochastic)
%   2026: Renamed (snake_case); ecg_phase_to_matrix replaces
%       ECGPhaseToMatrix; the unused dipole and noise color parameters were
%       removed. Python twin: python/examples/modeling/example_ecg_gen_stochastic.py
%   2026: Renamed from test_ecg_gen_stochastic (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2023
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Single-channel synthetic ECG with beat-to-beat variations, its beats stacked in the phase domain
% Real ECG beats differ slightly from each other. `ecg_gen_stochastic` generates a single-channel
% synthetic ECG whose Gaussian kernel parameters (amplitudes, widths and centers) and heart rate vary
% randomly from beat to beat (here by 10%). The beats are then stacked in the phase domain
% (`ecg_phase_to_matrix`) to compute the mean, median and covariance of the beats.
%
% What to look for: the beats aligned at the R-peak spread around their mean, unlike the
% deterministic beat of the same kernels; the R- and T-wave amplitudes, the T-wave delay and the RR
% interval change from beat to beat; the spread grows with the deviation fraction; the covariance
% matrix of the phase bins shows where the beat-to-beat variations are concentrated (around the QRS
% complex and the T-wave).

clear
close all
clc

%% Parameters
% 20 s at 500 Hz, 75 bpm, 11 Gaussian kernels; the random-walk noise is negligible (SNR 500 dB).
N = 10000; % number of samples
fs = 500; % sampling rate
snr = 500; % signal to noise ratio (dB)
HR = 75; % heart rate in BPM
F = HR/60; % heart rate in Hz
teta0 = -pi/3; % initial phase of the ECG
n_bins = 250;
amp_deviations = 0.1; % beat-wise amplitude deviations (fraction)
center_deviations = 0.1; % beat-wise wave center deviations (fraction)
width_deviations = 0.1; % beat-wise wave width deviations (fraction)
F_deviations = 0.1; % beat-wise heart rate deviations (fraction)
tetai  = [-1.09  -0.83   -0.19     -.07  0 .06        0.22    1.2 1.42 1.68 2.9];
alphai = [0.03   .08    -0.13    .85 1.11 .75     0.06   0.1  0.17 0.39 .03];
bi     = [0.0906    0.1057    0.0453    0.0378    0.0332    0.0302    0.0378    0.6040 0.3020  0.1812 .5];

%% Synthetic ECG and its phase
noise = cumsum(randn(1, N), 2);
[ECG, teta] = ecg_gen_stochastic(N, fs, F, F_deviations, alphai, amp_deviations, bi, width_deviations, tetai, center_deviations, teta0);
s = ECG + (sqrt(sum(ECG.^2, 2))./sqrt(sum(noise.^2, 2))/sqrt(10^(snr/10))*ones(1, size(ECG, 2))).*noise;

[peaks, peak_indexes] = peak_det_local_search(s, F/fs);
phase = phase_calculator(peaks);
pphase = phase_shifter(phase, pi/n_bins); % compensate half a bin shift
[M, end_of_beat_indexes] = ecg_phase_to_matrix(pphase, n_bins); % the (phase x time) matrix

%% Beats in the phase domain
% the beats in the phase domain
x_stacked = zeros(length(end_of_beat_indexes), n_bins);
for ll = 1 : length(end_of_beat_indexes)
    if ll > 1
        beat_start = end_of_beat_indexes(ll-1) + 1;
    else
        beat_start = 1;
    end
    beat_end = end_of_beat_indexes(ll);
    x_stacked(ll, :) = ECG(beat_start : beat_end) * (diag(max(1, sum(M(:, beat_start : beat_end), 2))) \ M(:, beat_start : beat_end))';
end
ECG_mean = mean(x_stacked, 1);
ECG_median = median(x_stacked, 1);
K_x_ph = cov(x_stacked);

%% Results
% The kernel amplitudes (about 1 for the R-wave) are taken in mV. The RR intervals are measured
% between the detected R-peaks.
t = (0 : N - 1) / fs;
rr = diff(peak_indexes);
fprintf('RR intervals = %.1f +- %.1f samples (%.0f +- %.0f ms)\n', mean(rr), std(rr), ...
    1000 * mean(rr) / fs, 1000 * std(rr) / fs);

% **Figure 1.** Four seconds of the synthetic ECG with the detected R-peaks.
win = t >= 4 & t < 8;
pw = peak_indexes(win(peak_indexes));
figure('Position', [50 50 1400 400]);
plot(t(win), s(win));
hold on
plot(t(pw), s(pw), 'o', 'Color', [0.84 0.15 0.16], 'MarkerSize', 12);
xlabel('Time (s)');
ylabel('Amplitude (mV)');
title('Synthetic ECG with beat-to-beat variations');
legend('ECG', 'R-peaks', 'Location', 'northeastoutside');
grid on

%% What "stochastic" means: the beats aligned at the R-peak
% Fifteen beats are cut from 300 ms before to 500 ms after their R-peak and overlaid with their mean
% and a ±1 standard deviation (SD) band. The deterministic beat (zero deviations) is the sum of the
% nominal Gaussian kernels at the nominal heart rate, x(t) = sum_i alpha_i exp(-(2 pi F t - theta_i)^2
% / (2 b_i^2)).
pre = round(0.3 * fs); post = round(0.5 * fs);
tb = (-pre : post - 1) / fs;
beats = aligned_beats(ECG, peak_indexes, pre, post, 15);
beat_det = zeros(size(tb));
for i = 1 : length(alphai)
    beat_det = beat_det + alphai(i) * exp(-(2 * pi * F * tb - tetai(i)).^2 / (2 * bi(i)^2));
end

% **Figure 2.** Fifteen beats aligned at the R-peak with their mean and ±1 SD band (left), and the
% deterministic beat of the same kernels without deviations (right, same scale).
CB = [0 0.45 0.74];
figure('Position', [50 50 1400 500]);
ax = gobjects(1, 2);
ax(1) = subplot(1, 2, 1);
hold on
plot(tb, beats', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.6, 'HandleVisibility', 'off');
m = mean(beats, 1); sd = std(beats, 0, 1);
fill([tb, fliplr(tb)], [m - sd, fliplr(m + sd)], CB, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
plot(tb, m, 'Color', CB, 'LineWidth', 2);
title(sprintf('%d beats with 10%% deviations', size(beats, 1)));
legend('mean \pm 1 SD', 'mean', 'Location', 'northeastoutside');
ylabel('Amplitude (mV)');
ax(2) = subplot(1, 2, 2);
plot(tb, beat_det, 'k', 'LineWidth', 2);
title('Deterministic beat (zero deviations)');
for k = 1 : 2
    xlabel(ax(k), 'Time from the R-peak (s)');
    grid(ax(k), 'on');
end
linkaxes(ax, 'y');

%% Beat-to-beat features
% `ecg_gen_stochastic` does not return its per-beat parameters, so the example measures their
% effect on every beat: the R-peak amplitude, the T-wave peak (the maximum between 150 and 450 ms
% after the R-peak) and its delay, and the RR interval.
okb = peak_indexes(peak_indexes + round(0.45 * fs) - 1 < N);
r_amp = ECG(okb);
t_amp = zeros(size(okb)); t_del = zeros(size(okb));
for k = 1 : length(okb)
    seg = ECG(okb(k) + round(0.15 * fs) : okb(k) + round(0.45 * fs) - 1);
    [t_amp(k), i] = max(seg);
    t_del(k) = 1000 * (i - 1 + round(0.15 * fs)) / fs;
end
fprintf('R-peak %.2f +- %.2f mV; T-wave peak %.3f +- %.3f mV at %.0f +- %.0f ms after the R-peak\n', ...
    mean(r_amp), std(r_amp), mean(t_amp), std(t_amp), mean(t_del), std(t_del));

% **Figure 3.** The R-peak amplitude, the T-wave peak amplitude and delay, and the RR interval of
% every beat.
bn = 1 : length(okb);
figure('Position', [50 50 1400 1000]);
ax = gobjects(1, 4);
ax(1) = subplot(4, 1, 1); stem(bn, r_amp, 'filled'); ylabel('R-peak (mV)');
title('Beat-to-beat features of the synthetic ECG');
ax(2) = subplot(4, 1, 2); stem(bn, t_amp, 'filled', 'Color', [0.85 0.33 0.10]); ylabel('T-wave peak (mV)');
ax(3) = subplot(4, 1, 3); stem(bn, t_del, 'filled', 'Color', [0.47 0.67 0.19]); ylabel('T-wave delay (ms)');
ax(4) = subplot(4, 1, 4); stem(2 : length(rr) + 1, 1000 * rr / fs, 'filled', 'Color', [0.84 0.15 0.16]);
ylabel('RR interval (ms)'); xlabel('Beat number');
for k = 1 : 4, grid(ax(k), 'on'); end
linkaxes(ax, 'x');

%% The effect of the deviation fraction
% The same model with 2%, 10% and 20% deviations of all the parameters (10 s each, uniform draws
% after `rng(10)`): the SD band widens with the deviation fraction.
devs = [0.02, 0.1, 0.2];
rng(10);
bands = cell(1, 3);
for k = 1 : 3
    d = devs(k);
    x_d = ecg_gen_stochastic(round(N / 2), fs, F, d, alphai, d, bi, d, tetai, d, teta0);
    [~, pk_d] = peak_det_local_search(x_d, F / fs);
    bands{k} = aligned_beats(x_d, pk_d, pre, post, inf);
    fprintf('deviations %.0f%%: %d beats, mean SD over the beat %.0f uV\n', 100 * d, size(bands{k}, 1), ...
        1000 * mean(std(bands{k}, 0, 1)));
end

% **Figure 4.** Mean beat and ±1 SD band for the three deviation fractions (same scale).
figure('Position', [50 50 1400 450]);
ax = gobjects(1, 3);
for k = 1 : 3
    ax(k) = subplot(1, 3, k);
    hold on
    m = mean(bands{k}, 1); sd = std(bands{k}, 0, 1);
    fill([tb, fliplr(tb)], [m - sd, fliplr(m + sd)], CB, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    plot(tb, m, 'Color', CB, 'LineWidth', 2);
    title(sprintf('%.0f%% deviations (%d beats)', 100 * devs(k), size(bands{k}, 1)));
    xlabel('Time from the R-peak (s)');
    grid on
end
ylabel(ax(1), 'Amplitude (mV)');
linkaxes(ax, 'y');

%% The beats in the phase domain
% **Figure 5.** All the beats stacked in the phase domain with their mean and median (left), and the
% covariance matrix of the phase bins (right, mV²): the beat-to-beat variations are concentrated
% around the QRS complex and the T-wave.
figure('Position', [50 50 1400 550]);
subplot(1, 2, 1);
hold on
plot(x_stacked', 'color', [.7 .7 .7], 'linewidth', .5);
h1 = plot(ECG_mean, 'b', 'linewidth', 2);
h2 = plot(ECG_median, 'r--', 'linewidth', 2);
grid on
legend([h1, h2], 'mean', 'median', 'Location', 'northeastoutside');
xlabel('Phase bin');
ylabel('Amplitude (mV)');
title('Stacked beats in the phase domain');
subplot(1, 2, 2);
imagesc(K_x_ph); axis xy; axis square
cb = colorbar; cb.Label.String = 'Covariance (mV^2)';
xlabel('Phase bin'); ylabel('Phase bin');
title('Covariance of the beats in the phase domain');

function beats = aligned_beats(x, peaks, pre, post, n_max)
% Beats of x cut from pre samples before to post samples after the R-peaks (beats x samples).
keep = peaks(peaks - pre >= 1 & peaks + post - 1 <= length(x));
keep = keep(1 : min(n_max, length(keep)));
beats = zeros(length(keep), pre + post);
for k = 1 : length(keep)
    beats(k, :) = x(keep(k) - pre : keep(k) + post - 1);
end
end
