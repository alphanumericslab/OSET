% example_signal_statistics - Sample statistics, sliding-window signal parameters, scaling, saturation and warping of an ECG.
%
%   A tour of small signal-analysis tools on one ECG lead: robust and
%   higher-order statistics (skew, mean_percentile), the sliding-window
%   amplitude and spectral moments (instantaneous_signal_params), amplitude
%   scaling and rounding (approximate_quantizer, mround, double_to_binary),
%   soft saturation (saturation_tanh), time warping (linear_warp) and the
%   self-similarity of a signal at given lags (masked_lag_correlation).
%
% Revision History:
%   2026: First release. Python twin: python/examples/generic/example_signal_statistics.py
%   2026: R peaks by peak_det_likelihood marked on the sliding-window
%       parameters (2.5 s), the kurtosis peaks explained; figures 14 in wide.
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Sample statistics, sliding-window signal parameters, scaling, saturation and warping of an ECG
% Simple summaries of a signal are often the first step of an analysis: its skewness tells whether the
% peaks stand out on one side of the baseline, a trimmed mean gives a level that ignores the
% extremes, and sliding-window parameters (amplitude, mean frequency, bandwidth, kurtosis) follow how
% the signal changes over time. The example also scales the signal to [-1, 1] before quantization,
% limits its large samples smoothly, warps one beat to another length and measures how similar the
% signal is to itself one beat later.
%
% What to look for: the negative skewness of this lead, whose QRS complexes point downwards; the mean
% frequency of the sliding window, which drops to about 10 Hz at every R peak (marked; the QRS energy
% lies at lower frequencies than the noise between the beats, around 30 Hz); the window kurtosis,
% whose largest values come from short noise spikes between the beats rather than from the QRS
% complexes; and the positive correlation at the beat period (none at half of it). Try other window
% lengths and lags.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data
% The first 5 s of the single-lead ECG ecg_0001 (fs = 1 kHz; amplitude units not documented, written
% "a.u." below). Its baseline wander, estimated by a zero-phase lowpass filter at 1 Hz, is removed
% first, so that the statistics describe the ECG waves rather than the drift.
rec = load('ecg_0001.mat');
fs = rec.fs;                         % Hz
duration = 5;                        % s: a few beats are enough for these summaries
x = rec.data(1, 1:round(duration*fs));
fc_baseline = 1;                     % Hz: below the ECG waves, above the drift
x = x - lp_filter_zero_phase(x, fc_baseline/fs);
t = (0:length(x)-1)/fs;              % s

%% Skewness and trimmed mean
% skew returns the skewness (third standardized moment), the mean and the standard deviation of each
% row. mean_percentile averages the samples between two percentiles of each column: here between the
% 5th and the 95th percentile, which discards the R peaks and the deepest troughs. The histogram of
% the samples (logarithmic count axis, so that the few samples of the tails are visible) shows the
% long left tail of the downward QRS complexes that makes the skewness negative.
[skw, m, sd] = skew(x);
fprintf('skew %.3f, mean %.4f a.u., std %.4f a.u.\n', skw, m, sd);
lower_pct = 5;  upper_pct = 95;      % percent: trim the 5% tails on each side
trimmed = mean_percentile(x(:), lower_pct, upper_pct);
fprintf('mean between the %gth and %gth percentiles: %.4f a.u.\n', lower_pct, upper_pct, trimmed);
figure('Units', 'inches', 'Position', [1 1 10 4.6]);
colororder(gcf, line_colors);
histogram(x, 100, 'FaceColor', 0.6*[1 1 1], 'EdgeColor', 'none'); hold on
xline(m, 'r-', 'LineWidth', 1.5); xline(median(x), 'g--', 'LineWidth', 1.5); xline(trimmed, 'b:', 'LineWidth', 2);
set(gca, 'YScale', 'log'); grid
xlabel('amplitude (a.u.)'); ylabel('number of samples');
legend('samples', 'mean', 'median', '5-95% trimmed mean', 'Location', 'northwest');
title(sprintf('Distribution of the ECG samples: the long left tail (QRS complexes) gives a skewness of %.2f', skw));

%% Sliding-window parameters
% instantaneous_signal_params slides a 101-sample (101 ms) Hamming window over the signal (centred
% windows: flag 1, non-causal) and returns, per sample, the RMS amplitude, the mean frequency and
% bandwidth of the window's spectrum, and the time-domain skewness and kurtosis. The threshold 0
% computes the spectral features for every window. The R peaks are detected by peak_det_likelihood
% (the consensus peaks), with a downward polarity (PEAK_SIGN 'NEG': the QRS complexes of this lead
% point down) and a candidate window of +-300 ms (min_peak_distance; the beats of this record are
% about 0.8 s apart), so that the T waves are not taken for beats.
%
% What to look for: the first 2.5 s, with the R peaks marked (dots on the ECG, dotted lines in every
% panel). The RMS envelope rises at every QRS complex; the mean frequency drops to about 10 Hz at
% every R peak (the printed values), against a median of about 30 Hz (it also dips on the slower P and
% T waves, and is zero over the first half window, 50 ms); the kurtosis stays near 3.5 on the QRS complexes, which fill a good part of the window,
% and its largest values (up to about 8 over the 5 s) are in windows between the beats that contain a
% few short noise spikes: kurtosis measures how much a few samples stand out of the rest of the window.
wlen = 101;                          % samples: about one QRS duration at 1 kHz
amp_threshold = 0;                   % a.u.: no window is skipped
[A, f0, bw, ~, ~, kurt] = instantaneous_signal_params(x, fs, wlen, hamming(wlen), amp_threshold, 1);
A = A(:).'; f0 = real(f0(:).'); bw = real(bw(:).'); kurt = kurt(:).';
peak_params = struct('PEAK_SIGN', 'NEG', 'min_peak_distance', 0.3); % s: downward QRS, beats about 0.8 s apart
[~, ~, r_idx] = peak_det_likelihood(x, fs, peak_params); % 1-based R peaks
[~, k_max] = max(kurt);
d_r = min(abs(r_idx - k_max))/fs;    % s: distance of the largest kurtosis to the nearest R peak
fprintf('%d R peaks; mean frequency at the R peaks: %s Hz, median over the record %.1f Hz; median bandwidth %.1f Hz\n', ...
    length(r_idx), mat2str(round(f0(r_idx), 1)), median(f0), median(bw));
fprintf('kurtosis at the R peaks: %s; largest kurtosis %.1f at %.2f s, %.2f s from the nearest R peak\n', ...
    mat2str(round(kurt(r_idx), 1)), kurt(k_max), (k_max - 1)/fs, d_r);
t_win = 2.5;                         % s: the window shown
figure('Units', 'inches', 'Position', [1 1 14 8.4]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
axs = gobjects(3, 1);
axs(1) = nexttile;
plot(t, x, 'Color', line_colors(1, :), 'LineWidth', 0.8); hold on;
plot(t, A, 'Color', line_colors(2, :), 'LineWidth', 1.5);
plot(t(r_idx), x(r_idx), 'o', 'Color', line_colors(4, :), 'MarkerFaceColor', line_colors(4, :));
ylabel('ECG (a.u.)');
title('ECG and its RMS envelope (101 ms Hamming window): the envelope rises at every QRS complex');
legend('ECG', 'RMS envelope', 'R peaks (peak\_det\_likelihood)', 'Location', 'northeastoutside', 'FontSize', 8);
axs(2) = nexttile;
plot(t, f0, 'Color', line_colors(1, :)); hold on;
plot(t, bw, 'Color', line_colors(3, :), 'LineWidth', 0.8);
ylabel('frequency (Hz)');
title('Spectral moments of each window: the mean frequency drops to about 10 Hz at every R peak');
legend('mean frequency', 'bandwidth', 'Location', 'northeastoutside', 'FontSize', 8);
axs(3) = nexttile;
plot(t, kurt, 'Color', line_colors(5, :)); hold on;
yline(3, '--', 'Color', 0.4*[1 1 1]);
ylabel('kurtosis'); xlabel('time (s)');
title('Kurtosis of each window: near 3.5 on the QRS complexes, peaks on short noise spikes between the beats');
legend('kurtosis', '3 (Gaussian)', 'Location', 'northeastoutside', 'FontSize', 8);
for k = 1:3
    for r_ = r_idx(:).'
        xline(axs(k), (r_ - 1)/fs, ':', 'Color', line_colors(4, :), 'HandleVisibility', 'off');
    end
    grid(axs(k), 'on');
end
linkaxes(axs, 'x'); xlim(axs(1), [0 t_win]);

%% Scaling, rounding and the bits of a number
% approximate_quantizer removes a bias (here the median) and divides by the largest absolute value,
% so that the result spans [-1, 1], ready for uniform quantization. mround rounds halves away from
% zero (as MATLAB's round, and unlike Python's round, which rounds halves to even): 50 ms at 250 Hz
% is 12.5 samples, rounded to 13. double_to_binary shows the IEEE 754 fields of a number.
[q, gain, bias] = approximate_quantizer(x, 'max', 'median');
fprintf('approximate_quantizer: gain %.4f a.u., bias %.4f a.u., range [%.2f, %.2f]\n', gain, bias, min(q), max(q));
fprintf('50 ms at 250 Hz: %d samples (mround)\n', mround(0.05*250));
[sgn, expo, mant] = double_to_binary(x(1), 'double');
fprintf('IEEE 754 fields of the first sample: sign %d, exponent %d, mantissa %.6f\n', sgn, expo, mant);

%% Soft saturation
% saturation_tanh maps each sample through alpha*tanh(x/alpha), with alpha twice the standard
% deviation of the signal: the small samples pass unchanged and the QRS troughs are compressed
% smoothly towards -alpha (dashed lines: +-alpha), never beyond it.
k_sigma = 2;                         % number of standard deviations of the saturation level
y_sat = saturation_tanh(x, k_sigma);
fprintf('saturation_tanh: largest |y| %.4f a.u. (alpha = %.4f a.u.)\n', max(abs(y_sat)), k_sigma*std(x));
alpha = k_sigma*std(x);              % a.u.: the saturation level
figure('Units', 'inches', 'Position', [1 1 14 4.4]);
colororder(gcf, line_colors);
plot(t, x, 'k', t, y_sat, 'LineWidth', 1); hold on
yline([-alpha, alpha], '--', 'Color', [0.5 0.5 0.5]);
xlim([0 2.5]); grid; legend('ECG', 'saturation\_tanh (2 SD)', '\pm alpha', 'Location', 'southeast');
xlabel('time (s)'); ylabel('ECG (a.u.)');
title('Soft saturation: the QRS troughs are compressed towards -alpha, the P and T waves pass unchanged');

%% Linear time warping
% linear_warp stretches or compresses a segment to a given number of samples by linear interpolation,
% keeping its first and last samples: one 800-sample segment (about one beat) is brought to 600
% samples. On a normalized time axis (0 at the first sample, 1 at the last) the two curves overlap:
% the shape is kept, only the number of samples changes.
beat = x(101:900);
L = 600;                             % samples: the target length
w = linear_warp(beat, L);
fprintf('linear_warp: %d -> %d samples, end points %.4f %.4f a.u.\n', length(beat), length(w), w(1), w(end));
figure('Units', 'inches', 'Position', [1 1 14 4.4]);
colororder(gcf, line_colors);
plot(linspace(0, 1, length(beat)), beat, 'LineWidth', 2); hold on
plot(linspace(0, 1, L), w, 'o', 'MarkerSize', 2);
grid; legend('segment (800 samples)', 'linear\_warp (600 samples)', 'Location', 'southeast');
xlabel('normalized time (0: first sample, 1: last sample)'); ylabel('ECG (a.u.)');
title('Linear time warping: the same waveform on 800 and on 600 samples');

%% Self-similarity at given lags
% masked_lag_correlation band-passes the signal (1-20 Hz) and correlates it with itself shifted by
% each lag, searching within 8% of the lag: a quasi-periodic ECG resembles itself one beat period
% later, not half a beat later. The beat period is estimated from the autocorrelation of the
% mean-removed signal (figure): its largest value beyond 300 ms, the shortest plausible beat period.
xc = x - mean(x);
r = xcorr(xc, round(1.5*fs), 'coeff');             % lags up to 1.5 s, longer than any beat period
r = r(round(1.5*fs)+1:end);
min_lag = round(0.3*fs);                            % samples: 300 ms, the shortest plausible beat period
[~, k] = max(r(min_lag+1:end));
period = min_lag + k - 1;                           % samples
lags = [period, period/2];                          % one beat and half a beat
band_hz = [1, 20];                                  % Hz: the band of the P, QRS and T waves
[c, best] = masked_lag_correlation(x, fs, lags, band_hz=band_hz);
fprintf('beat period %d samples (%.3f s)\n', period, period/fs);
fprintf('lag %7.1f samples: correlation %+.3f (found at %d)\n', [lags; c; best]);
figure('Units', 'inches', 'Position', [1 1 14 4.4]);
colororder(gcf, line_colors);
plot((0:length(r)-1)/fs, r); hold on
xline(period/fs, 'r--', 'one beat'); xline(period/(2*fs), 'g--', 'half a beat'); xline(min_lag/fs, ':', '300 ms');
grid; xlabel('lag (s)'); ylabel('autocorrelation');
title(sprintf('Autocorrelation of the ECG: its peak beyond 300 ms gives the beat period (%.3f s)', period/fs));
