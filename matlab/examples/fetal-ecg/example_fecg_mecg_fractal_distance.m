% example_fecg_mecg_fractal_distance - Lag-distance (AMDF-like) periodicity
%   analysis of maternal and fetal ECG: where the beat intervals show.
%
% Revision History:
%   2006: First release (testFECGMECGFractalDistance)
%   2026: Renamed (snake_case); the legacy curve is shown next to the
%       average magnitude difference function (AMDF) of a thoracic channel,
%       the abdominal mixture and the maternal-cancelled residual, with the
%       maternal and fetal R-peaks of peak_det_likelihood. Python twin:
%       python/examples/fetal-ecg/example_fecg_mecg_fractal_distance.py
%   2026: Renamed from test_fecg_mecg_fractal_distance (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2006-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Lag-distance (AMDF-like) periodicity analysis of maternal and fetal ECG: where the beat intervals show
% **What is measured.** A quasi-periodic signal resembles itself one period later. The average
% magnitude difference function (AMDF), $D(\delta) = \mathrm{mean}_n\,|x(n) - x(n+\delta)|$, measures
% how far the signal is from its copy shifted by $\delta$ samples: it dips at the period and at its
% multiples. The AMDF is a classic period detector (pitch detection in speech); unlike the
% autocorrelation, whose peaks mark the same lags, it needs no multiplication and is less dominated by
% the largest waves, but both are lag-domain views of the same periodicity.
%
% **The legacy curve.** The legacy script (2006, titled "test fetal ECG fractal dimension
% calculation"; it estimates no fractal dimension) computes a variant,
% $C(\delta) = \mathrm{mean}\,|x(m) - x(n)|$ over all pairs of samples with $n - m = \delta, 2\delta,
% 3\delta, \ldots$ (every positive multiple of the lag). Averaging over all multiples blurs the curve:
% on the DaISy abdominal channel 3 it only moves between about 8.8 and 10.1, with shallow dips.
% $C(\delta)$ is kept here next to the AMDF, which uses the single lag $\delta$.
%
% **The test.** A maternal-fetal abdominal mixture holds two periods: the maternal beat interval
% (about 0.74 s here) and the fetal one (about 0.45 s). The maternal ECG is much larger, so it
% dominates the lag curves; once it is cancelled, the fetal period should appear. The example
% computes the maternal and fetal R-peaks with OSET's detectors and draws their median RR intervals
% (and multiples) on the curves of three signals: (a) a thoracic channel (maternal only), (b) the
% abdominal mixture, and (c) the abdominal channel after maternal ECG cancellation.
%
% What to look for: in (a) and (b), the deep dip at the maternal RR and nothing at the fetal RR; in
% (c), the maternal dip almost disappears and dips at the fetal RR and its multiples emerge. The
% DaISy description does not state the amplitude units (a.u.).

clear;
close all;
clc;

%% Data and R-peaks
% The DaISy recording (8 channels, 250 Hz, 10 s): channels 1-5 are abdominal and 6-8 thoracic.
%
% - Maternal R-peaks: `peak_det_likelihood` on the thoracic channel 8 (maternal ECG only), after
%   baseline wander removal (zero-phase lowpass at 0.7 Hz subtracted); `filter_type` 'WAVELET' (the
%   QRS-band wavelet details, the detector's filter for raw ECG) and `PEAK_SIGN` 'AUTO' (the R-peak
%   polarity is taken from the data).
% - Maternal ECG cancellation: the robust average maternal beat of abdominal channel 3 (a window of
%   0.6 s centred on the R-peaks, shorter than the maternal RR intervals) is subtracted at every
%   maternal R-peak (`event_stacker`, `robust_weighted_average`, `event_canceller`).
% - Fetal R-peaks: `peak_det_likelihood` on the fetal independent component of the recording (JADE
%   component 8, as in example_fecg_additional_phase_channel), where the fetal beats are clear;
%   `min_peak_distance` 0.15 s (fetal RR intervals stay above 0.3 s, so two fetal beats cannot fall
%   in one window; the default, 0.2 s, is set for adult heart rates).
rec = load('fetal_ecg_0001.mat');
fs = rec.fs;
t = (0 : size(rec.data, 2) - 1) / fs;
data = rec.data(3, :); % abdominal channel 3 (the legacy signal)
thor = rec.data(8, :) - lp_filter_zero_phase(rec.data(8, :), 0.7 / fs);
[~, ~, mpeaks] = peak_det_likelihood(thor, fs, struct('filter_type', 'WAVELET', 'PEAK_SIGN', 'AUTO'));
abd = data - lp_filter_zero_phase(data, 0.7 / fs);
stacked = event_stacker(abd, mpeaks, 2 * round(0.3 * fs) + 1);
residual = event_canceller(abd, robust_weighted_average(stacked), mpeaks);
ics = jade_r(rec.data) * rec.data;
fic = ics(8, :); % fetal independent component
[~, ~, fpeaks] = peak_det_likelihood(fic, fs, struct('filter_type', 'WAVELET', 'PEAK_SIGN', 'AUTO', ...
    'min_peak_distance', 0.15));
rr_m = median(diff(mpeaks)) / fs;
rr_f = median(diff(fpeaks)) / fs;
fprintf('Maternal: %d R-peaks, median RR %.0f ms; fetal: %d R-peaks, median RR %.0f ms\n', ...
    length(mpeaks), 1000 * rr_m, length(fpeaks), 1000 * rr_f);

%% The three signals
% **Figure: the three signals, 0 to 4 s, with the maternal (red) and fetal (green) R-peaks.** The
% thoracic channel has only maternal beats; in the abdominal mixture the fetal beats are small
% deflections between the large maternal ones; after cancellation the fetal beats dominate.
signals = {thor, data, residual};
names = {'(a) thoracic channel 8', '(b) abdominal channel 3', '(c) channel 3, maternal ECG cancelled'};
red = [0.84 0.15 0.16]; green = [0.17 0.63 0.17];
z = t <= 4;
m = mpeaks(t(mpeaks) <= 4); f = fpeaks(t(fpeaks) <= 4);
figure('Position', [100 100 1400 800]);
for k = 1 : 3
    subplot(3, 1, k); hold on;
    x = signals{k};
    plot(t(z), x(z), 'k', 'LineWidth', 0.8, 'HandleVisibility', 'off');
    plot(t(m), x(m), 'v', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 8);
    plot(t(f), x(f), '^', 'Color', green, 'MarkerFaceColor', green, 'MarkerSize', 7);
    title(names{k}); ylabel('amplitude (a.u.)'); grid on; box on;
    if k == 1, legend('maternal R-peaks', 'fetal R-peaks', 'Location', 'northeastoutside'); end
end
xlabel('time (s)');

%% The legacy curve and the AMDF
% Lags of 1 to 400 samples (4 ms to 1.6 s). $C(\delta)$ is the legacy direct double sum (slow);
% $D(\delta)$ is the AMDF.
max_lag = 400; % samples: 1.6 s, two maternal beat intervals
N = length(data);
C = zeros(1, max_lag);
for delta = 1 : max_lag
    cntr = 0;
    s = 0;
    for mm = 1 : N - delta
        n = mm + delta : delta : N;
        s = s + sum(abs(data(mm) - data(n)));
        cntr = cntr + length(n);
    end
    C(delta) = s / cntr;
end
lags = (1 : max_lag) / fs; % s
D = cell(1, 3);
for k = 1 : 3
    D{k} = amdf(signals{k}, max_lag);
end
[~, cmin] = min(C);
fprintf('Legacy C: from %.1f to %.1f a.u., deepest minimum at lag %d samples (%.2f s)\n', ...
    min(C), max(C), cmin, cmin / fs);

%% Legacy curve against the AMDF
% **Figure: the legacy curve $C$ (top) and the AMDF $D$ (bottom) of the abdominal channel 3.** Both
% dip at the maternal RR and its double, but $C$, averaged over all the multiples of each lag,
% changes by little more than 10% of its level, while the single-lag AMDF dips to about 70% of its
% mean at the maternal RR: the AMDF is the clearer curve.
figure('Position', [100 100 1400 700]);
subplot(2, 1, 1); hold on;
plot(lags, C, 'k', 'HandleVisibility', 'off');
rr_lines(lags, rr_m, rr_f);
ylabel('C (a.u.)'); title('Legacy curve C: mean over all multiples of each lag (abdominal channel 3)');
legend('Location', 'northeastoutside'); grid on; box on;
subplot(2, 1, 2); hold on;
plot(lags, D{2}, 'k', 'HandleVisibility', 'off');
rr_lines(lags, rr_m, rr_f);
ylabel('D (a.u.)'); title('AMDF D: single lag (abdominal channel 3)'); xlabel('lag (s)');
legend('Location', 'northeastoutside'); grid on; box on;

%% The AMDF of the three signals
% Each AMDF is divided by its mean (a unitless curve; 1 means no resemblance), and its deepest dip
% is measured in two lag bands: 0.3 to 0.6 s (fetal heart rates of 100 to 200 beats per minute) and
% 0.6 to 1.0 s (maternal heart rates of 60 to 100 beats per minute).
%
% **Figure: the AMDF of the thoracic channel, the abdominal mixture and the cancelled residual.**
% The maternal dip dominates (a) and (b), where the fetal RR leaves no mark; in (c) the maternal dip
% almost vanishes and dips appear at the fetal RR and its multiples: the fetal period is in the
% mixture, hidden under the maternal ECG.
bands = {'fetal', [0.3 0.6]; 'maternal', [0.6 1.0]}; % s
for k = 1 : 3
    dn = D{k} / mean(D{k});
    txt = cell(1, 2);
    for b = 1 : 2
        idx = find(lags >= bands{b, 2}(1) & lags <= bands{b, 2}(2));
        [~, j] = min(dn(idx));
        j = idx(j);
        txt{b} = sprintf('%s band: lag %.3f s, depth %.2f', bands{b, 1}, lags(j), dn(j));
    end
    fprintf('%s: %s; %s\n', names{k}, txt{1}, txt{2});
end
figure('Position', [100 100 1400 900]);
for k = 1 : 3
    subplot(3, 1, k); hold on;
    plot(lags, D{k} / mean(D{k}), 'k', 'HandleVisibility', 'off');
    rr_lines(lags, rr_m, rr_f);
    title(names{k}); ylabel('D / mean(D)'); ylim([0.2 1.2]); grid on; box on;
    if k == 1, legend('Location', 'northeastoutside'); end
end
xlabel('lag (s)');

%% Things to try
% Another abdominal channel (1 to 5), a longer maximum lag, or the autocorrelation of the residual,
% whose peaks fall at the same lags as the AMDF dips.

function D = amdf(x, max_lag)
% Average magnitude difference function, lags 1 to max_lag (samples).
D = zeros(1, max_lag);
for d = 1 : max_lag
    D(d) = mean(abs(x(1 : end - d) - x(d + 1 : end)));
end
end

function rr_lines(lags, rr_m, rr_f)
% Vertical lines at the median maternal and fetal RR intervals and their multiples.
for k = 1 : floor(lags(end) / rr_m)
    h = xline(k * rr_m, '--', 'Color', [0.84 0.15 0.16], 'LineWidth', 1);
    if k == 1, h.DisplayName = 'maternal RR and multiples'; else, h.HandleVisibility = 'off'; end
end
for k = 1 : floor(lags(end) / rr_f)
    h = xline(k * rr_f, ':', 'Color', [0.17 0.63 0.17], 'LineWidth', 1.5);
    if k == 1, h.DisplayName = 'fetal RR and multiples'; else, h.HandleVisibility = 'off'; end
end
end
