% example_fetal_inst_correlation - Instantaneous correlation of a maternal-fetal
%   abdominal channel: the maternal and fetal beat periods, beat by beat.
%
% Revision History:
%   2008: First release (testFetalInstCorrelation)
%   2026: Renamed (snake_case). Python twin:
%       python/examples/fetal-ecg/example_fetal_inst_correlation.py
%   2026: Rewritten as a tutorial; maternal and fetal R-peaks from
%       peak_det_likelihood for comparison; RR intervals read from the map.
%   2026: Renamed from test_fetal_inst_correlation (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Instantaneous correlation of a maternal-fetal abdominal channel: the maternal and fetal beat periods, beat by beat.
% **What it is.** The ordinary autocorrelation of a signal averages $x(n)\,x(n + \tau)$ over all
% times $n$, so it gives one value per lag $\tau$. The instantaneous (local) autocorrelation keeps
% the time: `instantaneous_correlation` returns, for every sample $n$ and lag $\tau$,
%
% $$r(n, \tau) = x(n - \tau/2)\, x(n + \tau/2),$$
%
% the product of two samples one lag apart and centered on $n$ (the half-lag $\tau/2$ is rounded to
% an integer, so the effective lag is even). It is the kernel of the Wigner-Ville distribution. A
% single product is noisy, so $r$ is smoothed over time by a moving average of $T$ samples and
% normalized, at each time, by its largest local RMS value over the lags, which gives $R(n, \tau)$,
% between about -1 and 1.
%
% **Why it is useful for the fetal ECG.** In a quasi-periodic signal, $r(n, \tau)$ is large when the
% two samples are R-peaks one beat apart, i.e. at the lag $\tau$ equal to the local RR interval and
% at the time $n$ midway between the two beats. An abdominal channel mixes a strong maternal ECG and
% a weak fetal ECG of different periods, so the map of $R$ versus time and lag shows two families of
% spots: the maternal ones at the maternal RR interval and the fetal ones at the fetal RR interval.
% The beat-to-beat periods of both hearts can thus be read off one channel, and their changes over
% time tracked; the fetal spots are weaker and mixed with products of the maternal R-peaks, so the
% fetal reading is the less reliable one.
%
% **What to take away.** The spots of the map sit at (midpoint between two beats, RR interval) for
% both hearts, as the R-peaks detected for comparison show, and the lag of each spot gives the RR
% interval of that beat pair within a few ms; the maternal spots are strong and the fetal ones weaker,
% and the smoothing window $T$ trades noise against time resolution.

clear
close all
clc

%% Data and R-peaks
% The DaISy recording (250 Hz; the amplitude units are not documented), baseline removed (zero-phase
% lowpass at 0.7 Hz subtracted) and normalized to unit variance; abdominal channel 1 is analyzed. For
% comparison only, the R-peaks are detected with `peak_det_likelihood` (`filter_type` 'WAVELET', the
% QRS-band wavelet details; `PEAK_SIGN` 'AUTO', the polarity taken from the data): the maternal ones
% on the thoracic channel 8, where the maternal ECG dominates, and the fetal ones on the fetal
% independent component of the recording (component 8 of `jade_r`, as in
% example_fecg_additional_phase_channel), with `min_peak_distance` 0.15 s (fetal RR intervals stay above
% 0.3 s, so two fetal beats cannot fall in one window; the default, 0.2 s, is set for adult rates).
%
% **Figure: 4 s of abdominal channel 1 with the maternal and fetal R-peaks.** The large beats are
% maternal and the small ones between them fetal; the two hearts beat at different, unrelated rates.
rec = load('fetal_ecg_0001.mat');
data = rec.data;
fs = rec.fs;
N = size(data, 2);
dat = data - lp_filter_zero_phase(data, 0.7/fs);
dat = dat ./ std(dat, [], 2);
x = dat(1, :);
t = (0 : N-1)/fs;
mref = data(8, :) - lp_filter_zero_phase(data(8, :), 0.7/fs);
[~, ~, mpeaks] = peak_det_likelihood(mref, fs, struct('filter_type', 'WAVELET', 'PEAK_SIGN', 'AUTO'));
fic = jade_r(data) * data;
fic = fic(8, :);
[~, ~, fpeaks] = peak_det_likelihood(fic, fs, struct('filter_type', 'WAVELET', 'min_peak_distance', 0.15, ...
    'PEAK_SIGN', 'AUTO'));
mpeaks = mpeaks(:)';
fpeaks = fpeaks(:)';
fprintf('Maternal R-peaks: %d, median RR %.0f ms; fetal R-peaks: %d, median RR %.0f ms\n', length(mpeaks), ...
    1000*median(diff(mpeaks))/fs, length(fpeaks), 1000*median(diff(fpeaks))/fs);
red = [0.84 0.15 0.16];
blue = [0.12 0.47 0.71];
z = t <= 4;
figure('Position', [50 50 1400 400])
plot(t(z), x(z), 'k', 'LineWidth', 0.8)
hold on
mz = mpeaks(t(mpeaks) <= 4);
fz = fpeaks(t(fpeaks) <= 4);
plot(t(mz), x(mz), 'v', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 9)
plot(t(fz), 1.1*max(x(z))*ones(size(fz)), '|', 'Color', blue, 'MarkerSize', 14, 'LineWidth', 2)
xlabel('time (s)')
ylabel('amplitude (unit variance)')
title('Abdominal channel 1: maternal and fetal beats')
legend('abdominal channel 1', 'maternal R-peaks', 'fetal R-peaks', 'Location', 'eastoutside')
grid on

%% Instantaneous correlation
% Lags of 100 to 220 samples (0.4 to 0.88 s), which cover the fetal RR interval (about 0.45 s) and
% the maternal one (about 0.74 s); the smoothing window is $T$ = 20 samples (80 ms, about the length
% of a QRS complex). The causal moving average delays $R$ by $(T - 1)/2$ samples (38 ms), which the
% figures below take into account.
tau = 100 : 220;
T = 20;
r = instantaneous_correlation(x, tau);
R = smooth_normalize(r, T);
delay = (T - 1)/2/fs; % s
[tm, rr_m] = midpoints(mpeaks, fs);
[tf, rr_f] = midpoints(fpeaks, fs);
fprintf('R at the maternal spots: median %.2f; at the fetal spots: median %.2f; median |R| over the whole map %.2f\n', ...
    median(value_at(R, tm + delay, rr_m, tau, fs)), median(value_at(R, tf + delay, rr_f, tau, fs)), ...
    median(abs(R(:)), 'omitnan'));

%% The time-lag maps
% **Figure: the raw instantaneous correlation $r$ (top) and the smoothed and normalized $R$
% (bottom), versus time and lag, with the expected spot of each pair of consecutive beats (circles:
% maternal; crosses: fetal).** The maternal spots dominate both maps; after smoothing and
% normalization the weaker fetal spots, near 0.45 s, line up with the fetal beat pairs.
cmap = interp1([0; 0.5; 1], [0.02 0.19 0.38; 0.97 0.97 0.97; 0.40 0.00 0.12], linspace(0, 1, 256)');
maps = {r, R};
names = {'raw instantaneous correlation r (unit variance squared)', 'smoothed and normalized R (unitless)'};
labels = {'r', 'R'};
shifts = [0, delay];
lims = [10, 1];
figure('Position', [50 50 1400 800])
for k = 1 : 2
    subplot(2, 1, k)
    imagesc(t, tau/fs, maps{k}', 'AlphaData', ~isnan(maps{k}'))
    axis xy
    colormap(cmap)
    caxis([-lims(k) lims(k)])
    cb = colorbar;
    cb.Label.String = labels{k};
    hold on
    plot(tm + shifts(k), rr_m, 'ko', 'MarkerSize', 12, 'LineWidth', 2)
    plot(tf + shifts(k), rr_f, 'kx', 'MarkerSize', 9, 'LineWidth', 2)
    ylabel('lag (s)')
    title(names{k})
    if k == 1
        legend('maternal beat pairs', 'fetal beat pairs', 'Location', 'northeastoutside')
    end
end
xlabel('time (s)')

%% The correlation in the two lag bands, under the signal
% The maternal band of lags is 0.6 to 0.88 s and the fetal band 0.4 to 0.5 s (around the two median
% RR intervals, without overlap). At each time, the largest $R$ in a band is the strength of the
% best beat-pair match of that heart, and its lag is the local RR interval.
%
% **Figure: abdominal channel 1 (top) and the largest $R$ in the maternal and fetal lag bands
% (bottom), on a shared time axis.** The maternal curve peaks midway between consecutive maternal
% beats (dashed lines, shifted by the smoothing delay): each peak is the signature of one maternal
% beat pair. The fetal curve also rises midway between consecutive fetal beats (dotted lines), but it
% has other peaks too, where a maternal R-peak multiplies the signal one fetal lag away; this is why
% the fetal periods are read at the expected times of the fetal beat pairs in the next figure.
bands = [0.6 0.88; 0.4 0.5]; % lags (s): maternal; fetal
sel = {tau/fs >= bands(1, 1) & tau/fs <= bands(1, 2), tau/fs >= bands(2, 1) & tau/fs <= bands(2, 2)};
who = {'maternal', 'fetal'};
mids = {tm, tf};
rrs = {rr_m, rr_f};
colors = {red, blue};
styles = {'--', ':'};
figure('Position', [50 50 1400 800])
ax = subplot(3, 1, 1);
plot(t, x, 'k', 'LineWidth', 0.8)
hold on
plot(t(mpeaks), x(mpeaks), 'v', 'Color', red, 'MarkerFaceColor', red)
plot(t(fpeaks), 1.1*max(x)*ones(size(fpeaks)), '|', 'Color', blue, 'MarkerSize', 12, 'LineWidth', 2)
ylabel('amplitude (unit variance)')
title('Abdominal channel 1')
legend('abdominal channel 1', 'maternal R-peaks', 'fetal R-peaks', 'Location', 'eastoutside')
grid on
for k = 1 : 2
    ax(k + 1) = subplot(3, 1, k + 1);
    hl = plot(t, max(R(:, sel{k}), [], 2), 'Color', colors{k});
    hold on
    for m = mids{k}
        xline(m + delay, styles{k}, 'Color', 'k', 'LineWidth', 0.8, 'HandleVisibility', 'off');
    end
    ylabel('R (unitless)')
    title(sprintf('Largest R in the %s lag band; lines: midpoints of the %s beat pairs', who{k}, who{k}))
    legend(hl, sprintf('largest R, lags %g to %g s', bands(k, 1), bands(k, 2)), 'Location', 'eastoutside')
    grid on
end
linkaxes(ax, 'x')
xlabel('time (s)')

%% The RR intervals read from the map
% At the expected time of each beat-pair spot (the midpoint of the two R-peaks plus the smoothing
% delay), the lag of the largest $R$ in the band estimates the RR interval of that pair: the time
% comes from the R-peaks, the lag from the map alone (the effective lags are even, so the lag
% resolution is 2 samples, 8 ms).
%
% **Figure: the RR intervals read from the map against those of the detected R-peaks, for both
% hearts.** The two agree beat by beat (median difference printed below), so the map tracks both
% heart rates; the few fetal outliers (up to about 50 ms) are beat pairs whose fetal spot is weak or
% close to a maternal R-peak.
figure('Position', [50 50 1400 450])
hold on
for k = 1 : 2
    n = floor((mids{k} + delay)*fs + 0.5);
    ts = tau(sel{k});
    [~, im] = max(R(n + 1, sel{k}), [], 2);
    est = ts(im)/fs;
    fprintf('%s: median |RR from the map - RR from the R-peaks| = %.0f ms over %d beat pairs\n', who{k}, ...
        1000*median(abs(est - rrs{k})), length(rrs{k}));
    plot(mids{k}, 1000*rrs{k}, 'o-', 'Color', colors{k}, 'DisplayName', [who{k} ', from the R-peaks'])
    plot(mids{k}, 1000*est, 'x', 'Color', colors{k}, 'MarkerSize', 9, 'LineWidth', 2, ...
        'DisplayName', [who{k} ', from the map'])
end
xlabel('time of the beat pair (s)')
ylabel('RR interval (ms)')
title('RR intervals read from the instantaneous correlation map')
legend('Location', 'eastoutside')
grid on

%% The effect of the smoothing window
% **Figure: $R$ at the fetal lag for $T$ = 10, 20 and 40 samples (40, 80 and 160 ms), 2 to 5 s.** A
% short window keeps the fetal rises sharp but noisy; a long one smooths the noise but widens the
% rises and adds delay (the dotted midpoints are not shifted, so the delay of each window, $(T - 1)/2$
% samples, shows). The window must stay well below the fetal RR interval (0.45 s) so that the
% rises of consecutive fetal beat pairs remain separate.
z = t >= 2 & t <= 5;
[~, if_] = min(abs(tau - median(diff(fpeaks)))); % the lag nearest to the median fetal RR interval
figure('Position', [50 50 1400 450])
hold on
Ts = [10, 20, 40];
tcolors = [0.17 0.63 0.17; 0.12 0.47 0.71; 0.58 0.40 0.74];
for k = 1 : 3
    Rk = smooth_normalize(r, Ts(k));
    plot(t(z), Rk(z, if_), 'Color', tcolors(k, :), 'DisplayName', sprintf('T = %d samples (%.0f ms)', Ts(k), ...
        1000*Ts(k)/fs))
end
for m = tf(tf >= 2 & tf <= 5)
    xline(m, ':', 'Color', 'k', 'LineWidth', 0.8, 'HandleVisibility', 'off');
end
xlabel('time (s)')
ylabel('R at the fetal lag (unitless)')
title('Smoothing window and time resolution (dotted lines: midpoints of the fetal beat pairs)')
legend('Location', 'eastoutside')
grid on

%% Helpers
% `smooth_normalize` is the smoothing and normalization of $r$ described above; `midpoints` gives,
% for each pair of consecutive R-peaks, the midpoint (s) and the RR interval (s) where the spot of
% that beat pair is expected.
function R = smooth_normalize(r, T)
% Moving average of r over T samples (causal), normalized at each time by the largest local RMS over the lags.
R = filter(ones(1, T), T, r, [], 1);
E = sqrt(filter(ones(1, T), T, r.^2, [], 1));
R = R ./ max(E, [], 2); % the first samples are zero (zero padding): 0/0
end

function [tc, rr] = midpoints(peaks, fs)
% Midpoints (s) and RR intervals (s) of consecutive R-peaks (sample indexes, from 1).
p = peaks - 1; % time origin at the first sample
tc = (p(1:end-1) + p(2:end))/2/fs;
rr = diff(p)/fs;
end

function v = value_at(M, tc, lag, tau, fs)
% M at the samples nearest to the times tc (s) and lags lag (s).
n = floor(tc*fs + 0.5);
i = zeros(size(lag));
for k = 1 : length(lag)
    [~, i(k)] = min(abs(tau - lag(k)*fs));
end
v = M(sub2ind(size(M), n + 1, i));
end
