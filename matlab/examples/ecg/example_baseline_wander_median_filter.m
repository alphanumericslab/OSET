% example_baseline_wander_median_filter - Baseline wander removal with sliding
%   median filters vs a DFT highpass (DaISy fetal ECG).
%
% Revision History:
%   2005: First release (testBaselineWanderRemovalMedianFilter)
%   2026: Renamed (snake_case). Fixed the DFT lowpass, which zeroed the
%       whole first channel instead of the DC bin (S(1,:) = 0). The medians
%       and the DFT highpass are local functions; two channels shown in s
%       with the baseline estimates, a zoom on a baseline rise, and a known
%       synthetic drift with the error of each estimate. Python twin:
%       python/examples/ecg/example_baseline_wander_median_filter.py
%   2026: Renamed from test_baseline_wander_median_filter (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2005
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Baseline wander removal with sliding median filters vs a DFT highpass (DaISy fetal ECG)
% Sliding median filters are robust baseline estimators: the median of a window longer than the QRS
% complex ignores the complex and follows the slower baseline. This legacy example compares, on the
% DaISy maternal-fetal recording (fs = 250 Hz):
%
% * a median over 200 samples (0.8 s), a median over 100 samples (0.4 s);
% * a median over 100 samples (0.4 s) followed by a median over 300 samples (1.2 s) of its output
%   (smoother);
% * a DFT-domain highpass filter (the DC bin and the bins below 0.4 Hz set to zero).
%
% The baseline estimate of each method is the ECG minus its corrected output. The DaISy record has
% little baseline wander, so a known synthetic drift is added to one channel at the end to measure
% the error of each estimate.
%
% What to look for: the median estimates ignore the QRS complexes and follow a fast baseline change
% that the DFT highpass smooths out; the cascade of two medians is the smoothest of the medians but
% cannot follow a drift faster than its 1.2 s window; the medians are zero at the first and last
% 0.2-0.4 s (no full window there); and the DFT highpass removes only the drift below 0.4 Hz.

clear
close all
clc

%% Data
% The DaISy cutaneous recording (sample record fetal_ecg_0001): 8 channels, 10 s at 250 Hz,
% channels 1-5 abdominal and 6-8 thoracic; the units of the record are not documented, so the
% amplitudes are in arbitrary units (a.u.). Two channels are shown: channel 4 (abdominal, maternal
% and fetal ECG) and channel 7 (thoracic, maternal ECG).
rec = load('fetal_ecg_0001.mat');
data = rec.data;
fs = rec.fs; % 2026: the sampling frequency of the record (the legacy example used 500 Hz)
[n_ch, datalen] = size(data);
t = (0 : datalen - 1)/fs;
shown = [4 7]; % channels 4 and 7

%% Sliding median filters and DFT highpass
% The window half-lengths are the legacy ones, in samples at 250 Hz: 100 (a 0.8 s window), 50 (0.4 s)
% and 150 (1.2 s, applied to the output of the 0.4 s median). The DFT highpass cut-off is 0.4 Hz
% (here the DC bin and the bins at 0.1 to 0.4 Hz, as the DFT resolution of 10 s is 0.1 Hz).
flen0 = 100; flen = 50; flen3 = 150; % window half-lengths (samples)
fc = 0.4; % DFT highpass cut-off (Hz)
[sdn, sdn2, sdn3, bl] = deal(zeros(size(data)));
for i = 1 : n_ch
    [xd, xd2, xd3] = median_baselines(data(i, :), flen0, flen, flen3);
    sdn(i, :) = data(i, :) - xd; sdn2(i, :) = data(i, :) - xd2; sdn3(i, :) = data(i, :) - xd3; bl(i, :) = xd3;
end
sdn5 = dft_highpass(data, fs, fc);

names = {'median 0.8 s', 'median 0.4 s', 'median 0.4 s then 1.2 s', 'DFT highpass 0.4 Hz'};
estimates = {data - sdn, data - sdn2, bl, data - sdn5};
cols = {'r', 'g', 'm', 'c'}; lws = [1.5 1.5 2 2];

%% The baseline estimates over the whole record
% Each channel with the four baseline estimates (not the corrected ECG): what each method would
% subtract.
%
% What to look for: on this record the baseline varies little (a fraction of the QRS amplitude);
% the medians are zero over the first and last 0.2 or 0.4 s, where their window does not fit; the
% single medians wiggle with the P and T waves, while the cascaded median and the DFT estimate are
% smooth.
figure('Position', [50 50 1400 700]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
for p = 1 : 2
    i = shown(p);
    nexttile;
    plot(t, data(i, :), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8); hold on;
    for m = 1 : 4
        plot(t, estimates{m}(i, :), cols{m}, 'LineWidth', lws(m));
    end
    grid on; xlim([t(1) t(end)]); ylabel('amplitude (a.u.)');
    if i <= 5, kind = 'abdominal'; else, kind = 'thoracic'; end
    title(sprintf('Channel %d (%s)', i, kind));
    if p == 1, legend(['ECG', names], 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off'); end
end
xlabel('time (s)');
title(tl, 'Baseline estimates of the four methods (DaISy record, 10 s)');

%% Zoom on three beats
% Channel 4 between 3 and 5.5 s, where the baseline rises by about 8 a.u. within half a second:
% (a) the ECG and the baseline estimates, with a narrower amplitude range so that the estimates are
% visible (the QRS complexes are clipped); (b) the corrected ECG (ECG minus the estimate) of the
% cascaded median and of the DFT highpass.
%
% What to look for: in (a) the three medians follow the rise near 4.3 s within a fraction of a
% second, the single medians with small steps and wiggles, while the DFT estimate (a sum of
% sinusoids below 0.4 Hz) rises slowly over about 1.5 s; in (b) the ECG corrected by the DFT
% highpass is therefore offset by a few a.u. after the rise (4.3 to 5 s), and that of the cascaded
% median is not.
i = 4;
zoom = t >= 3 & t <= 5.5;
figure('Position', [50 50 1400 700]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(t(zoom), data(i, zoom), 'Color', [0.6 0.6 0.6], 'LineWidth', 1); hold on;
for m = 1 : 4
    plot(t(zoom), estimates{m}(i, zoom), cols{m}, 'LineWidth', lws(m));
end
lohi = np_percentile(data(i, zoom), [5 95]); % numpy's percentile, as in the Python twin (base MATLAB)
ylim([lohi(1) - 0.5*diff(lohi), lohi(2) + 0.5*diff(lohi)]);
grid on; ylabel('amplitude (a.u.)');
title('(a) ECG (QRS complexes clipped) and the baseline estimates');
legend(['ECG', names], 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
ax2 = nexttile;
plot(t(zoom), sdn3(i, zoom), 'm', 'LineWidth', 1.2); hold on;
plot(t(zoom), sdn5(i, zoom), 'c', 'LineWidth', 1.2);
yline(0, 'k:');
grid on; xlabel('time (s)'); ylabel('amplitude (a.u.)');
title('(b) Corrected ECG');
legend('ECG minus median 0.4 s then 1.2 s', 'DFT highpass 0.4 Hz output', 'Location', 'northeast', 'Orientation', 'horizontal');
linkaxes([ax1 ax2], 'x');

% A median of a window longer than the QRS complex follows a baseline step as soon as more than half
% of its window is past the step; a lowpass (here the DFT highpass, a lowpass baseline estimate)
% spreads the step over its impulse response.
%
%% A known synthetic drift
% To measure the errors, a known drift is added to the corrected channel 7 of the cascaded median
% (used here as a nearly drift-free ECG): a 0.15 Hz and a 0.6 Hz sinusoid, of amplitudes 0.5 and
% 0.25 times the standard deviation of the channel (a slow drift and a respiration-like one). Each
% method is applied to the sum, and its baseline estimate is compared with the added drift; the RMS
% errors exclude the first and last 0.6 s, where the medians are undefined.
%
% What to look for: the DFT highpass removes the 0.15 Hz drift but keeps the 0.6 Hz one (above its
% 0.4 Hz cut-off), so its error is a 0.6 Hz sinusoid; the medians follow the slow drift, and their
% errors grow with their window length: the 1.2 s window of the cascade averages out much of the
% 0.6 Hz drift (it is close to its period of 1.7 s), while the 0.4 s median follows it, at the cost
% of a wiggly error from the waves of the ECG.
clean = sdn3(7, :);
drift = std(clean)*(0.5*sin(2*pi*0.15*t) + 0.25*sin(2*pi*0.6*t + 1));
x_syn = clean + drift;
[m1, m2, m3] = median_baselines(x_syn, flen0, flen, flen3);
est_syn = {m1, m2, m3, x_syn - dft_highpass(x_syn, fs, fc)};
inner = t >= 0.6 & t <= t(end) - 0.6;
rms_err = zeros(1, 4);
for m = 1 : 4
    rms_err(m) = sqrt(mean((est_syn{m}(inner) - drift(inner)).^2));
    fprintf('%-25s RMS error of the drift estimate %7.2f a.u. (%5.1f %% of the drift SD)\n', names{m}, rms_err(m), 100*rms_err(m)/std(drift));
end

figure('Position', [50 50 1400 700]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(t, x_syn, 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8); hold on;
plot(t, drift, 'k', 'LineWidth', 2.5);
for m = 1 : 4
    plot(t, est_syn{m}, cols{m}, 'LineWidth', lws(m));
end
lohi = np_percentile(x_syn, [1 90]);
ylim([lohi(1) - 0.5*diff(lohi), lohi(2) + 0.5*diff(lohi)]); xlim([t(1) t(end)]);
grid on; ylabel('amplitude (a.u.)');
title('(a) ECG with a known drift (R-peaks clipped), the drift and its estimates');
legend(['ECG + drift', 'added drift (truth)', names], 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
ax2 = nexttile;
patch([0 0.6 0.6 0], [-1 -1 1 1]*1e3, [0.9 0.9 0.9], 'EdgeColor', 'none', 'HandleVisibility', 'off'); hold on;
patch(t(end) - [0.6 0 0 0.6], [-1 -1 1 1]*1e3, [0.9 0.9 0.9], 'EdgeColor', 'none', 'HandleVisibility', 'off');
lbl = cell(1, 4);
for m = 1 : 4
    plot(t, est_syn{m} - drift, cols{m}, 'LineWidth', 1.2);
    lbl{m} = sprintf('%s: RMS %.1f a.u.', names{m}, rms_err(m));
end
e = cell2mat(cellfun(@(v) v - drift, est_syn', 'UniformOutput', false));
ylim([min(e(:)) max(e(:))]*1.15); xlim([t(1) t(end)]);
grid on; xlabel('time (s)'); ylabel('amplitude (a.u.)');
title('(b) Error of each estimate (estimate minus drift; shaded: excluded from the RMS)');
legend(lbl, 'Location', 'north', 'Orientation', 'horizontal', 'FontSize', 8);
linkaxes([ax1 ax2], 'x');

% The printed RMS errors rank the methods for this drift: the 0.4 s median first, then the 0.8 s
% median, the cascade and the DFT highpass. The ranking depends on the drift: a smoother estimator
% (the cascade, a lower cut-off) is better for slow drifts and worse for fast ones (e.g.
% respiration), and a shorter median window leaks more of the ECG waves into the estimate. In the
% shaded edges the medians are zero (no full window), so their error there is the drift itself.


function [xd, xd2, xd3] = median_baselines(x, flen0, flen, flen3)
% Baseline estimates of one channel x: median over 2 flen0 samples, median over 2 flen samples,
% and the median over 2 flen3 samples of the latter (the legacy windows; zero where the first two
% windows do not fit in the record).
n = length(x);
xd = zeros(1, n); xd2 = zeros(1, n); xd3 = zeros(1, n);
for j = 1 + flen0 : n - flen0 + 1
    xd(j) = median(x(j - flen0 : j + flen0 - 1));
end
for j = 1 + flen : n - flen + 1
    xd2(j) = median(x(j - flen : j + flen - 1));
end
for j = 1 : n
    xd3(j) = median(xd2(max(j - flen3, 1) : min(j + flen3 - 1, n)));
end
end

function y = dft_highpass(x, fs, fc)
% DFT highpass along the rows: the DC bin and the bins below fc (Hz) set to zero.
n = size(x, 2);
S = fft(x, n, 2);
S(:, 1) = 0; % the DC bin (2026 fix: the legacy S(1,:) = 0 zeroed channel 1)
k1 = 2 : ceil(fc*n/fs);
S(:, k1) = 0; S(:, n - k1 + 2) = 0;
y = real(ifft(S, n, 2));
end
