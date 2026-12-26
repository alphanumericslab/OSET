% example_instantaneous_correlation - Local correlation of a non-stationary
%   signal from its instantaneous correlation: synthetic ground truth and eye
%   blinks in the EEG.
%
% Revision History:
%   2019: First release (testInstCorr)
%   2026: Renamed (snake_case); the commented-out legacy variants were
%       removed. Rewritten as a tutorial: a known time-varying correlation
%       estimated with three windows, the window trade-off, and eye blinks in
%       a frontal EEG channel. Python twin:
%       python/examples/generic/example_instantaneous_correlation.py
%   2026: Renamed from test_instantaneous_correlation (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Local correlation of a non-stationary signal from its instantaneous correlation: synthetic ground truth and eye blinks in the EEG.
% The instantaneous correlation $r(n, \tau) = x(n - \tau/2)\, x(n + \tau/2)$
% (`instantaneous_correlation`, the kernel of the Wigner-Ville distribution) is the product of two
% samples $\tau$ apart, centered on the time $n$. Averaged over the whole record it gives the usual
% (global) autocorrelation function; averaged over a short sliding window of $W$ seconds it gives a
% local autocorrelation that follows how the correlation structure of a non-stationary signal changes
% over time. Normalized by the local power of the two samples,
% $$\rho(n, \tau) = \frac{\langle r(n, \tau) \rangle_W}{\sqrt{\langle x^2 \rangle_W(n - \tau/2)\,
% \langle x^2 \rangle_W(n + \tau/2)}},$$
% it is a local correlation coefficient between $-1$ and $1$ ($\langle \cdot \rangle_W$: moving
% average over $W$). A single product is far too noisy to be read on its own; the window $W$ sets the
% trade-off between the time resolution (lag behind changes) and the noise of the estimate. What the
% local correlation adds over the global one is the time course: a signal whose correlation changes
% sign has a small global correlation, which describes none of its segments.
%
% This example estimates a known time-varying correlation of a synthetic signal with three window
% lengths, shows the bias/variance trade-off of the window, and tracks the eye blinks in a frontal
% EEG channel. The same tool, averaged over beats instead of time, is used for the fetal ECG in
% fetal-ecg/example_fetal_inst_correlation.

clear
close all
clc

%% A synthetic signal with a known, changing correlation
% The signal follows $x(n) = a(n)\,x(n - 2) + w(n)$ with uniform white noise $w$ (fs = 100 Hz, 60 s),
% so that its correlation at the lag $\tau$ = 2 samples is $a(n)$ wherever $a$ changes slowly:
% $a$ = 0.8 for 0-20 s, $-0.6$ for 20-40 s, then a slow cosine $0.8 \cos(2\pi (t - 40)/20)$.
rng(1)
fs = 100; % sampling frequency (Hz)
n = 60*fs;
t = (0 : n - 1)/fs;
a = 0.8*(t < 20) - 0.6*(t >= 20 & t < 40) + 0.8*cos(2*pi*(t - 40)/20).*(t >= 40);
w = rand(1, n) - 0.5;
x = zeros(1, n);
for k = 1 : n
    x(k) = w(k);
    if k >= 3
        x(k) = x(k) + a(k)*x(k - 2);
    end
end
tau = 2; % lag (samples)
r = instantaneous_correlation(x, [0, tau]);
rho_global = sum(r(:, 2))/sum(r(:, 1));
fprintf('Global correlation at lag %d samples: %.3f\n', tau, rho_global);

%% Figure 1: the signal and its true correlation
% What to look for: the signal looks like noise in all three parts; its correlation at lag 2 changes
% from 0.8 to $-0.6$ and then oscillates, while the global correlation over the 60 s is only 0.23.
figure('Units', 'inches', 'Position', [1 1 14 6]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(t, x, 'LineWidth', 0.5); ylabel('x (arbitrary units)'); grid on
ax2 = nexttile;
plot(t, a, 'k', 'LineWidth', 1.5); hold on
yline(rho_global, '--', 'Color', [0.84 0.15 0.16]);
ylabel('Correlation at lag 2'); xlabel('Time (s)'); ylim([-1 1]); grid on
legend('true correlation a(n)', sprintf('global correlation (%.2f)', rho_global), 'Location', 'eastoutside');
linkaxes([ax1 ax2], 'x');
title(tl, 'Figure 1. Synthetic signal (top) and its true correlation at a lag of 2 samples (bottom)');

%% Figure 2: the raw instantaneous correlation is too noisy to read
% What to look for: over 5 s of the positively correlated part, the single products
% $r(n, 2)$ jump between large positive and negative values; their mean is positive, but only an
% average over many samples reveals it.
seg = t >= 5 & t < 10;
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
plot(t(seg), r(seg, 2), 'LineWidth', 0.6); hold on
yline(mean(r(seg, 2)), '--', 'Color', [0.84 0.15 0.16]);
xlabel('Time (s)'); ylabel('r (squared units of x)'); grid on
legend('r(n, 2) = x(n - 1) x(n + 1)', sprintf('mean over the 5 s (%.3f)', mean(r(seg, 2))), 'Location', 'eastoutside');
title('Figure 2. Raw instantaneous correlation at a lag of 2 samples (5 s of the part with a = 0.8)');

%% Figure 3: local correlation for three window lengths
% What to look for: a 0.5-s window follows the steps at 20 and 40 s and the cosine at once but is
% noisy; a 2-s window is smoother and lags by about a second at the steps; an 8-s window lags by
% several seconds and flattens the cosine (RMS errors 0.13, 0.14 and 0.28). All three describe the
% signal much better than its global correlation (dashed).
windows = [0.5 2 8]; % window lengths W (s)
edge = t >= 8 & t < t(end) - 8; % samples away from the record edges
figure('Units', 'inches', 'Position', [1 1 14 8]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
axs = gobjects(1, 3);
for j = 1 : 3
    W = windows(j);
    rho = local_correlation(x, tau, W, fs);
    e = sqrt(mean((rho(edge) - a(edge)).^2));
    fprintf('W = %g s: RMS error %.3f\n', W, e);
    axs(j) = nexttile;
    plot(t, rho, 'LineWidth', 1); hold on
    plot(t, a, 'k', 'LineWidth', 1.5);
    yline(rho_global, '--', 'Color', [0.84 0.15 0.16]);
    ylim([-1.1 1.1]); ylabel('Correlation'); grid on
    legend(sprintf('estimate, W = %g s (RMS error %.2f)', W, e), 'true a(n)', 'global correlation', 'Location', 'eastoutside');
end
xlabel('Time (s)'); linkaxes(axs, 'x');
title(tl, 'Figure 3. Local correlation at a lag of 2 samples for three window lengths');

%% Figure 4: the window trade-off
% What to look for: the RMS error (8 s from the edges excluded) falls as the window grows (less
% noise), reaches its minimum at about 1 s, then rises (lag behind the changes); the best window is
% set by how fast the correlation changes, not by the signal alone.
w_sweep = [0.25 0.5 1 2 4 8 16];
e_sweep = zeros(size(w_sweep));
for j = 1 : length(w_sweep)
    rho = local_correlation(x, tau, w_sweep(j), fs);
    e_sweep(j) = sqrt(mean((rho(edge) - a(edge)).^2));
end
fprintf('RMS error per window (s):'); fprintf(' %g: %.3f', [w_sweep; e_sweep]); fprintf('\n');
figure('Units', 'inches', 'Position', [1 1 10 5]);
semilogx(w_sweep, e_sweep, 'o-');
xlabel('Window length W (s)'); ylabel('RMS error of the local correlation'); grid on
title('Figure 4. Error of the local correlation versus the window length');

%% Real data: eye blinks in the EEG
% A 31-channel EEG with an EOG channel (fs = 250 Hz, 40 s, amplitude units not documented). The
% blinks are the EOG peaks above 100 units (local maxima at least 0.5 s apart). Row 1 is the
% EEG channel most correlated with the EOG (0.97, a frontal channel); row 21 is a channel far from the
% eyes (correlation 0.32). Both are highpass filtered at 0.3 Hz. The local correlation uses a short
% lag, $\tau$ = 4 samples (16 ms), much shorter than a blink (about 0.2 s), so that the smooth blink
% wave gives a correlation near 1, and a 0.2-s window, the duration of a blink.
rec = load('eeg_0003.mat');
fs_eeg = rec.fs;
eeg = rec.data;
t_eeg = (0 : size(eeg, 2) - 1)/fs_eeg;
eog = eeg(end, :) - lp_filter_zero_phase(eeg(end, :), 0.3/fs_eeg);
half = round(0.25*fs_eeg);
blinks = [];
for i = half + 1 : length(eog) - half
    if eog(i) > 100 && eog(i) == max(eog(i - half : i + half))
        blinks(end + 1) = i; %#ok<AGROW>
    end
end
near = false(1, length(eog)); % within 0.1 s of a blink
for b = blinks
    near(max(b - 25, 1) : min(b + 25, end)) = true;
end
fprintf('%d blinks at', length(blinks)); fprintf(' %.2f', t_eeg(blinks)); fprintf(' s\n');
chans = [1 21];
rho_eeg = zeros(2, length(eog));
for j = 1 : 2
    v = eeg(chans(j), :) - lp_filter_zero_phase(eeg(chans(j), :), 0.3/fs_eeg);
    rho_eeg(j, :) = local_correlation(v, 4, 0.2, fs_eeg);
    fprintf('row %d: mean local correlation %.2f near the blinks (0.1 s), %.2f elsewhere\n', ...
        chans(j), mean(rho_eeg(j, near)), mean(rho_eeg(j, ~near)));
end

%% Figure 5: the local correlation marks the blinks
% What to look for: at every blink (dotted lines) the local correlation of the frontal channel jumps
% to above 0.9 (mean 0.94 within 0.1 s of the blinks, 0.46 elsewhere), as the smooth blink wave
% dominates the EEG; the channel far from the eyes stays low (0.15 near the blinks). A detector or an artifact flag can be built on this time course, which the global
% correlation of the channel cannot provide.
figure('Units', 'inches', 'Position', [1 1 14 8]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
axs = gobjects(1, 3);
axs(1) = nexttile;
plot(t_eeg, eog, 'LineWidth', 0.7); ylabel('EOG (units of the record)');
for j = 1 : 2
    axs(j + 1) = nexttile;
    plot(t_eeg, rho_eeg(j, :), 'LineWidth', 1);
    ylabel(sprintf('Local correlation, row %d', chans(j))); ylim([-1 1]);
end
for j = 1 : 3
    axes(axs(j)); hold on; grid on %#ok<LAXES>
    for b = blinks
        xline(t_eeg(b), ':', 'Color', [0.5 0.5 0.5]);
    end
end
xlabel('Time (s)'); linkaxes(axs, 'x');
title(tl, 'Figure 5. EOG with the blinks (dotted) and the local correlation (lag 16 ms, W = 0.2 s) of a frontal (row 1) and a distant (row 21) EEG channel');

function rho = local_correlation(x, tau, W, fs)
% Local correlation coefficient rho(n, tau) over a window of W seconds (tau even, samples)
k = tau/2;
r = instantaneous_correlation(x, [0, tau]);
L = bitor(round(W*fs), 1); % odd window length (samples)
p = conv(r(:, 1), ones(L, 1)/L, 'same'); % local power <x^2>_W
p_minus = [repmat(p(1), k, 1); p(1 : end - k)]; % local power at n - tau/2
p_plus = [p(k + 1 : end); repmat(p(end), k, 1)]; % local power at n + tau/2
rho = (conv(r(:, 2), ones(L, 1)/L, 'same')./sqrt(p_minus.*p_plus))';
end
