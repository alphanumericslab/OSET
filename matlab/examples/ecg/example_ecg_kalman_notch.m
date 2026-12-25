% example_ecg_kalman_notch - Kalman notch filter (and smoother) for powerline
%   interference cancellation in an ECG with a modulated 60 Hz noise.
%
%   Reference: R. Sameni, "A Linear Kalman Notch Filter for Power-Line
%   Interference Cancellation," in Proc. 16th CSI International Symposium on
%   Artificial Intelligence and Signal Processing (AISP), 2012, pp. 604-610.
%   https://doi.org/10.1109/AISP.2012.6313817
%
% Revision History:
%   2007: First release (testECGKFNotch)
%   2018: Modified
%   2026: Renamed (snake_case); the spectra use 1024-sample windows (the
%       legacy pwelch calls passed fs as the overlap). The initial state X0
%       and covariance P0 are given explicitly (P0 = mean(x.^2)*eye(2),
%       with the reason in the text); the initial transient of the Kalman
%       gain is shown apart; titles, captions, units and legends for every
%       figure (the record's amplitude unit is not documented: a.u.).
%       Python twin:
%       python/examples/ecg/example_ecg_kalman_notch.py
%   2026: Renamed from test_ecg_kalman_notch (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2007
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Kalman notch filter (and smoother) for powerline cancellation in an ECG with modulated 60 Hz noise
% The Kalman notch filter (Sameni, AISP 2012) cancels powerline interference by tracking it with a
% linear Kalman filter: the interference is modeled as a sinusoid of known frequency with slowly
% varying amplitude and phase, through the recursion $s(n) = 2\cos(\omega_0) s(n-1) - s(n-2) + w(n)$.
% The process noise variance `Q` sets how fast the interference may change (the notch bandwidth), and
% the observation noise variance `R` is the variance of the ECG. The smoother (forward-backward)
% removes the lag of the filter.
%
% What to look for: the 60 Hz interference with a modulated amplitude is removed; the spectra show the
% notch; the a priori, a posteriori and smoothed error variances (Pbar, Phat, Psmoothed) converge. The
% initial transient of the filter (set by the initial covariance P0) is shown apart from the results.

clear
close all
clc

%% ECG with modulated powerline interference
% A single-lead ECG (sample record ecg_0001, 1 kHz; its amplitude unit is not documented, so the
% amplitudes are given in the arbitrary units (a.u.) of the record), baseline removed (zero-phase
% lowpass at 0.5 Hz subtracted), plus a 60 Hz interference whose amplitude is modulated at 0.1 Hz.
rec = load('ecg_0001.mat');
data = rec.data;
fs = rec.fs;
f0 = 60;

% baseline wander removal
data = data - lp_filter_zero_phase(data, 0.5/fs);

n = (0:length(data)-1);
x = data + .01*sin(2*pi*n*0.1/fs).*sin(2*pi*n*f0/fs)/std(data); % nonstationary powerline noise

%% Kalman notch filter and smoother
% `Q`, `R` and `gamma` are the tuning values of the original demo (Sameni, 2012): a small `Q` (a
% narrow notch), `R` a tenth of the variance of `x`, and `R` adapted over 3 s windows with `gamma` =
% 0.99. The initial state `X0` and its covariance `P0` are inputs of the filter: `X0` is the first two
% samples (the function's default, given explicitly), and `P0` is the mean power of `x` times the
% identity, a prior standard deviation equal to the RMS of `x`. The function's default `P0`
% (1e4 mean(x^2) I, a prior standard deviation 100 times the RMS of `x`) is uninformative but makes
% the Kalman gain overshoot more at the start; since the interference cannot be larger than the
% recorded signal that it is part of, the RMS of `x` is still a safe (uninformative) prior here, and
% it reduces the initial overshoot for the illustration. Both peak gains are printed.
Q = 1e-6; % variance of the model errors (a.u.^2): a narrow notch
R = .1*var(x); % variance of the ECG, the observation noise of the model (a.u.^2)
gamma = 0.99; % adaptation rate of R
X0 = [x(2); x(1)]; % initial state: the first two samples
P0 = mean(x.^2)*eye(2); % initial covariance: prior standard deviation = RMS of x
[KF, KS, Pbar, Phat, PSmoothed, Kgain] = notch_filter_kalman(x, f0, fs, 3, Q, R, gamma, X0, P0); % 3 s window of the adaptation of R
[~, ~, ~, ~, ~, Kgain_default_P0] = notch_filter_kalman(x, f0, fs, 3, Q, R, gamma, X0); % the same with the default P0
fprintf('peak |Kalman gain|: %.3f with P0 = mean(x^2) I, %.3f with the default P0 = 1e4 mean(x^2) I\n', ...
    max(abs(Kgain(:))), max(abs(Kgain_default_P0(:))));

%% Powerline cancellation
% (a) The whole 20 s: the ECG with the modulated interference and the original ECG. (b) A 1.5 s zoom
% where the interference is largest (around 2.5 s), well after the initial transient of the filter
% (about 15 ms, see the Kalman gain below): the original ECG and the outputs of the Kalman filter and
% smoother. (c) The errors of the filter and the smoother (output minus the original ECG) over the
% whole record.
%
% What to look for: in (b) the filter and smoother outputs lie on the original ECG; in (c) the error
% of the filter is larger during the first 2 s (while `R` adapts over its 3 s window) and the error of
% the smoother is smaller than that of the filter throughout (the smoother uses the future samples
% too).
t = n/fs;
zoom = t >= 1.75 & t <= 3.25; % 1.5 s around the largest interference
figure('Position', [50 50 1400 1000]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
ax1 = nexttile; hold on
plot(t, x, 'b', 'LineWidth', 0.5);
plot(t, data, 'r', 'LineWidth', 0.8);
legend('noisy ECG (ECG + 60 Hz interference)', 'original ECG', 'Location', 'northeast', 'NumColumns', 2);
title('(a) The ECG with a 60 Hz interference modulated at 0.1 Hz', 'FontWeight', 'normal');
ax2 = nexttile; hold on
plot(t(zoom), data(zoom), 'r', 'LineWidth', 2.5);
plot(t(zoom), KF(zoom), 'm', 'LineWidth', 1.2);
plot(t(zoom), KS(zoom), 'g--', 'LineWidth', 1.2);
legend('original ECG', 'Kalman filter output', 'Kalman smoother output', 'Location', 'southeast', 'NumColumns', 3);
title('(b) Zoom on 1.75-3.25 s: the original ECG and the filtered ECGs', 'FontWeight', 'normal');
ax3 = nexttile; hold on
plot(t, KF - data, 'm', 'LineWidth', 0.5);
plot(t, KS - data, 'g', 'LineWidth', 0.5);
hl3 = plot(nan, nan, 'm', nan, nan, 'g', 'LineWidth', 2.5); % thin data lines, readable legend keys
legend(hl3, 'Kalman filter error', 'Kalman smoother error', 'Location', 'northeast', 'NumColumns', 2);
title('(c) Errors: output minus original ECG', 'FontWeight', 'normal');
for a = [ax1 ax2 ax3]
    grid(a, 'on'); box(a, 'on');
    xlabel(a, 'time (s)');
    ylabel(a, 'amplitude (a.u.)');
    axis(a, 'tight');
    yl = ylim(a); ylim(a, yl + [-0.25 0.25]*diff(yl)); % room for the legends
end
title(tl, 'Powerline cancellation with the Kalman notch filter and smoother');

%% Spectra
% Welch power spectral densities (1024-sample Hamming windows, 50% overlap, 1024-point DFT: a
% resolution of about 1 Hz at 1 kHz) of the noisy ECG, the original ECG and the filter and smoother
% outputs, in dB of a.u.^2/Hz: (a) 0 to 500 Hz, (b) zoom on 50-70 Hz around the 60 Hz line (dotted).
%
% What to look for: the 60 Hz peak of the noisy ECG (about 50 dB above the ECG) is reduced by about
% 35 dB by the filter and removed by the smoother, which cuts a narrow notch into the spectrum of the
% ECG; away from 60 Hz the spectra of the outputs follow that of the original ECG. The line near
% 488 Hz is in the original record, not added here.
figure('Position', [50 50 1400 500]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
sigs = {x, data, KF, KS};
styles = {'b', 'r', 'm', 'g--'};
lims = {[0 fs/2], [50 70]};
titles = {'(a) 0 to fs/2', '(b) Zoom on 50-70 Hz'};
for k = 1 : 2
    nexttile; hold on
    for i = 1 : 4
        [p, f] = pwelch(sigs{i}, 1024, 512, 1024, fs);
        plot(f, 10*log10(p), styles{i}, 'LineWidth', 1);
    end
    xline(f0, 'k:', 'LineWidth', 1);
    xlim(lims{k});
    grid on; box on
    xlabel('frequency (Hz)');
    ylabel('PSD (dB re 1 a.u.^2/Hz)');
    title(titles{k}, 'FontWeight', 'normal');
end
legend('noisy ECG', 'original ECG', 'Kalman filter', 'Kalman smoother', sprintf('%d Hz', f0), 'Location', 'southwest');
title(tl, 'Power spectral densities (Welch)');

%% The Kalman gain
% The two components of the Kalman gain (dimensionless): (a) the first 50 ms, with the chosen `P0`
% (solid) and the default `P0` (dashed); (b) the rest of the record, after the transient.
%
% What to look for: the large initial gain (the filter trusts the first samples, since the prior
% covariance `P0` is large) decays within about 15 ms; a smaller `P0` lowers the overshoot. After the
% transient, the gain follows the adaptation of `R` to the interference level.
early = t <= 0.05;
colors = {[0 0.447 0.741], [0.850 0.325 0.098]};
figure('Position', [50 50 1400 500]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; hold on
for k = 1 : 2
    plot(1000*t(early), Kgain(k, early), 'Color', colors{k}, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('K%d, P0 = mean(x^2) I', k));
    plot(1000*t(early), Kgain_default_P0(k, early), '--', 'Color', colors{k}, 'LineWidth', 1, ...
        'DisplayName', sprintf('K%d, default P0 = 1e4 mean(x^2) I', k));
end
xlabel('time (ms)');
title('(a) The initial transient (first 50 ms)', 'FontWeight', 'normal');
grid on; box on
ylabel('Kalman gain (dimensionless)');
legend('Location', 'northeast');
nexttile; hold on
for k = 1 : 2
    plot(t(~early), Kgain(k, ~early), 'Color', colors{k}, 'LineWidth', 1, 'DisplayName', sprintf('K%d', k));
end
xlabel('time (s)');
title('(b) After the transient (0.05-20 s)', 'FontWeight', 'normal');
grid on; box on
ylabel('Kalman gain (dimensionless)');
legend('Location', 'northeast');
title(tl, 'The Kalman gain');

%% Estimation standard deviation
% The standard deviation of the estimated interference (the square root of the first diagonal entry
% of the a priori covariance Pbar, of the a posteriori covariance Phat of the filter and of the
% covariance Psmoothed of the smoother), on a logarithmic scale so that the initial value (the
% square root of `P0`) and the steady state are both visible.
%
% What to look for: the three decrease quickly from the prior; the smoother's is the smallest (it
% uses the whole record).
figure('Position', [50 50 1400 500]);
semilogy(t, sqrt(squeeze(Pbar(1,1,:))), 'b');
hold on;
semilogy(t, sqrt(squeeze(Phat(1,1,:))), 'r');
semilogy(t, sqrt(squeeze(PSmoothed(1,1,:))), 'g');
legend('a priori (Pbar)', 'a posteriori, filter (Phat)', 'smoother (Psmoothed)');
grid on; box on
xlabel('time (s)');
ylabel('standard deviation (a.u.)');
title('Estimation standard deviation of the interference');
