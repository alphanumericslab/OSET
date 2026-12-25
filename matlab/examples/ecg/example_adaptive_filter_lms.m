% example_adaptive_filter_lms - Adaptive (LMS) noise cancellation of a sinusoidal
%   interference in an ECG, with a single lag and with a range of lags.
%
%   Reference: B. Widrow, J. R. Glover, J. M. McCool, J. Kaunitz,
%   C. S. Williams, R. H. Hearn, J. R. Zeidler, E. Dong and R. C. Goodlin,
%   "Adaptive noise cancelling: Principles and applications," Proceedings of
%   the IEEE, 63(12):1692-1716, 1975. https://doi.org/10.1109/PROC.1975.10036
%
% Revision History:
%   2018: First release (testECGAdaptiveFilter and
%       testECGAdaptiveFilterMultipleDelay)
%   2026: The two legacy scripts are one example (snake_case);
%       adaptive_filter_lms and adaptive_filter_lms_multi_lag replace AdaptiveFilter
%       and AdaptiveFilterMultipleDelay; the multi-lag outputs are indexed as
%       samples x lags (the legacy script indexed them as lags x samples and
%       failed). Part 1 uses a delay of 7 samples (3 in the legacy script,
%       which acted as 7 before the item-100 fix of the tap indexing).
%   2026: Teaching figures: the start-up transient and the convergence
%       (error power), a 2-beat zoom after convergence, the spectra before
%       and after, and the output SNR versus the delay for the bank and for
%       independent cancellers; titles, units (a.u.: the record's unit is
%       not documented) and legends off the data. Python twin:
%       python/examples/ecg/example_adaptive_filter_lms.py
%   2026: Renamed from test_adaptive_filter_lms (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2018
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Adaptive (LMS) noise cancellation of a sinusoidal interference in an ECG: one lag and many lags
% An adaptive line enhancer removes a periodic interference from a signal without a separate
% reference: the reference is the signal itself, delayed by a few samples (Widrow et al., 1975). The
% delay decorrelates the broadband ECG (whose correlation is short) but not the periodic interference
% (whose correlation is infinite), so an adaptive FIR filter driven by the delayed signal can only
% predict the interference; its prediction is subtracted (`adaptive_filter_lms`, LMS adaptation with
% step size `mu`). The choice of the delay matters, and `adaptive_filter_lms_multi_lag` runs a bank of
% cancellers for a range of delays.
%
% What to look for: the start-up transient of the canceller (its weights start at ones) and its
% convergence, the ECG after convergence, the interference line removed from the spectrum, and the
% output SNR versus the delay in part 2, for the bank of `adaptive_filter_lms_multi_lag` and for
% independent cancellers. Try another step size or number of taps.

clear
close all
clc

%% Data
% The first channel of a two-channel ECG at 128 Hz (sample record ecg_0004, 8.7 s; its amplitude
% unit is not documented, so amplitudes are in the arbitrary units (a.u.) of the record). The SNRs
% are measured on the third quarter of the record (about 4.3-6.5 s), after the convergence of the
% cancellers.
rec = load('ecg_0004.mat');
fs = rec.fs;
ECG = rec.data(1, :);
N = length(ECG);
n = (0:N-1);
t = n/fs;
I = floor(2*N/4):ceil(3*N/4);
SignalPower = mean(ECG(I).^2);

%% Part 1: one delay
% A 50 Hz sinusoid (amplitude 1.21 a.u.) and white noise (standard deviation 0.1 a.u.) are added;
% the canceller uses a delay of 7 samples (55 ms), 5 taps and a step size of 0.005 a.u.^-2.
x = ECG + 1.21*sin(2*pi*50*n/fs) + 0.1*randn(1, N);
delay = 7;
taps = 5;
mu = 0.005;
[ECG_estimate, Noise_estimate] = adaptive_filter_lms(x, delay, taps, mu);
Initial_SNR = 10*log10(SignalPower / mean((x(I) - ECG(I)).^2));
AF_SNR = 10*log10(SignalPower / mean((ECG(I) - ECG_estimate(I)).^2));
fprintf('Initial_SNR = %.2f dB, AF_SNR = %.2f dB\n', Initial_SNR, AF_SNR);

%% Start-up transient and convergence
% (a) The noisy ECG and the original ECG over the whole record. (b) The canceller output and the
% original ECG. (c) The power of the output error (output minus original ECG), averaged over 33
% samples (0.26 s), in dB of a.u.^2, with the power of the added interference and noise (dashed).
%
% What to look for: the weights of the filter start at ones, so the output is wrong during the first
% second or so (the error power in (c) is at or above that of the interference); after about 1.5 s the
% error power has dropped by more than 10 dB and the output follows the original ECG.
w_avg = 33; % samples of the moving average of the error power (odd, so the average is centered)
err_pow = conv((ECG_estimate - ECG).^2, ones(1, w_avg)/w_avg, 'same');
noise_pow = mean((x - ECG).^2);
figure('Position', [50 50 1400 900]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
ax1 = nexttile; hold on
plot(t, x, 'b', 'LineWidth', 0.7);
plot(t, ECG, 'g', 'LineWidth', 1.2);
legend('noisy ECG (ECG + 50 Hz + white noise)', 'original ECG', 'Location', 'northeast', 'NumColumns', 2);
title('(a) The ECG with the added 50 Hz interference', 'FontWeight', 'normal');
ax2 = nexttile; hold on
plot(t, ECG, 'g', 'LineWidth', 2);
plot(t, ECG_estimate, 'r', 'LineWidth', 1);
legend('original ECG', 'canceller output', 'Location', 'northeast', 'NumColumns', 2);
title('(b) The canceller output: a start-up transient, then the ECG', 'FontWeight', 'normal');
ax3 = nexttile; hold on
plot(t, 10*log10(err_pow), 'k', 'LineWidth', 1);
yline(10*log10(noise_pow), 'b--');
legend('output error power (0.26 s moving average)', 'power of the added interference and noise', 'Location', 'northeast', 'NumColumns', 2);
title('(c) Convergence: the error power drops by more than 10 dB within about 1.5 s', 'FontWeight', 'normal');
ylabel(ax3, 'power (dB re 1 a.u.^2)');
for a = [ax1 ax2 ax3]
    grid(a, 'on'); box(a, 'on');
    xlabel(a, 'time (s)');
end
for a = [ax1 ax2]
    ylabel(a, 'amplitude (a.u.)');
    axis(a, 'tight');
    yl = ylim(a); ylim(a, yl + [-0.3 0.3]*diff(yl)); % room for the legends
end
for a = [ax1 ax2 ax3]
    xlim(a, [0 t(end)]);
end
ylim(ax3, [-35 15]);
title(tl, sprintf('LMS canceller, delay %d samples, %d taps, mu = %g', delay, taps, mu));

%% After convergence
% The SNR printed above (third quarter of the record) is that of the converged canceller.
%
% A 2-beat zoom (5-6.6 s): the noisy ECG, the original ECG and the canceller output.
%
% What to look for: the output lies on the original ECG; the remaining error is mostly the added
% white noise, which is broadband and cannot be predicted from the delayed reference.
zoom = t >= 5 & t <= 6.6;
figure('Position', [50 50 1400 450]); hold on
plot(t(zoom), x(zoom), 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
plot(t(zoom), ECG(zoom), 'g', 'LineWidth', 2.5);
plot(t(zoom), ECG_estimate(zoom), 'r', 'LineWidth', 1.2);
grid on; box on; axis tight
yl = ylim; ylim(yl + [-0.2 0.2]*diff(yl));
xlabel('time (s)'); ylabel('amplitude (a.u.)');
legend('noisy ECG', 'original ECG', 'canceller output', 'Location', 'northeast', 'NumColumns', 3);
title(sprintf('After convergence the output follows the ECG (output SNR %.1f dB, input %.1f dB)', AF_SNR, Initial_SNR));

%% Spectra
% Welch power spectral densities (256-sample Hamming windows, 50% overlap, 256-point DFT: a
% resolution of 0.5 Hz) of the noisy ECG, the canceller output and the original ECG, in dB of
% a.u.^2/Hz, after the convergence (from 2 s to the end).
%
% What to look for: the 50 Hz line of the noisy ECG (about 45 dB above the ECG spectrum) is lowered by
% more than 35 dB, close to the ECG; below about 25 Hz, where the ECG power is, the output follows
% the original ECG, and above it the output keeps (between 25 and 48 Hz even slightly raises) the
% white-noise floor of the noisy ECG: broadband noise cannot be predicted from the delayed reference.
conv_ = t >= 2; % after the convergence
figure('Position', [50 50 1400 450]); hold on
sigs = {x, ECG_estimate, ECG};
styles = {'b', 'r', 'g'};
for k = 1:3
    [p, f] = pwelch(sigs{k}(conv_), 256, 128, 256, fs);
    plot(f, 10*log10(p), styles{k}, 'LineWidth', 1.2);
end
xline(50, 'k:', 'LineWidth', 1);
grid on; box on
xlim([0 fs/2]);
xlabel('frequency (Hz)'); ylabel('PSD (dB re 1 a.u.^2/Hz)');
legend('noisy ECG', 'canceller output', 'original ECG', '50 Hz', 'Location', 'southwest', 'NumColumns', 4);
title('After convergence the canceller lowers the 50 Hz line by more than 35 dB');

%% Part 2: a range of delays
% A 37 Hz interference (amplitude 1.21 a.u.) and a weaker white noise (standard deviation 0.01 a.u.);
% delays from 5 to 30 samples (39-234 ms), 10 taps and a step size of 0.01 a.u.^-2.
% `adaptive_filter_lms_multi_lag` runs one filter per delay, but the filters are not independent: at
% each sample the delay with the smallest residual is selected and its residual updates all the
% filters. For comparison, the same delays are also run as independent cancellers
% (`adaptive_filter_lms`, one call per delay).
x2 = ECG + 1.21*sin(2*pi*37*n/fs) + 0.01*randn(1, N);
min_delay = 5;
max_delay = 30;
taps2 = 10;
mu2 = 0.01;
delays = min_delay:max_delay;
[ECG_estimates, Noise_estimates] = adaptive_filter_lms_multi_lag(x2, min_delay, max_delay, taps2, mu2);
Initial_SNR2 = 10*log10(SignalPower / mean((x2(I) - ECG(I)).^2));
AF_SNR2 = 10*log10(SignalPower ./ mean((ECG(I)' - ECG_estimates(I, :)).^2, 1)); % one column per lag
single_SNR2 = zeros(size(delays)); % independent cancellers, one per delay
for k = 1:numel(delays)
    e_k = adaptive_filter_lms(x2, delays(k), taps2, mu2);
    single_SNR2(k) = 10*log10(SignalPower / mean((ECG(I) - e_k(I)).^2));
end
[~, best] = max(AF_SNR2);
[~, best_single] = max(single_SNR2);
fprintf('Initial_SNR2 = %.2f dB\n', Initial_SNR2);
fprintf('bank (adaptive_filter_lms_multi_lag): %.1f to %.1f dB, best delay %d samples\n', ...
    min(AF_SNR2), max(AF_SNR2), delays(best));
fprintf('independent cancellers (adaptive_filter_lms): %.1f to %.1f dB, best delay %d samples\n', ...
    min(single_SNR2), max(single_SNR2), delays(best_single));

%% Output SNR versus the delay
% The output SNR (third quarter of the record) of each delay of the bank (stems) and of independent
% cancellers with the same delay, taps and step size (line), with the input SNR (dashed) and the
% best delay of each (circled).
%
% What to look for: every independent canceller improves the SNR by about 10 dB, almost whatever the
% delay (any delay beyond the short correlation of the ECG works, and 10 taps can reproduce any phase
% of the 37 Hz line). The columns of the bank do much worse and vary with the delay: each filter is
% updated with the residual of whichever delay wins at each sample, not with its own residual, so it
% does not converge to its own optimum and leaves part of the interference in its output (up to about
% half of its amplitude at the shortest delays). The outputs of the bank are therefore not those of
% independent cancellers; the bank is a way to cancel the interference when the best delay is
% unknown, and its best column (circled) is the one to use.
figure('Position', [50 50 1400 500]); hold on
stem(delays, AF_SNR2, 'Color', [0 0.447 0.741], 'MarkerFaceColor', [0 0.447 0.741], 'BaseValue', 0, 'ShowBaseLine', 'off');
plot(delays, single_SNR2, '.-', 'Color', [0.85 0.1 0.1], 'LineWidth', 1.5);
yline(Initial_SNR2, 'k--');
plot(delays(best), AF_SNR2(best), 'o', 'MarkerSize', 14, 'Color', [0 0.447 0.741], 'LineWidth', 2);
plot(delays(best_single), single_SNR2(best_single), 'o', 'MarkerSize', 14, 'Color', [0.85 0.1 0.1], 'LineWidth', 2);
grid on; box on
xlim([min_delay-1 max_delay+1]);
ylim([min(Initial_SNR2, min(AF_SNR2)) - 2, max(single_SNR2) + 9]);
xlabel('reference delay (samples, 1 sample = 7.8 ms)'); ylabel('output SNR (dB)');
legend('bank (adaptive\_filter\_lms\_multi\_lag)', 'independent cancellers (adaptive\_filter\_lms)', ...
    sprintf('input SNR (%.1f dB)', Initial_SNR2), sprintf('best delay of the bank (%d)', delays(best)), ...
    sprintf('best independent delay (%d)', delays(best_single)), 'Location', 'northwest', 'NumColumns', 2);
title('Output SNR versus the delay: independent cancellers gain about 10 dB at any delay');
