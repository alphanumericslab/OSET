% example_ifm_correlator - Instantaneous frequency tracking with the IFM
%   correlator: synthetic FM signals and the ECG heart rate.
%
% Revision History:
%   2019: First release (testIFMCorrelator)
%   2026: Renamed (snake_case); ifm_correlator replaces IFMCorrelator.
%       Rewritten as a tutorial: tracking of an FM sinusoid with a known
%       instantaneous frequency, error versus SNR and bandwidth, comparison
%       with the phase derivative of the baseband, and the heart rate of an
%       ECG against its RR intervals.
%       Python twin: python/examples/generic/example_ifm_correlator.py
%   2026: Renamed from test_ifm_correlator (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Instantaneous frequency tracking with the IFM correlator: synthetic FM signals and the ECG heart rate.
% The instantaneous frequency of a narrowband component is the rate at which its phase advances. The
% IFM (instantaneous frequency measurement) correlator measures it as in the delay-line discriminators
% of radar receivers: the signal is mixed down to complex baseband around a reference frequency
% $f_0$ (a local oscillator and lowpass filters of bandwidth `BW`), so that the baseband
% $z(n)$ rotates at the deviation $f_x - f_0$; the product of the baseband with its delayed copy,
% $z(n + \tau) z^*(n)$, has the phase $2\pi (f_x - f_0)\tau$, whatever the amplitude. After a
% lowpass smoothing, $\angle\{z(n + \tau) z^*(n)\}/(2\pi\tau)$ gives the deviation.
% `ifm_correlator` forms the real and imaginary parts of the lag product from squared sums and
% differences only (square-law detection) and returns $f_0 - f_x$ (normalized by the sampling
% frequency); the instantaneous frequency in Hz is $(f_0 - f)\,f_s$. Its help points to J. Tsui and
% C.-H. Cheng, Digital Techniques for Wideband Receivers, 3rd ed., SciTech Publishing, 2016, for the
% discriminator principle. A typical biosignal use is tracking the exact powerline frequency or a
% quasi-periodic rhythm.
%
% The bandwidth `BW` sets a bias/variance trade-off: it must pass the frequency excursions of the
% component (a narrow band attenuates the baseband when the deviation exceeds it, and smooths the
% frequency trajectory), while every extra Hz lets in more noise. The lag `tau` (samples) sets the
% unambiguous range $|f_0 - f_x| < f_s/(2\tau)$.
%
% This example tracks a synthetic frequency-modulated sinusoid with a known instantaneous frequency
% (fs = 500 Hz, 30 Hz +/- 3 Hz at 0.5 Hz) in uniform white noise, measures the error versus the SNR
% and the bandwidth, compares it with the phase derivative of the complex baseband, and tracks the
% heart rate of a real ECG (the fundamental of the beat rate) against the RR intervals of its R-peaks.

clear
close all
clc

%% A synthetic FM signal with a known instantaneous frequency
% The instantaneous frequency is $f_x(t) = 30 + 3 \sin(2\pi\, 0.5\, t)$ Hz; uniform white noise is
% scaled to the wanted signal to noise ratio (SNR). The first and last second are excluded from the
% error measures (transients of the zero-phase filters).
rng(1)
fs = 500; % sampling frequency (Hz)
n = 20*fs; % 20 s
t = (0 : n - 1)/fs;
f_true = 30 + 3*sin(2*pi*0.5*t); % instantaneous frequency (Hz)
s = cos(2*pi*cumsum(f_true)/fs); % unit-amplitude FM signal (power 1/2)
u = rand(1, n) - 0.5; % uniform white noise of variance 1/12
valid = t >= 1 & t < t(end) - 1; % samples used in the error measures
f0 = 30; BW = 4; tau = 3; % reference (Hz), bandwidth (Hz), lag (samples)
noisy = @(snr_db) s + u*sqrt(0.5/10^(snr_db/10)*12); % the FM signal in white noise at the given SNR (dB)
ifm_hz = @(x, bw) f0 - ifm_correlator(x, f0/fs, bw/fs, tau)*fs; % instantaneous frequency (Hz)
rms_error = @(f_est) sqrt(mean((f_est(valid) - f_true(valid)).^2));

%% Figure 1: tracking at 10 dB SNR
% What to look for: the estimate follows the true instantaneous frequency over the 20 s; the error
% (bottom) is a small noise around zero, except in the filter transients at both ends (shaded).
x10 = noisy(10);
f10 = ifm_hz(x10, BW);
fprintf('RMS error at 10 dB SNR (BW = %g Hz, tau = %d samples): %.3f Hz\n', BW, tau, rms_error(f10));
figure('Units', 'inches', 'Position', [1 1 14 7]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile; hold on
patch([0 1 1 0], [25 25 35 35], [0.85 0.85 0.85], 'EdgeColor', 'none', 'HandleVisibility', 'off');
patch(t(end) - [1 0 0 1], [25 25 35 35], [0.85 0.85 0.85], 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(t, f10, 'Color', [0 0.447 0.741], 'LineWidth', 0.8);
plot(t, f_true, 'k--', 'LineWidth', 1.5);
ylim([25 35]); ylabel('Frequency (Hz)'); grid on; box on
legend('IFM estimate', 'true instantaneous frequency', 'Location', 'northeast');
ax2 = nexttile; hold on
patch([0 1 1 0], [-2 -2 2 2], [0.85 0.85 0.85], 'EdgeColor', 'none');
patch(t(end) - [1 0 0 1], [-2 -2 2 2], [0.85 0.85 0.85], 'EdgeColor', 'none');
plot(t, f10 - f_true, 'Color', [0 0.447 0.741], 'LineWidth', 0.8);
ylim([-2 2]); ylabel('Error (Hz)'); xlabel('Time (s)'); grid on; box on
linkaxes([ax1 ax2], 'x');
title(tl, sprintf('Figure 1. IFM tracking of an FM sinusoid at 10 dB SNR (f0 = %g Hz, BW = %g Hz); shaded: filter transients', f0, BW));

%% Figure 2: the error versus the SNR
% What to look for: the RMS error falls by a factor of 2 to 3 for every 10 dB of SNR, from 0.37 Hz at
% 0 dB to 0.06 Hz at 20 dB; above 25 dB it levels off at about 0.045 Hz, the bias of the 4 Hz
% smoothing, which noise no longer dominates.
snrs = -5 : 5 : 30;
rms_snr = zeros(size(snrs));
for k = 1 : length(snrs)
    rms_snr(k) = rms_error(ifm_hz(noisy(snrs(k)), BW));
end
fprintf('RMS error (Hz) per SNR (dB):'); fprintf(' %d: %.3f', [snrs; rms_snr]); fprintf('\n');
figure('Units', 'inches', 'Position', [1 1 10 5]);
semilogy(snrs, rms_snr, 'o-');
xlabel('SNR (dB)'); ylabel('RMS error (Hz)'); grid on
title(sprintf('Figure 2. RMS error of the IFM estimate versus SNR (BW = %g Hz)', BW));

%% Figure 3: the bandwidth trade-off
% What to look for: a bandwidth below the 3 Hz excursion of the frequency gives a large error (bias:
% the baseband is attenuated where the deviation exceeds the band, and the trajectory is smoothed);
% a wide bandwidth lets in more noise (variance), most at low SNR. The best bandwidth, 2 to 4 Hz
% here (2 Hz at 0 dB, 4 Hz at 10 and 20 dB), is near the frequency excursion.
bws = [0.5 1 2 4 8 16];
figure('Units', 'inches', 'Position', [1 1 10 5]);
for v = [0 10 20]
    xv = noisy(v);
    e = zeros(size(bws));
    for k = 1 : length(bws)
        e(k) = rms_error(ifm_hz(xv, bws(k)));
    end
    loglog(bws, e, 'o-', 'DisplayName', sprintf('SNR %d dB', v)); hold on
end
xline(3, 'k:', 'DisplayName', 'frequency excursion (3 Hz)');
xlabel('Bandwidth BW (Hz)'); ylabel('RMS error (Hz)'); legend('Location', 'southwest'); grid on
title('Figure 3. RMS error versus the bandwidth of the IFM correlator');

%% Figure 4: comparison with the phase derivative of the baseband
% The usual alternative is the derivative of the unwrapped phase of the complex (analytic) baseband:
% here the same mix-down and the same lowpass filter (BW, zero-phase) are used, and the phase is
% differentiated sample by sample instead of through the smoothed lag product.
% What to look for: on the same data and the same band, the phase derivative is about five times
% noisier (RMS error 0.61 Hz against 0.12 Hz): the IFM correlator smooths the lag product before
% taking its angle, which averages the phase noise out.
lo = exp(-2j*pi*f0*(0 : n - 1)/fs); % local oscillator
z = lp_filter_zero_phase(x10.*real(lo), BW/fs) + 1j*lp_filter_zero_phase(x10.*imag(lo), BW/fs);
f_phase = f0 + [NaN, diff(unwrap(angle(z)))]*fs/(2*pi);
rms_phase = sqrt(mean((f_phase(valid) - f_true(valid)).^2, 'omitnan'));
fprintf('RMS error at 10 dB SNR: IFM %.3f Hz, phase derivative %.3f Hz\n', rms_error(f10), rms_phase);
zoom_ = t >= 5 & t < 9;
figure('Units', 'inches', 'Position', [1 1 14 5]);
plot(t(zoom_), f_phase(zoom_), 'Color', [0.85 0.325 0.098], 'LineWidth', 0.8); hold on
plot(t(zoom_), f10(zoom_), 'Color', [0 0.447 0.741], 'LineWidth', 1.5);
plot(t(zoom_), f_true(zoom_), 'k--', 'LineWidth', 1.5);
ylim([20 40]); xlabel('Time (s)'); ylabel('Frequency (Hz)'); grid on
legend('phase derivative of the baseband', 'IFM estimate', 'true', 'Location', 'northeast');
title('Figure 4. IFM correlator and phase-derivative estimate at 10 dB SNR (4 s shown)');

%% Real data: the heart rate of an ECG
% Lead II of a PTB record (60 s, 1 kHz, baseline removed). The heart rate is the fundamental frequency
% of the ECG, about 1 Hz here: the reference is $f_0$ = 1 Hz, the bandwidth 0.2 Hz (above the
% heart rate changes and below the 1 Hz spacing of the harmonics) and the lag 250 samples (0.25 s;
% range +/-2 Hz). The reference heart rate is $1/RR$ of the R-peaks detected by `peak_det_likelihood`,
% interpolated between the beats.
rec = load('ecg_0011.mat');
fs_ecg = rec.fs;
ecg = rec.data(2, :);
ecg = ecg - lp_filter_zero_phase(ecg, 0.5/fs_ecg);
t_ecg = (0 : length(ecg) - 1)/fs_ecg;
[~, ~, peaks] = peak_det_likelihood(ecg, fs_ecg);
peaks = peaks - 1; % sample indices from 0, as t_ecg
hr_rr = interp1((peaks(2 : end) + peaks(1 : end - 1))/2/fs_ecg, fs_ecg./diff(peaks), t_ecg, 'linear', 'extrap'); % Hz
hr_ifm = 1 - ifm_correlator(ecg, 1/fs_ecg, 0.2/fs_ecg, 250)*fs_ecg;
v_ecg = t_ecg >= 3 & t_ecg < t_ecg(end) - 3;
fprintf('ECG: RMS difference between the IFM and the RR heart rates: %.2f beats/min (heart rate SD %.2f beats/min)\n', ...
    60*sqrt(mean((hr_ifm(v_ecg) - hr_rr(v_ecg)).^2)), 60*std(hr_rr(v_ecg), 1));

%% Figure 5: the ECG heart rate
% What to look for: the IFM estimate (blue) follows the changes of the heart rate given by the RR
% intervals (black), 56 to 64 beats/min, with an RMS difference of 0.76 beats/min against a heart
% rate SD of 1.74 beats/min; it is smoother, as it averages over a few beats (the 0.2 Hz bandwidth),
% and misses part of the beat-to-beat peaks.
figure('Units', 'inches', 'Position', [1 1 14 5]);
plot(t_ecg(v_ecg), 60*hr_ifm(v_ecg), 'Color', [0 0.447 0.741], 'LineWidth', 1.5); hold on
plot(t_ecg(v_ecg), 60*hr_rr(v_ecg), 'k', 'LineWidth', 1);
xlabel('Time (s)'); ylabel('Heart rate (beats/min)'); grid on
legend('IFM correlator (f0 = 1 Hz, BW = 0.2 Hz)', '1/RR of the R-peaks', 'Location', 'northeast');
title('Figure 5. Heart rate of a 60-s ECG (lead II): IFM correlator versus RR intervals');
