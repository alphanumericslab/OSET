% example_arma_filter_kalman - Kalman filter and smoother based on an
%   autoregressive (AR) model of the ECG: baseline wander estimation.
%
% Revision History:
%   2019: First release (testKalmanARFilter)
%   2026: Renamed (snake_case); the AR(12) model is fitted by least squares
%       (as arx of the System Identification Toolbox does), so that the
%       example needs no toolbox; fs is the sampling frequency of the record
%       (the legacy example used 250 Hz). Python twin:
%       python/examples/generic/example_arma_filter_kalman.py
%   2026: The outputs shown as what they are (baseline estimates): a 3-s
%       overlay, the corrected ECG, log-frequency spectra and the AR model
%       spectrum against the ECG spectrum.
%   2026: Renamed from test_arma_filter_kalman (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Kalman filter and smoother based on an AR(12) model of the ECG: baseline wander estimation
% An autoregressive (AR) model $x(n) = -\sum_{k=1}^{p} a_k x(n-k) + w(n)$ describes a signal as the
% output of an all-pole filter driven by white noise $w(n)$. Written in state-space form, it can be
% used in a Kalman filter. `arma_filter_kalman` runs the Kalman filter and smoother of an ARMA
% model $b/a$ (model error variance `q`) observed in additive noise (variance `r`). In this legacy
% example, an AR(12) model is fitted to the ECG by least squares and the observation noise variance
% is set deliberately large (50 times the power of the ECG outside the 4-25 Hz band): the filter then
% trusts the model only for the slow, high-power components of the signal, so that its outputs
% follow the baseline wander. Subtracting them from the ECG removes the baseline; the broadband noise
% is not removed.
%
% What to look for: what the filter and smoother outputs really are: slow estimates that follow the
% baseline of the ECG, so that the "denoised" signals are baseline-removed ECGs (the noise above
% 1 Hz is not reduced); their spectra differ from the ECG spectrum only below about 1 Hz. The
% frequency response of the AR(12) model is a smooth lowpass that follows the overall slope of the
% ECG spectrum, not its individual peaks. Try a smaller factor than 50 (the outputs then follow more
% of the ECG itself) or another model order `p`. The amplitude unit of the
% record is not documented (a.u.).

clear
close all
clc

%% Data and the AR model
% A single-lead ECG (1 kHz); an AR(12) model is fitted by least squares (the linear prediction of each
% sample from the 12 previous ones), and the variance of the prediction error is the process noise
% variance.
rec = load('ecg_0001.mat');
x = rec.data;
fs = rec.fs;

% AR(p) model by least squares: x(n) = -a(2) x(n-1) - ... - a(p+1) x(n-p) + w(n)
p = 12;
X = zeros(length(x) - p, p);
for k = 1 : p
    X(:, k) = x(p - k + 1 : end - k)';
end
coef = X \ x(p + 1 : end)';
a = [1, -coef'];
beta = mean((x(p + 1 : end)' - X*coef).^2); % the noise variance

%% Kalman filter and smoother
% The observation noise variance is set from the power of the signal outside the 4-25 Hz band.
b = 1;
gamma = 1.0;
wlen = round(fs*.250);

% outputs 2 and 3 are the Kalman filter and smoother (output 1 is the prediction)
[~, y1f, y1s] = arma_filter_kalman(x, b, a, beta, 50*var(x - bp_filter_dft(x, 4/fs, 25/fs)), gamma, wlen, 'observer');

%% The baseline estimates
% What to look for: a 3-s window of the ECG with the outputs of the Kalman filter (causal) and smoother
% (non-causal). Both follow the slow baseline of the ECG, under the beats; the filter lags behind the
% baseline, the smoother does not.
t = (0 : length(x) - 1)/fs;
w3 = t >= 5.0 & t < 8.0;
figure('Units', 'inches', 'Position', [1 1 14 4.4]);
plot(t(w3), x(w3), 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0);
hold on;
plot(t(w3), y1f(w3), 'r', 'LineWidth', 1.8);
plot(t(w3), y1s(w3), 'k--', 'LineWidth', 1.8);
xlabel('time (s)');
ylabel('ECG (a.u.)');
title('The filter and smoother outputs are baseline estimates');
legend('ECG', 'Kalman filter output', 'Kalman smoother output', 'Location', 'northeastoutside');
grid on;

%% The corrected ECG
% What to look for: the ECG minus each output, over the same 3 s, with the original ECG. The baseline is
% removed and the ECG waves are unchanged: the high-frequency noise of the beats is still there.
figure('Units', 'inches', 'Position', [1 1 14 5.6]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(t(w3), x(w3), 'Color', [0.4 0.4 0.4], 'LineWidth', 1.0);
title('ECG');
ylabel('ECG (a.u.)');
grid on;
ax2 = nexttile;
plot(t(w3), x(w3) - y1f(w3), 'r', 'LineWidth', 1.0);
hold on;
plot(t(w3), x(w3) - y1s(w3), 'k--', 'LineWidth', 1.0);
title('Baseline-corrected ECG');
ylabel('ECG (a.u.)');
xlabel('time (s)');
legend('ECG minus the filter output', 'ECG minus the smoother output', 'Location', 'northeastoutside');
grid on;
linkaxes([ax1, ax2]);
title(tl, 'Subtracting the outputs removes the baseline, not the noise');

%% Spectra
% Welch power spectral densities (1024-sample Hamming windows, about 1 Hz resolution at 1 kHz, 50 % overlap)
% on a logarithmic frequency axis, in dB of a.u.$^2$/Hz.
%
% What to look for: the three spectra coincide above about 1-2 Hz; they differ only in the lowest bins, where
% the baseline was removed.
figure('Units', 'inches', 'Position', [1 1 14 4.6]);
sigs = {x, x - y1f, x - y1s};
cols = {[0.4 0.4 0.4], 'r', 'k'};
lws = [2.0, 1.0, 1.0];
for k = 1 : 3
    [pp, f] = pwelch(sigs{k}, hamming(1024), 512, 1024, fs);
    semilogx(f(2:end), 10*log10(pp(2:end)), 'Color', cols{k}, 'LineWidth', lws(k));
    hold on;
end
xlabel('frequency (Hz)');
ylabel('PSD (dB re 1 a.u.^2/Hz)');
title('Only the lowest frequencies change: the outputs are baseline estimates');
legend('ECG', 'ECG minus the filter output', 'ECG minus the smoother output', 'Location', 'southwest');
grid on;

%% The AR model and the ECG spectrum
% The power spectrum of the AR model, $\beta |b / A(e^{j\omega})|^2$ with $\beta$ the prediction error
% variance (the PSD of the model in a.u.$^2$/Hz is that divided by `fs`), against the Welch PSD of the ECG.
%
% What to look for: with 12 poles at 1 kHz the model spectrum is a smooth lowpass that follows the overall
% slope of the ECG spectrum; the details of the ECG spectrum (its harmonics of the heart rate) are not
% modelled.
[h, w] = freqz(b, a, 1024, fs);
[pp, f] = pwelch(x, hamming(1024), 512, 1024, fs);
figure('Units', 'inches', 'Position', [1 1 14 4.6]);
semilogx(f(2:end), 10*log10(pp(2:end)), 'Color', [0.4 0.4 0.4], 'LineWidth', 1.5);
hold on;
semilogx(w(2:end), 10*log10(beta*abs(h(2:end)).^2/fs), 'LineWidth', 2);
xlabel('frequency (Hz)');
ylabel('PSD (dB re 1 a.u.^2/Hz)');
title(sprintf('The AR(%d) model follows the overall slope of the ECG spectrum, not its peaks', p));
legend('ECG (Welch)', sprintf('AR(%d) model', p), 'Location', 'southwest');
grid on;
