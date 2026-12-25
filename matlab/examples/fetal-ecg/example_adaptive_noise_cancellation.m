% example_adaptive_noise_cancellation - Adaptive noise cancellation (LMS) of 50
%   Hz and 60 Hz hum with sine/cosine references.
%
% Revision History:
%   2004: First release (testANC)
%   2026: Renamed (snake_case). Python twin:
%       python/examples/fetal-ecg/example_adaptive_noise_cancellation.py
%   2026: Renamed from test_adaptive_noise_cancellation (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2004
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Adaptive noise cancellation (LMS) of 50 Hz and 60 Hz hum with sine/cosine references
% Powerline interference (50 or 60 Hz "hum") is a common noise of ECG recordings. When its
% frequency is known, it can be removed by an adaptive noise canceller: a reference signal at the
% hum frequency (a cosine and a sine, so that any phase can be represented) is weighted by an
% adaptive filter and subtracted from the noisy signal. The weights are updated by the least mean
% squares (LMS) rule $w \leftarrow w + \mu\, e(n)\, r(n)$, where $e(n)$ is the output (the error) and
% $r(n)$ the reference vector; the step size $\mu$ trades the convergence speed against the
% steady-state error.
%
% What to look for: the hum is removed after a short convergence period; the power spectral
% densities show the hum peak in the noisy signals and its removal. Try a larger step size `mu1`
% (faster convergence, but more distortion of the ECG) or a hum frequency that differs slightly
% from the reference frequency.

clear;
close all;
clc

% audio signals
% rec = load('speech_0001.mat'); data = rec.data;
% fs = rec.fs; % Sampling rate of speeches (s1 and s2) is 10kHz.

%% Signals
% The first channel of a maternal-fetal recording (DaISy database, 250 Hz), normalized to a peak
% absolute value of 1, with a 50 Hz hum (amplitude 0.9) or a 60 Hz hum (amplitude 0.8), of random
% phases. The two noisy signals ("50 Hz hum" and "60 Hz hum" below) are two copies of the same channel.
% fetal ECG signals
rec = load('fetal_ecg_0001.mat'); data = rec.data; fs = rec.fs;
s1 = data(1, :);
s2 = data(1, :);

s1 = s1(:).';   % row vector
s2 = s2(:).';   % row vector

s1 = s1 / max(abs(s1)); % normalization
s2 = s2 / max(abs(s2)); % normalization

A1 = 0.9; % Noise level
A2 = 0.8; % Noise level
f1 = 50; % Noise frequency 1 (Hz)
f2 = 60; % Noise frequency 2 (Hz)
mu1 = 0.01; % Adaptation factor
mu2 = 0.01; % Adaptation factor

n = 0:(length(s1)-1);

rand_phase1 = rand*2*pi;
noise1 = A1*cos(2*pi*f1*n/fs + rand_phase1);

rand_phase2 = rand*2*pi;
noise2 = A2*cos(2*pi*f2*n/fs + rand_phase2);

x1 = s1 + noise1; % Noisy speech signal f1 hum
x2 = s2 + noise2; % Noisy speech signal f2 hum

%% LMS noise cancellation
% Each canceller uses quadrature references (cosine and sine) at the hum frequency and two adaptive
% weights.
out1 = zeros(size(s1)); % Output vector 1
out2 = zeros(size(s2)); % Output vector 2

%   Noise cancelling channel 1
r1 = cos(2*pi*f1*n/fs);
r2 = sin(2*pi*f1*n/fs);
w = [1; 1];
for k = 1:length(s1)
    noise_estimated = w(1)*r1(k) + w(2)*r2(k);
    out1(k) = x1(k) - noise_estimated;
    w = w + mu1*out1(k)*[r1(k); r2(k)];
end

%   Noise cancelling channel 2
r1 = cos(2*pi*f2*n/fs);
r2 = sin(2*pi*f2*n/fs);
w = [1; 0];
for k = 1:length(s2)
    noise_estimated = w(1)*r1(k) + w(2)*r2(k);
    out2(k) = x2(k) - noise_estimated;
    w = w + mu2*out2(k)*[r1(k); r2(k)];
end

%% Results
% The noisy and denoised signals, and the power spectral densities of the original, noisy and
% denoised signals (second half of the record, after convergence).
% Display results
t = n/fs;
figure
hold on;
plot(t, x1);
plot(t, out1, 'r');
plot(t, s1, 'g');
grid
legend('Noisy', 'ANC Output', 'Original');
xlabel('time (s)');
ylabel('Amplitude (normalized)');
title('50 Hz hum');

figure
hold on;
plot(t, x2);
plot(t, out2, 'r');
plot(t, s2, 'g');
grid
legend('Noisy', 'ANC Output', 'Original');
xlabel('time (s)');
ylabel('Amplitude (normalized)');
title('60 Hz hum');

figure
pwelch(s1(end/2:end), hanning(1024), 0, 1024, fs); % 2026: psd was removed from MATLAB (same Hanning window, no overlap)
title('The original signal spectrum (50 Hz hum)');

figure
pwelch(x1(end/2:end), hanning(1024), 0, 1024, fs); % 2026: psd was removed from MATLAB (same Hanning window, no overlap)
title('The noisy signal spectrum (50 Hz hum)');

figure
pwelch(out1(end/2:end), hanning(1024), 0, 1024, fs); % 2026: psd was removed from MATLAB (same Hanning window, no overlap)
title('The denoised signal spectrum (50 Hz hum)');

figure
pwelch(s2(end/2:end), hanning(1024), 0, 1024, fs); % 2026: psd was removed from MATLAB (same Hanning window, no overlap)
title('The original signal spectrum (60 Hz hum)');

figure
pwelch(x2(end/2:end), hanning(1024), 0, 1024, fs); % 2026: psd was removed from MATLAB (same Hanning window, no overlap)
title('The noisy signal spectrum (60 Hz hum)');

figure
pwelch(out2(end/2:end), hanning(1024), 0, 1024, fs); % 2026: psd was removed from MATLAB (same Hanning window, no overlap)
title('The denoised signal spectrum (60 Hz hum)');
