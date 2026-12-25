function [x, r] = ecg_like(fs, seconds, hr)
% ecg_like - Gaussian-kernel ECG-like pulse train with known R-peaks (1-based).
%   Shared by the unit tests (mirror of python/tests/unit/_signals.py).
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

rng(0);
n = fs * seconds;
t = 1 : n;
r = (round(0.3*fs) + 1) : floor(fs/hr) : (n - round(0.3*fs));
x = zeros(1, n);
for k = r
    x = x + exp(-0.5 * ((t - k) / (0.01*fs)).^2);
end
x = x + 0.01 * randn(1, n);
end
