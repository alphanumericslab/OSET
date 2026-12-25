function [f, pxx] = scipy_welch(x, fs, nperseg, noverlap, nfft)
% scipy_welch - Welch power spectral density with scipy.signal.welch defaults.
%
%   Power spectral density of each row of x by Welch's method, as
%   scipy.signal.welch with its defaults: periodic Hann window of nperseg
%   samples, noverlap = floor(nperseg / 2), segments without padding (the
%   tail that does not fill a segment is dropped), mean removed from each
%   segment (detrend='constant'), one-sided 'density' scaling (the
%   periodogram of each segment times 1 / (fs * sum(win.^2)), doubled
%   except at 0 Hz and Nyquist) and the mean over the segments. A nperseg
%   longer than the signal is cut to the signal length (scipy warns).
%   MATLAB's pwelch uses another default window and overlap. The values
%   match scipy's to rounding (the FFT, the periodogram and the average
%   are not computed in scipy's order, so the last bits may differ).
%   Typical use: spectra of ECG, EEG or heart-rate series, e.g. the power
%   in physiological bands.
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls scipy directly).
%
% Syntax:
%   [f, pxx] = scipy_welch(x, fs)
%   [f, pxx] = scipy_welch(x, fs, nperseg, noverlap, nfft)
%
% Inputs:
%   x: Real signal, channels x samples (a vector of either orientation is
%       one channel). Any amplitude unit.
%   fs: Sampling frequency (Hz, any positive float; required: no default,
%       unlike scipy's fs = 1.0).
%   nperseg (optional): Segment length in samples. Default 256 (scipy).
%   noverlap (optional): Overlap in samples, < nperseg. Default
%       floor(nperseg / 2).
%   nfft (optional): FFT length, >= nperseg. Default nperseg.
%
% Outputs:
%   f: Frequencies (Hz), 1 x (floor(nfft / 2) + 1) row.
%   pxx: Power spectral density, channels x numel(f) ((units of x)^2 / Hz).
%
% Example:
%   % PSD of an ECG lead at 500 Hz with 2 s segments (0.5 Hz resolution)
%   fs = 500; ecg = randn(1, 30 * fs);
%   [f, pxx] = scipy_welch(ecg, fs, 2 * fs);
%
% References:
%   scipy.signal.welch: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.welch.html
%   Welch P. The use of fast Fourier transform for the estimation of power
%   spectra. IEEE Trans Audio Electroacoust. 1967;15(2):70-73, doi:10.1109/TAU.1967.1161901.
%
% Revision History:
%   2026: Shared numpy/scipy compatibility helper for the MATLAB ports
%       (ecg-diagnosis project).
%   2026: fs is required (it defaulted to 1.0, as scipy); every caller
%       passes fs in Hz.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2 || isempty(fs)
    error('scipy_welch:fs', 'fs (the sampling frequency, in Hz) is required');
end
if nargin < 3, nperseg = []; end
if nargin < 4, noverlap = []; end
if nargin < 5, nfft = []; end
if ~isnumeric(x) || ~isreal(x) || ~ismatrix(x) || isempty(x)
    error('scipy_welch:x', 'x must be a non-empty real vector or matrix (channels x samples)');
end
if ~isscalar(fs) || ~(fs > 0)
    error('scipy_welch:fs', 'fs must be a positive scalar');
end
x = double(x);
if isvector(x)
    x = x(:).';
end
N = size(x, 2);
if isempty(nperseg)
    nperseg = 256;
end
nperseg = fix(double(nperseg));
if nperseg < 1
    error('scipy_welch:nperseg', 'nperseg must be a positive integer');
end
if nperseg > N
    nperseg = N;                  % scipy: warning, nperseg = input length
end
if isempty(nfft)
    nfft = nperseg;
elseif nfft < nperseg
    error('scipy_welch:nfft', 'nfft must be greater than or equal to nperseg.');
end
nfft = fix(double(nfft));
if isempty(noverlap)
    noverlap = floor(nperseg / 2);
end
noverlap = fix(double(noverlap));
if noverlap >= nperseg
    error('scipy_welch:noverlap', 'noverlap must be less than nperseg.');
end
% periodic Hann window (scipy get_window('hann', nperseg)): general_cosine on M + 1 points
fac = np_linspace(-pi, pi, nperseg + 1);
win = 0.5 + 0.5 * cos(fac);
win = win(1 : nperseg);
% Segments of nperseg samples every step samples; the tail is dropped.
step = nperseg - noverlap;
nseg = floor((N - noverlap) / step);
nf = floor(nfft / 2) + 1;
scale = 1.0 / (fs * sum(win .* win));
P = zeros(size(x, 1), nf, nseg);
% Periodogram of each mean-removed, windowed segment, scaled to a
% one-sided density (all bins doubled but 0 Hz and, for even nfft, Nyquist).
for s = 1 : nseg
    seg = x(:, (s - 1) * step + (1 : nperseg));
    seg = (seg - mean(seg, 2)) .* win;
    X = fft(seg, nfft, 2);
    X = X(:, 1 : nf);
    Ps = (real(X) .* real(X) + imag(X) .* imag(X)) * scale;
    if mod(nfft, 2)
        Ps(:, 2 : end) = Ps(:, 2 : end) * 2;
    else
        Ps(:, 2 : end - 1) = Ps(:, 2 : end - 1) * 2;
    end
    P(:, :, s) = Ps;
end
pxx = mean(P, 3);
f = (0 : nf - 1) * (1.0 / (nfft * (1.0 / fs)));   % scipy.fft.rfftfreq(nfft, 1 / fs)
end
