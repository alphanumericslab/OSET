function [A, f0, bw, fskew, skew, kurt, f_hilbert, A_hilbert] = instantaneous_signal_params(signal, fs, wlen, window, th, varargin)
% instantaneous_signal_params - Sliding-window amplitude, spectral moments, skewness and kurtosis of a signal (causal or non-causal).
%
%   A short window slides over the signal one sample at a time. Each segment is
%   multiplied by the taper window and summarized by:
%     - its RMS amplitude A;
%     - the moments of its normalized energy spectrum: with P(k) = |X(k)|^2 on the DFT
%       bins f_k = k*fs/wlen, k = 0, ..., round(wlen/2) - 1, and the energy density
%       P(k)/mean(P), the mean frequency (spectral centroid) f0 = sum(f_k P(k))/sum(P),
%       the bandwidth bw (square root of the second central moment) and the frequency
%       skewness fskew (real cube root of the third central moment), all in Hz;
%     - the time-domain skewness and kurtosis of the windowed samples.
%   The frequency-domain features are computed only where A > th, to avoid noisy
%   estimates where the signal is too weak. In causal mode the value at sample i uses the
%   wlen samples ending at i (usable online); in non-causal mode the window is centered
%   on i. In addition, the Hilbert-transform (analytic signal) envelope and
%   instantaneous frequency of the whole signal are returned for comparison. Typical use:
%   tracking the dominant frequency and bandwidth of acoustic or vibrational biosignals
%   (e.g. heart or lung sounds) and of EMG-like bursts.
%
% Syntax:
%   [A, f0, bw, fskew, skew, kurt, f_hilbert, A_hilbert] = instantaneous_signal_params(signal, fs, wlen, window, th, flag)
%
% Inputs:
%   signal: input signal (vector, any orientation; any amplitude unit)
%   fs: sampling frequency (Hz)
%   wlen: sliding window length (samples)
%   window: taper window of length wlen applied to each segment before the parameter
%       calculation (vector, any orientation), e.g. hamming(wlen) or ones(1, wlen)
%   th: amplitude threshold on A (same units as signal); the frequency-domain features
%       are computed only where A > th (the RMS amplitude of the windowed segment
%       exceeds th). Set to 0 to compute them for every non-zero segment.
%   flag (optional): 0 for causal and 1 for non-causal calculation. Default = 0 (causal).
%       Any other value is an error.
%
% Outputs:
%   (all outputs are 1 x length(signal) row vectors)
%   A: instantaneous amplitude: RMS value of the windowed signal segment (the quantity
%       compared with th; units of signal)
%   f0: instantaneous (mean) frequency in Hz, the energy-density weighted mean of the DFT
%       bin frequencies of each window
%   bw: instantaneous bandwidth in Hz (energy-density weighted standard deviation of the
%       frequency)
%   fskew: instantaneous frequency skewness in Hz (real cube root of the energy-density
%       weighted third central moment of the frequency)
%   skew: instantaneous time-domain skewness of the windowed signal segment
%       (dimensionless)
%   kurt: instantaneous time-domain kurtosis of the windowed signal segment
%       (dimensionless; 3 for a Gaussian)
%   f_hilbert: instantaneous frequency (Hz) from the unwrapped phase of the analytic
%       signal (the first sample repeats the second; NaN for a one-sample signal, which
%       has no phase derivative)
%   A_hilbert: instantaneous amplitude (envelope) of the analytic signal (units of
%       signal)
%
% Requirements:
%   Signal Processing Toolbox (hilbert)
%   Statistics and Machine Learning Toolbox (skewness, kurtosis)
%
% Notes:
%   - Samples without a full window (the first wlen - 1 samples in causal mode, the first
%     ceil(wlen/2) - 1 and last floor(wlen/2) in non-causal mode) keep A = f0 = bw =
%     fskew = skew = 0 and kurt = 3; f0, bw and fskew are also 0 where A <= th.
%   - In non-causal mode the segment of sample i is i - ceil(wlen/2) + 1 : i +
%     floor(wlen/2), so for even wlen the window center is half a sample after i.
%   - skew and kurt are the biased (maximum-likelihood) estimates, as MATLAB skewness and
%     kurtosis with their default flag; kurtosis is not excess kurtosis.
%   - The frequency resolution is fs/wlen; the frequency moments use the bins below fs/2
%     (the Nyquist bin of an even window is excluded).
%
% Revision History:
%   2015: First release
%   2020: Added help
%   2023: Renamed from deprecated version InstParams()
%   2024: Added A_hilbert output
%   2026: Real cube root (nthroot) of the frequency skewness in the non-causal mode too
%       (power(x, 1/3) was complex for negative third moments); frequency axis
%       fs*(0:halfNFFT-1)/NFFT, the DFT bin frequencies (it was
%       (fs/2)*(0:halfNFFT-1)/halfNFFT, right only for even window lengths); a flag other
%       than 0 or 1 is an error (it returned zeros)
%   2026 (v5.1.0): A one-sample signal returns f_hilbert = NaN (one value, as the other
%       outputs): the phase derivative needs two samples (it was an indexing error; an
%       empty output in Python)
%
% Authors:
%   Reza Sameni, 2015-2024
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin > 5
    flag = varargin{1};
else
    flag = 0; % causal
end
if ~isscalar(flag) || ~(flag == 0 || flag == 1)
    error('instantaneous_signal_params:flag', 'flag must be 0 (causal) or 1 (non-causal)');
end

% Row vectors (any input orientation)
signal = signal(:)';
window = window(:)';

A = zeros(size(signal));
f0 = zeros(size(signal));

% Analytic signal of the whole record: envelope and instantaneous frequency from the phase
% derivative (the first difference is repeated to keep the signal length)
h = hilbert(signal);
A_hilbert = abs(h);
f_hilbert = fs * diff(unwrap(angle(h))) / (2 * pi);
if isscalar(signal)
    f_hilbert = NaN; % one sample has no phase derivative; every output has the signal length
else
    f_hilbert = [f_hilbert(1 : min(1, end)) f_hilbert];
end

bw = zeros(size(signal));
fskew = zeros(size(signal));
skew = zeros(size(signal));
kurt = zeros(size(signal)) + 3; % Gaussian value where no full window is available
N = length(signal); % Signal length

if flag == 0 % Causal
    % The window ends at sample i (past samples only)
    for i = wlen : N
        x = signal(i - wlen + 1 : i);
        x = window .* x; % Windowing
        % Energy spectrum on the bins below fs/2, normalized to a unit-mean density so that
        % mean(f .* density) is the energy-weighted mean frequency
        NFFT = length(x);
        halfNFFT = round(NFFT / 2);
        X = fft(x, NFFT);
        XX = abs(X(1:halfNFFT)).^2;
        X_energy_density = XX / mean(XX);
        f = fs * (0 : halfNFFT - 1) / NFFT; % DFT bin frequencies
        % Time-domain features of the windowed segment
        A(i) = sqrt(mean(abs(x).^2));
        skew(i) = skewness(x);
        kurt(i) = kurtosis(x);
        % Compute the spectral moments only when the RMS amplitude of the windowed segment exceeds th
        if A(i) > th
            f0(i) = mean(f .* X_energy_density); % Instantaneous frequency using energy density weighting
            bw(i) = sqrt(mean((f - f0(i)).^2 .* X_energy_density)); % Instantaneous bandwidth using energy density weighting
            fskew(i) = nthroot(mean((f - f0(i)).^3 .* X_energy_density), 3); % Instantaneous frequency skewness using energy density weighting (real cube root keeps the sign)
        end
    end

elseif flag == 1 % Non-causal
    % The window is centered on sample i (half a sample later for even wlen); same features
    for i = ceil(wlen / 2) : N - floor(wlen / 2)
        x = signal(i - ceil(wlen / 2) + 1 : i + floor(wlen / 2));
        x = window .* x; % Windowing
        % Energy spectrum on the bins below fs/2, normalized to a unit-mean density so that
        % mean(f .* density) is the energy-weighted mean frequency
        NFFT = length(x);
        halfNFFT = round(NFFT / 2);
        X = fft(x, NFFT);
        XX = abs(X(1:halfNFFT)).^2;
        X_energy_density = XX / mean(XX);
        f = fs * (0 : halfNFFT - 1) / NFFT; % DFT bin frequencies
        % Time-domain features of the windowed segment
        A(i) = sqrt(mean(abs(x).^2));
        skew(i) = skewness(x);
        kurt(i) = kurtosis(x);
        % Compute the spectral moments only when the RMS amplitude of the windowed segment exceeds th
        if A(i) > th
            f0(i) = mean(f .* X_energy_density); % Instantaneous frequency using energy density weighting
            bw(i) = sqrt(mean((f - f0(i)).^2 .* X_energy_density)); % Instantaneous bandwidth using energy density weighting
            fskew(i) = nthroot(mean((f - f0(i)).^3 .* X_energy_density), 3); % Instantaneous frequency skewness using energy density weighting (real cube root keeps the sign)
        end
    end
end
