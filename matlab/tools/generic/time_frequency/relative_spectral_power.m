function ratios = relative_spectral_power(x, fs, freqs, Q_factor)
% relative_spectral_power - Fraction of the power of each channel concentrated in narrow bands around given frequencies.
%
%   ratios = relative_spectral_power(x, fs, freqs, Q_factor) measures, for each channel
%   and each frequency freqs(k), the power of the signal in a narrow band around freqs(k)
%   relative to the total channel power. The narrow-band component is obtained as the
%   residual of a notch filter: x is notch-filtered at freqs(k) with quality factor
%   Q_factor(k) (bandwidth freqs(k)/Q_factor(k)), applied forward and backward
%   (zero-phase, filtfilt), and the difference x - notch(x) keeps only the band that the
%   notch removed (frequency response 1 - |H_notch|^2). The ratio is
%   sum(residual.^2)/sum(x.^2) per channel. A typical use is quantifying powerline
%   interference (50/60 Hz and harmonics) in ECG or EEG recordings.
%
% Syntax:
%   ratios = relative_spectral_power(x, fs, freqs, Q_factor)
%
% Inputs:
%   x: multichannel input signal (channels x samples); a vector (row or column) is
%       one channel
%   fs: sampling frequency (Hz)
%   freqs: vector of N frequencies (Hz, 0 < freqs < fs/2) at which the relative powers
%       are calculated
%   Q_factor: quality factor(s) of the notch filters (bandwidth = frequency/Q); a scalar
%       is used for all frequencies, otherwise a vector of N values
%
% Outputs:
%   ratios: relative power of each band to the total channel power (channels x N),
%       normally between 0 and 1 (dimensionless)
%
% Requirements:
%   Signal Processing Toolbox (filtfilt)
%   DSP System Toolbox (iirnotch)
%
% Notes:
%   - The bands are measured separately for each frequency and may overlap, so the sum
%     of the ratios over frequencies can exceed 1.
%   - Because of the forward-backward filtering, the effective band is narrower than the
%     -3 dB bandwidth freqs(k)/Q_factor(k) of the single notch.
%   - A higher Q_factor gives a narrower band, which isolates a line component (e.g.
%     mains) better from the broadband biosignal around it but needs a longer record for
%     the filter transients to decay.
%
% Revision History:
%   2022: First release
%   2023: Renamed from deprecated version RelativeSpectralPower()
%   2026 (v5.1.0): A column vector is one channel (it was read as N channels of one
%       sample, which the zero-phase filter rejects)
%
% Authors:
%   Reza Sameni, 2022-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if iscolumn(x) && ~isscalar(x)
    x = x.'; % a column vector is one channel
end
if isscalar(Q_factor)
    Q_factor = repmat(Q_factor, 1, length(freqs));
end

ratios = zeros(size(x, 1), length(freqs));
x_power = sum(x.^2, 2); % Total energy of each channel
for k = 1 : length(freqs)
    % Second-order notch at freqs(k); iirnotch takes the frequency and the -3 dB bandwidth
    % normalized by the Nyquist frequency
    W = freqs(k) / (fs / 2);
    BW = W / Q_factor(k); % Bandwidth = frequency / Q
    [b, a] = iirnotch(W, BW);
    % Zero-phase notch filtering along time (rows are channels)
    x_mains_cancelled = filtfilt(b, a, x')';
    % The notch residual is the narrow-band component around freqs(k)
    x_mains = x - x_mains_cancelled;
    x_mains_power = sum(x_mains.^2, 2);
    ratios(:, k) = x_mains_power ./ x_power; % Band energy over total energy, per channel
end
