function [values, ranking] = sqi_rank_spectral_energy(x, fs, band)
% sqi_rank_spectral_energy - Channel ranking by the energy ratio in the 1-70 Hz band.
%
%   Most of the energy of the ECG lies between about 1 and 70 Hz, while
%   baseline wander lies below and muscle noise and high-frequency
%   interference largely above. The index of a channel is the share of its
%   power (mean removed) that lies in that band, computed from the discrete
%   Fourier transform X(k) of the whole record, at the frequencies
%   f(k) = k*fs/N:
%       index = sum_{band(1) <= |f(k)| <= band(2)} |X(k)|^2 / sum_k |X(k)|^2,
%   where |f(k)| is the frequency folded to [0, fs/2]. By Parseval's
%   relation this is the power of the band-limited channel over its total
%   power, without the transients of a filter: it is between 0 and 1 and
%   does not depend on the record length beyond the frequency resolution
%   fs/N. The mean of each channel is removed first, so a constant offset
%   does not count as out-of-band power. Channels are ranked by decreasing
%   index; a channel whose index is undefined (a constant channel, e.g. all
%   zeros, or a channel containing a NaN sample) gets NaN and is ranked
%   last.
%
% Syntax:
%   [values, ranking] = sqi_rank_spectral_energy(x, fs)
%   [values, ranking] = sqi_rank_spectral_energy(x, fs, band)
%
% Inputs:
%   x: Multichannel signal (channels x samples), in any amplitude unit
%      (the index is a dimensionless power ratio); a vector is one channel
%      (any orientation).
%   fs: Sampling frequency (Hz).
%   band (optional): Band edges [low, high] (Hz), both included,
%      0 <= low < high. The upper edge is in effect capped at fs/2 (when
%      fs < 2*high the band extends to the Nyquist frequency).
%      Default: [1 70] (the ECG band).
%
% Outputs:
%   values: Index values of the channels (1 x channels; dimensionless, in
%      [0, 1]), sorted (best first; NaN last).
%   ranking: Channel numbers in the same order (1 x channels; best first).
%
% Revision History:
%   2020: First release
%   2026: Renamed from SQI4 (snake_case); SQI4 remains as a deprecated
%       wrapper.
%   2026: Channels with a NaN index (e.g. an all-zero channel, 0/0) are
%       ranked last (MATLAB sort 'descend' ranked them first)
%   2026 (v5.1.0): The band power share is computed from the DFT of the
%       mean-removed channel. It was the output/input power ratio of a
%       zero-phase Chebyshev type II bandpass of very high order, whose
%       edge transients dominated the index (values above 1, e.g. 2 to 4
%       for a 10 Hz sine, depending on the record length). The index is
%       now in [0, 1] and identical in MATLAB and Python; no toolbox is
%       needed; a vector is one channel; optional band (3rd input).
%
% Authors:
%   Fahimeh Jamshidian Tehrani, 2020
%   Reza Sameni, 2026: help and comments, DFT-based index
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(band)
    band = [1 70]; % ECG band (Hz)
end
if ~(isnumeric(band) && numel(band) == 2 && band(1) >= 0 && band(2) > band(1))
    error('sqi_rank_spectral_energy:band', 'band must be [low, high] in Hz, with 0 <= low < high.');
end
if ~(isnumeric(fs) && isscalar(fs) && fs > 0)
    error('sqi_rank_spectral_energy:fs', 'fs must be a positive scalar (Hz).');
end
if isvector(x)
    x = x(:).'; % one channel
end
x = double(x);
N = size(x, 2);

% A constant channel has no power once its mean is removed: its index is undefined (0/0)
flat = max(x, [], 2) == min(x, [], 2);

% Power spectrum of the mean-removed channels (the offset is not out-of-band power)
P = abs(fft(x - mean(x, 2), [], 2)).^2;

% Frequencies of the DFT bins folded to [0, fs/2], so that the band holds its positive and
% negative frequency bins
f = (0 : N - 1) * fs / N;
f = min(f, fs - f);
in_band = f >= band(1) & f <= band(2);

% Share of the channel power in the band (Parseval); at most 1 (rounding of the two sums)
ind = (sum(P(:, in_band), 2) ./ sum(P, 2)).';
ind(ind > 1) = 1; % (not min(ind, 1), which would turn the NaN of a channel with a NaN sample into 1)
ind(flat) = NaN;

% Ranking (descending; a NaN index, e.g. of a dead channel, is ranked last)
[values, ranking] = sort(ind, 'descend', 'MissingPlacement', 'last');
end
