function [values, ranking] = sqi_rank_power_variability(x, winLen)
% sqi_rank_power_variability - Channel ranking by the variability of the local power.
%
%   The local power of each channel is the centered moving average of x^2
%   over winLen samples (movmean); the index is its variance over the
%   record. With a window shorter than a beat, a channel carrying the ECG
%   has its power concentrated in the QRS complexes, hence a strongly
%   fluctuating local power and a large index, whereas stationary noise
%   gives a nearly constant local power. Channels are ranked by decreasing
%   index (best first). The index scales with the fourth power of the
%   channel amplitude, so the channels should have a common scale (e.g. the
%   normalized components of an ICA such as JADE). A channel whose index is
%   undefined (a channel without energy, i.e. all zeros, or containing a NaN
%   sample) gets NaN and is ranked last.
%
% Syntax:
%   [values, ranking] = sqi_rank_power_variability(x, winLen)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit, the same
%       for all channels).
%   winLen: Moving average window length (samples).
%
% Outputs:
%   values: Index values of the channels, sorted (best first, NaN last; 1 x channels):
%       the variance of the local power, in (units of x)^4.
%   ranking: Channel numbers in the same order (1 x channels).
%
% Revision History:
%   2020: First release
%   2026: Renamed from SQI5 (snake_case); SQI5 remains as a deprecated
%       wrapper.
%   2026 (v5.1.0): A channel without energy (all zeros) or with a NaN sample
%       gets the index NaN and is ranked last (the NaN index was ranked
%       first)
%
% Authors:
%   Fahimeh Jamshidian Tehrani, 2020
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[CH, ~] = size(x);
ind = zeros(1, CH);
% Variance of the local power of each channel
for ch = 1 : CH
    ind(ch) = var(movmean(x(ch, :).^2, winLen));
end
% A dead channel (no energy) or a NaN sample: the index is undefined
ind(~(sum(x.^2, 2) > 0)) = NaN;

% Ranking (descending; a NaN index is ranked last)
[values, ranking] = sort(ind, 'descend', 'MissingPlacement', 'last');
end
