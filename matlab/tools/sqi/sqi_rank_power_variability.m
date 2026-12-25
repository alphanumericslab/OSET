function [values, ranking] = sqi_rank_power_variability(x, winLen)
% sqi_rank_power_variability - Channel ranking by the variability of the local power.
%
%   The local power of each channel is the centred moving average of x^2
%   over winLen samples (movmean); the index is its variance over the
%   record. With a window shorter than a beat, a channel carrying the ECG
%   has its power concentrated in the QRS complexes, hence a strongly
%   fluctuating local power and a large index, whereas stationary noise
%   gives a nearly constant local power. Channels are ranked by decreasing
%   index (best first). The index scales with the fourth power of the
%   channel amplitude, so the channels should have a common scale (e.g. the
%   normalized components of an ICA such as JADE).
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
%   values: Index values of the channels, sorted (best first; 1 x channels):
%       the variance of the local power, in (units of x)^4.
%   ranking: Channel numbers in the same order (1 x channels).
%
% Revision History:
%   2020: First release
%   2026: Renamed from SQI5 (snake_case); SQI5 remains as a deprecated
%       wrapper.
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

% Ranking (descending)
[values, ranking] = sort(ind, 'descend');
end
