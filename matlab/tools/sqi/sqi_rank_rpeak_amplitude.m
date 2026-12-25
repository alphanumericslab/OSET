function [values, ranking] = sqi_rank_rpeak_amplitude(x, peaks)
% sqi_rank_rpeak_amplitude - Channel ranking by R-peak amplitude constancy: variance of the
%   amplitudes at the R-peaks.
%
%   The index of each channel is the variance of its samples at its own
%   R peaks. In a channel dominated by the ECG the R-peak amplitude is
%   nearly constant from beat to beat, whereas noise, artifacts and false
%   or missed detections make it vary. Channels are ranked by increasing
%   index (best first). The variance is in squared signal units, so the
%   channels should have a common scale (e.g. the normalized components of
%   an ICA such as JADE). A channel with fewer than two R peaks has the
%   index NaN (the sample variance needs two values) and is ranked last.
%
% Syntax:
%   [values, ranking] = sqi_rank_rpeak_amplitude(x, peaks)
%
% Inputs:
%   x: Multichannel signal (channels x samples), in any amplitude unit
%      common to all channels.
%   peaks: Cell array with the R-peak impulse train of each channel (one
%       cell per channel; nonzero samples are R peaks).
%
% Outputs:
%   values: Index values of the channels, in squared units of x, sorted
%      (best first, NaN last; 1 x channels).
%   ranking: Channel numbers in the same order (1 x channels).
%
% Revision History:
%   2020: First release
%   2026: Renamed from SQI2 (snake_case); SQI2 remains as a deprecated
%       wrapper.
%   2026: A channel with fewer than two R peaks has the index NaN and is
%       ranked last (a single peak gave the variance 0, ranked first)
%
% Authors:
%   Fahimeh Jamshidian Tehrani, 2020
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[CH, ~] = size(x);
ind = zeros(1, CH);
% Variance of the samples of each channel at its own R peaks (NaN for
% fewer than two peaks: the sample variance needs two values)
for ch = 1 : CH
    if nnz(peaks{ch}) < 2
        ind(ch) = NaN;
    else
        ind(ch) = var(x(ch, find(peaks{ch}))); %#ok<FNDSB>
    end
end

% Ranking (ascending)
[values, ranking] = sort(ind);
end
