function [index, rank] = sqi_level_crossing(x, th1, th2, varargin)
% sqi_level_crossing - Signal quality index based on the percentage of samples within the lower and upper thresholds.
%
%   For each channel, the index is the percentage of samples x with
%   th1 <= x <= th2 (bounds included). With thresholds set around the
%   expected amplitude range of the signal (e.g. a few standard deviations
%   or the physiological range of the ECG), a channel with spikes, clipping
%   or large baseline excursions has fewer samples inside the band; with
%   thresholds set around the isoelectric level, the index measures how much
%   of the record is close to the baseline. The channels are then ranked by
%   the index.
%
% Syntax:
%   [index, rank] = sqi_level_crossing(x, th1, th2)
%   [index, rank] = sqi_level_crossing(x, th1, th2, ranking_mode)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit, the unit of
%       th1 and th2).
%   th1: Lower threshold of each channel (channels x 1), in the unit of x.
%   th2: Upper threshold of each channel (channels x 1), in the unit of x.
%   ranking_mode (optional): Sorting order of the ranking ('ascend' or
%      'descend'). Default: 'ascend'
%
% Outputs:
%   index: Signal quality index of each channel (channels x 1, percent).
%   rank: Channel numbers sorted by index in ranking_mode order
%      (channels x 1).
%
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version ChannelIndex0 and added sorting mode
%
% Authors:
%   Reza Sameni, 2008-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check for sorting mode argument
if nargin > 3 && ~isempty(varargin{1})
    ranking_mode = varargin{1};
    if ~isequal(ranking_mode, 'ascend') && ~isequal(ranking_mode, 'descend')
        error('Undefined ranking mode. Please use ''ascend'' or ''descend''.');
    end
else
    ranking_mode = 'ascend';
end

L1 = size(x, 1);
L2 = size(x, 2);

index = zeros(L1, 1);
for i = 1:L1
    % Samples within [th1, th2] (bounds included), as a percentage of the record
    I = find(x(i, :) >= th1(i) & x(i, :) <= th2(i));
    index(i) = 100 * length(I) / L2;
end

% Rank the channels by their index
[~, rank] = sort(index, ranking_mode);
