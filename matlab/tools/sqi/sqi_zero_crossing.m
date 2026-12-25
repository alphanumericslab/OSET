function [index, rank] = sqi_zero_crossing(x, varargin)
% sqi_zero_crossing - Signal quality index based on the percentage of zero-crossings.
%
%   For each channel (by default after its mean is removed), the index is
%   the percentage of consecutive sample pairs whose product is not positive,
%   x(n) x(n+1) <= 0, i.e. the zero-crossing rate over the L2 - 1 pairs. A
%   sample exactly at zero counts in both pairs that include it. The ECG
%   crosses its mean only a few times per beat, while broadband noise
%   (muscle artifact, high-frequency interference) crosses it at a rate set
%   by its bandwidth: a high zero-crossing rate flags a noisy channel. The
%   channels are then ranked by the index.
%
% Syntax:
%   [index, rank] = sqi_zero_crossing(x)
%   [index, rank] = sqi_zero_crossing(x, remove_mean, ranking_mode)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit: the index
%       does not depend on it).
%   remove_mean (optional): Remove the mean of each channel before counting
%      (0 or 1). Default: 1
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
%   2023: Renamed from deprecated version ChannelIndex5 and added sorting mode
%
% Authors:
%   Reza Sameni, 2008-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check for remove_mean flag argument
if nargin > 1 && ~isempty(varargin{1})
    remove_mean = varargin{1};
    if ~isequal(remove_mean, 0) && ~isequal(remove_mean, 1)
        error('''remove_mean'' should be 0 or 1');
    end
else
    remove_mean = 1;
end

% Check for sorting mode argument
if nargin > 2 && ~isempty(varargin{2})
    ranking_mode = varargin{2};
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
    if remove_mean
        x(i, :) = x(i, :) - mean(x(i, :));
    end
    % A non-positive product of consecutive samples marks a sign change (or a
    % zero sample); the rate is over the L2 - 1 sample pairs
    sgn = x(i, 1:end-1) .* x(i, 2:end);
    I = find(sgn <= 0);
    index(i) = 100 * length(I) / (L2 - 1);
end

% Rank the channels by their index
[~, rank] = sort(index, ranking_mode);
