function [index, rank] = sqi_saturation_detector(x, varargin)
% sqi_saturation_detector - Signal quality index based on saturation detection.
%
%   A channel clipped by the amplifier or the analog-to-digital converter
%   piles its samples up at the rail values, which puts more samples in the
%   outermost bins of its amplitude histogram than a smooth distribution
%   would. For each channel, the histogram of the samples is computed over
%   bins equal-width bins (histcounts). If the count of the first bin
%   exceeds the median count of the next edge_bins_to_average bins, or the
%   count of the last bin exceeds the median of the edge_bins_to_average
%   bins before it, the index is the percentage of samples in the first and
%   last bins together; otherwise it is 0. The channels are then ranked by
%   the index (0 = no saturation detected).
%
% Syntax:
%   [index, rank] = sqi_saturation_detector(x)
%   [index, rank] = sqi_saturation_detector(x, bins, ranking_mode, edge_bins_to_average)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit: the index
%       does not depend on it).
%   bins (optional): Number of histogram bins. Default: min(100, samples)
%   ranking_mode (optional): Sorting order of the ranking ('ascend' or
%      'descend'). Default: 'ascend'
%   edge_bins_to_average (optional): Number of bins next to each edge bin
%      (excluding the edge bin itself) whose median count is the reference.
%      Default: 5
%
% Outputs:
%   index: Signal quality index of each channel (channels x 1, percent; 0
%      when no saturation is detected).
%   rank: Channel numbers sorted by index in ranking_mode order
%      (channels x 1).
%
% Example:
%   % Unsaturated Gaussian noise: 0 or a few hundredths of a percent (a
%   % sparse tail can trip the test with one or two samples)
%   [index, rank] = sqi_saturation_detector(randn(10, 10000))
%   % Clipped at +1: about 17%, the 16% of samples clipped at 1 plus the
%   % samples just below 1 that share the last bin
%   [index, rank] = sqi_saturation_detector(min(randn(10, 10000), 1))
%
% Revision History:
%   2023: First release
%
% Authors:
%   Reza Sameni, 2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check for number of bins
if nargin > 1 && ~isempty(varargin{1})
    bins = varargin{1};
else
    bins = min(100, size(x, 2));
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

% Check for the number of edge bins to average (excluding the first and
%   last)
if nargin > 3 && ~isempty(varargin{3})
    edge_bins_to_average = varargin{3};
else
    edge_bins_to_average = 5;
end


L1 = size(x, 1);
L2 = size(x, 2);

index = zeros(L1, 1);
for i = 1 : L1
    [counts, ~] = histcounts(x(i, :), bins);
    % Saturation piles samples up in an edge bin: compare each edge bin with
    % the median of its edge_bins_to_average inner neighbours
    if counts(1) > median(counts(2 : 1 + edge_bins_to_average)) ...
            || counts(end) > median(counts(end - edge_bins_to_average : end - 1))
        % Index: percentage of samples in the two edge bins
        index(i) = 100 * (counts(1) + counts(end)) / L2;
    end
end

% Rank the channels by their index
[~, rank] = sort(index, ranking_mode);
