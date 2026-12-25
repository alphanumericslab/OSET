function [index, rank, y] = sqi_power_fluctuation(x, w, varargin)
% sqi_power_fluctuation - Signal quality index based on the fluctuation of the signal power over a sliding window.
%
%   The power envelope of each channel is y = sqrt of the causal moving
%   average of x^2 over w samples (the local RMS, delayed by about w/2
%   samples). The index is 100 std(y) / sqrt(sum(x.^2)), the fluctuation of
%   the local RMS relative to the total energy of the channel. Transient
%   bursts (motion artifact, electrode pops, intermittent contact) make the
%   envelope fluctuate and raise the index, while a stationary channel has a
%   nearly constant envelope when w spans at least one beat. The
%   normalization by the energy (not the RMS) makes the index scale as one
%   over the square root of the record length, so channels are compared on
%   records of equal length. The channels are then ranked by the index.
%
% Syntax:
%   [index, rank, y] = sqi_power_fluctuation(x, w)
%   [index, rank, y] = sqi_power_fluctuation(x, w, ranking_mode, plot_mode)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit).
%   w: Sliding window length (samples; rounded to an integer).
%   ranking_mode (optional): Sorting order of the ranking ('ascend' or
%      'descend'). Default: 'ascend'
%   plot_mode (optional): Plot each channel with its power envelope (0 or 1).
%      Default: 0
%
% Outputs:
%   index: Signal quality index of each channel (channels x 1; dimensionless,
%      x 100): 100*std(y)/sqrt(sum(x.^2)), the SD of the local RMS over the
%      root total energy, so it scales with 1/sqrt(number of samples).
%   rank: Channel numbers sorted by index in ranking_mode order
%      (channels x 1).
%   y: Power envelope (local RMS) of each channel (channels x samples; units
%      of x).
%
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version ChannelIndex2 and added sorting mode
%
% Authors:
%   Reza Sameni, 2008-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check for sorting mode argument
if nargin > 2 && ~isempty(varargin{1})
    ranking_mode = varargin{1};
    if ~isequal(ranking_mode, 'ascend') && ~isequal(ranking_mode, 'descend')
        error('Undefined ranking mode. Please use ''ascend'' or ''descend''.');
    end
else
    ranking_mode = 'ascend';
end

% Check for plot SQI flag argument
if nargin > 3 && ~isempty(varargin{2})
    plot_sqi = varargin{2};
    if ~isequal(plot_sqi, 1) && ~isequal(plot_sqi, 0)
        error('plot_sqi flag may only be 0 or 1.');
    end
else
    plot_sqi = 0;
end

L1 = size(x, 1);

wlen = round(w);
y = zeros(size(x));
index = zeros(L1, 1);
for i = 1:L1
    % Local RMS: causal moving average of the instantaneous power over wlen
    % samples (the first wlen - 1 samples ramp up from a zero initial state)
    channel_power = x(i, :) .^ 2;
    y(i, :) = sqrt(filter(ones(1, wlen), wlen, channel_power));
    % Fluctuation of the local RMS, relative to the total channel energy
    index(i) = 100 * std(y(i, :)) / sqrt(sum(channel_power));

    if plot_sqi
        figure;
        plot(x(i, :));
        hold on;
        plot(y(i, :), 'r');
        grid;
    end
end

% Rank the channels by their index
[~, rank] = sort(index, ranking_mode);
