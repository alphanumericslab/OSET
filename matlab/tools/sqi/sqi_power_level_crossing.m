function [index, rank, yy] = sqi_power_level_crossing(x, w, th, varargin)
% sqi_power_level_crossing - Signal quality index: number of level crossings of the power envelope
%   of each channel.
%
%   The power envelope of each channel is the square root of the moving
%   average of x^2 over w samples (a causal rectangular window). It is
%   offset by th times its maximum, and the index counts the sign changes of
%   the offset envelope, i.e. the times the envelope crosses the level
%   th*max (a product of consecutive samples <= 0, so a sample exactly on the
%   level counts). With a window shorter than a beat, a clean ECG channel
%   crosses the level about twice per beat, at each QRS complex; noise,
%   artifacts and spurious peaks change that count, and a single large
%   artifact that sets the maximum lowers it. With normalize = 1 the count
%   is given as a percentage of the number of samples, so that segments of
%   different lengths compare.
%
% Syntax:
%   [index, rank, yy] = sqi_power_level_crossing(x, w, th)
%   [index, rank, yy] = sqi_power_level_crossing(x, w, th, ranking_mode, normalize)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit).
%   w: Moving average window of the power envelope (samples; rounded to an
%       integer).
%   th: Crossing level, as a fraction (dimensionless) of the maximum of the
%       power envelope (the local RMS), e.g. 0.5.
%   ranking_mode (optional): 'ascend' or 'descend' order of rank.
%       Default: 'ascend'.
%   normalize (optional): 1 to return the crossings as a percentage of the
%       samples, 0 to return their number. Default: 1.
%
% Outputs:
%   index: Level crossings of each channel (channels x 1; percent of the
%       samples, or count).
%   rank: Channel numbers sorted by index in ranking_mode (channels x 1).
%   yy: Power envelopes (local RMS, the square root of the moving average of
%       x.^2) offset by the level (channels x samples; units of x).
%
% Revision History:
%   2008: First release
%   2023: Replaced deprecated version ChannelIndex7
%   2026: Documented; th is a fraction of the envelope maximum (the help
%       said a percentage)
%
% Authors:
%   Reza Sameni, 2008-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check if optional arguments are provided, otherwise set default values
if nargin > 3 && ~isempty(varargin{1})
    ranking_mode = varargin{1};
    if ~isequal(ranking_mode, 'ascend') && ~isequal(ranking_mode, 'descend')
        error('Undefined ranking mode. Use ''ascend'' or ''descend''.');
    end
else
    ranking_mode = 'ascend';
end

if nargin > 4 && ~isempty(varargin{2})
    normalize = varargin{2};
else
    normalize = 1;
end

L1 = size(x, 1);
L2 = size(x, 2);

yy = zeros(size(x));
index = zeros(L1, 1);

for i = 1:L1
    % Power envelope: square root of the moving average of x^2 over w samples
    s = sqrt(filter(ones(1, round(w)), round(w), x(i, :).^2));
    % Offset by the level, so that level crossings become zero crossings
    y = s - max(s) * th;
    yy(i, :) = y;

    % Sign changes between consecutive samples (a sample on the level counts)
    u = y(1:end-1) .* y(2:end);
    I = find(u <= 0);

    if normalize
        index(i) = 100 * length(I) / L2; % percent of the samples
    else
        index(i) = length(I);
    end
end

% Rank the channels by their index
[~, rank] = sort(index, ranking_mode);
