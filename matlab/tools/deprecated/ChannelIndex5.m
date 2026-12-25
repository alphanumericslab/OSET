function [index, rank] = ChannelIndex5(x, varargin)
% ChannelIndex5 - Deprecated: use sqi_zero_crossing instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex5 has been deprecated. Use sqi_zero_crossing instead.');
[index, rank] = sqi_zero_crossing(x, varargin{:});
