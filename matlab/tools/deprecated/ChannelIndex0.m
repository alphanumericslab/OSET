function [index, rank] = ChannelIndex0(x, th1, th2, varargin)
% ChannelIndex0 - Deprecated: use sqi_level_crossing instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex0 has been deprecated. Use sqi_level_crossing instead.');
[index, rank] = sqi_level_crossing(x, th1, th2, varargin{:});
