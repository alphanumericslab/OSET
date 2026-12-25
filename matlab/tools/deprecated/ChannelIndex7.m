function [index, rank, yy] = ChannelIndex7(x, w, th, varargin)
% ChannelIndex7 - Deprecated: use sqi_power_level_crossing instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex7 has been deprecated. Use sqi_power_level_crossing instead.');
[index, rank, yy] = sqi_power_level_crossing(x, w, th, varargin{:});
