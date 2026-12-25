function [index, rank, y] = ChannelIndex2(x, w, varargin)
% ChannelIndex2 - Deprecated: use sqi_power_fluctuation instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex2 has been deprecated. Use sqi_power_fluctuation instead.');
[index, rank, y] = sqi_power_fluctuation(x, w, varargin{:});
