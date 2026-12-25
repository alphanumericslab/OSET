function [index, rank] = ChannelIndex4(x, varargin)
% ChannelIndex4 - Deprecated: use sqi_negentropy instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex4 has been deprecated. Use sqi_negentropy instead.');
[index, rank] = sqi_negentropy(x, varargin{:});
