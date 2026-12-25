function varargout = ChannelIndex3(varargin)
% ChannelIndex3 - Deprecated: use sqi_power_deviation instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex3 has been deprecated. Use sqi_power_deviation instead.');
[varargout{1:nargout}] = sqi_power_deviation(varargin{1 : min(2, end)}); % the unused bin and N inputs dropped
