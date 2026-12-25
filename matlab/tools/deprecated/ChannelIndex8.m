function varargout = ChannelIndex8(varargin)
% ChannelIndex8 - Deprecated: use sqi_hr_deviation instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex8 has been deprecated. Use sqi_hr_deviation instead.');
[varargout{1:nargout}] = sqi_hr_deviation(varargin{:});
