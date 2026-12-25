function varargout = ChannelIndex11(varargin)
% ChannelIndex11 - Deprecated: use sqi_periodic_noise_detector instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex11 has been deprecated. Use sqi_periodic_noise_detector instead.');
[varargout{1:nargout}] = sqi_periodic_noise_detector(varargin{:});
