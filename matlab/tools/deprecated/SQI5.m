function varargout = SQI5(varargin)
% SQI5 - Deprecated: use sqi_rank_power_variability instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SQI5 has been deprecated. Use sqi_rank_power_variability instead.');
[varargout{1:nargout}] = sqi_rank_power_variability(varargin{:});
