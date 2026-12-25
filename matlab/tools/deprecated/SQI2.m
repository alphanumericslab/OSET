function varargout = SQI2(varargin)
% SQI2 - Deprecated: use sqi_rank_rpeak_amplitude instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SQI2 has been deprecated. Use sqi_rank_rpeak_amplitude instead.');
[varargout{1:nargout}] = sqi_rank_rpeak_amplitude(varargin{:});
