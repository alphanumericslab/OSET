function varargout = SQI6(varargin)
% SQI6 - Deprecated: use sqi_rank_periodicity instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SQI6 has been deprecated. Use sqi_rank_periodicity instead.');
[varargout{1:nargout}] = sqi_rank_periodicity(varargin{:});
