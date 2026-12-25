function varargout = SQI1(varargin)
% SQI1 - Deprecated: use sqi_rank_pseudo_periodicity instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SQI1 has been deprecated. Use sqi_rank_pseudo_periodicity instead.');
[varargout{1:nargout}] = sqi_rank_pseudo_periodicity(varargin{:});
