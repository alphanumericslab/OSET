function varargout = VotingSQIs(varargin)
% VotingSQIs - Deprecated: use sqi_rank_voting instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('VotingSQIs has been deprecated. Use sqi_rank_voting instead.');
[varargout{1:nargout}] = sqi_rank_voting(varargin{:});
