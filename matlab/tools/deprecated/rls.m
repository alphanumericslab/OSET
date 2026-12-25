function varargout = rls(varargin)
% rls - Deprecated: use adaptive_filter_rls instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('rls has been deprecated. Use adaptive_filter_rls instead.');
[varargout{1:nargout}] = adaptive_filter_rls(varargin{:});
