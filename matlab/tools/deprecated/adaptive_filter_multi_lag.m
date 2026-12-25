function varargout = adaptive_filter_multi_lag(varargin)
% adaptive_filter_multi_lag - Deprecated: use adaptive_filter_lms_multi_lag instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('adaptive_filter_multi_lag has been deprecated. Use adaptive_filter_lms_multi_lag instead.');
[varargout{1:nargout}] = adaptive_filter_lms_multi_lag(varargin{:});
