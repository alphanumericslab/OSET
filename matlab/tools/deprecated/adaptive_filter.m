function varargout = adaptive_filter(varargin)
% adaptive_filter - Deprecated: use adaptive_filter_lms instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('adaptive_filter has been deprecated. Use adaptive_filter_lms instead.');
[varargout{1:nargout}] = adaptive_filter_lms(varargin{:});
