function varargout = conditional_median_filter(varargin)
% conditional_median_filter - Deprecated: use outlier_filter_median instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('conditional_median_filter has been deprecated. Use outlier_filter_median instead.');
[varargout{1:nargout}] = outlier_filter_median(varargin{:});
