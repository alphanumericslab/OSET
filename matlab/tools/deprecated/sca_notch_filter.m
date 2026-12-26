function varargout = sca_notch_filter(varargin)
% sca_notch_filter - Deprecated: use notch_filter_sca instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('sca_notch_filter has been deprecated. Use notch_filter_sca instead.');
[varargout{1:nargout}] = notch_filter_sca(varargin{:});
