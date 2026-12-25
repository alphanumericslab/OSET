function varargout = GausVal(varargin)
% GausVal - Deprecated: use gaus_val instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('GausVal has been deprecated. Use gaus_val instead.');
[varargout{1:nargout}] = gaus_val(varargin{:});
