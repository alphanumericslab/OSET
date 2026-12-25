function varargout = GausFit(varargin)
% GausFit - Deprecated: use gaus_fit instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('GausFit has been deprecated. Use gaus_fit instead.');
[varargout{1:nargout}] = gaus_fit(varargin{:});
