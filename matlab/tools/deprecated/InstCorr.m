function varargout = InstCorr(varargin)
% InstCorr - Deprecated: use instantaneous_correlation instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('InstCorr has been deprecated. Use instantaneous_correlation instead.');
[varargout{1:nargout}] = instantaneous_correlation(varargin{:});
