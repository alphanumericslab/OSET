function varargout = GausGrad(varargin)
% GausGrad - Deprecated: use gaus_grad instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('GausGrad has been deprecated. Use gaus_grad instead.');
[varargout{1:nargout}] = gaus_grad(varargin{:});
