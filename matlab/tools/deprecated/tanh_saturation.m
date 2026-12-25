function varargout = tanh_saturation(varargin)
% tanh_saturation - Deprecated: use saturation_tanh instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('tanh_saturation has been deprecated. Use saturation_tanh instead.');
[varargout{1:nargout}] = saturation_tanh(varargin{:});
