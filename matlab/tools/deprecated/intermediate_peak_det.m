function varargout = intermediate_peak_det(varargin)
% intermediate_peak_det - Deprecated: use peak_det_intermed instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('intermediate_peak_det has been deprecated. Use peak_det_intermed instead.');
[varargout{1:nargout}] = peak_det_intermed(varargin{:});
