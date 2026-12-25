function varargout = HRSmoother2(varargin)
% HRSmoother2 - Deprecated: use hr_smoother_conditional instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('HRSmoother2 has been deprecated. Use hr_smoother_conditional instead.');
[varargout{1:nargout}] = hr_smoother_conditional(varargin{:});
