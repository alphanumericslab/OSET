function varargout = HRSmoother(varargin)
% HRSmoother - Deprecated: use hr_smoother instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('HRSmoother has been deprecated. Use hr_smoother instead.');
[varargout{1:nargout}] = hr_smoother(varargin{:});
