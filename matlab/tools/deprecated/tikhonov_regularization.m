function varargout = tikhonov_regularization(varargin)
% tikhonov_regularization - Deprecated: use smoothness_prior_filter_tikhonov instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('tikhonov_regularization has been deprecated. Use smoothness_prior_filter_tikhonov instead.');
[varargout{1:nargout}] = smoothness_prior_filter_tikhonov(varargin{:});
