function varargout = time_variant_ar_kalman(varargin)
% time_variant_ar_kalman - Deprecated: use tvar_identify_kalman instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('time_variant_ar_kalman has been deprecated. Use tvar_identify_kalman instead.');
[varargout{1:nargout}] = tvar_identify_kalman(varargin{:});
