function varargout = Phase_Ex_ZPPP(varargin)
% Phase_Ex_ZPPP - Deprecated: use phase_est_zppp instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('Phase_Ex_ZPPP has been deprecated. Use phase_est_zppp instead.');
[varargout{1:nargout}] = phase_est_zppp(varargin{:});
