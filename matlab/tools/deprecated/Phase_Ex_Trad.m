function varargout = Phase_Ex_Trad(varargin)
% Phase_Ex_Trad - Deprecated: use phase_est_trad instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('Phase_Ex_Trad has been deprecated. Use phase_est_trad instead.');
[varargout{1:nargout}] = phase_est_trad(varargin{:});
