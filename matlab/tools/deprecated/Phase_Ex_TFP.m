function varargout = Phase_Ex_TFP(varargin)
% Phase_Ex_TFP - Deprecated: use phase_est_tfp instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('Phase_Ex_TFP has been deprecated. Use phase_est_tfp instead.');
[varargout{1:nargout}] = phase_est_tfp(varargin{:});
