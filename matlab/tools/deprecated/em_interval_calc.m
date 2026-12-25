function varargout = em_interval_calc(varargin)
% em_interval_calc - Deprecated: use hr_smoother_conditional_z_score instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('em_interval_calc has been deprecated. Use hr_smoother_conditional_z_score instead.');
[varargout{1:nargout}] = hr_smoother_conditional_z_score(varargin{:});
