function varargout = trigger_avg_TF_erp(varargin)
% trigger_avg_TF_erp - Deprecated: use trigger_avg_tf_erp instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('trigger_avg_TF_erp has been deprecated. Use trigger_avg_tf_erp instead.');
[varargout{1:nargout}] = trigger_avg_tf_erp(varargin{:});
