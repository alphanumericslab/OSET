function varargout = bdf2mat_main(varargin)
% bdf2mat_main - Deprecated: use emg_trials_from_bdf instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('bdf2mat_main has been deprecated. Use emg_trials_from_bdf instead.');
[varargout{1:nargout}] = emg_trials_from_bdf(varargin{:});
