function varargout = mean_median_ecg_amp(varargin)
% mean_median_ecg_amp - Deprecated: use ecg_fiducials_avg_amp instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('mean_median_ecg_amp has been deprecated. Use ecg_fiducials_avg_amp instead.');
[varargout{1:nargout}] = ecg_fiducials_avg_amp(varargin{:});
