function varargout = ECGOptimizeModel(varargin)
% ECGOptimizeModel - Deprecated: use ecg_beat_fitter_gmm_optimize instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGOptimizeModel has been deprecated. Use ecg_beat_fitter_gmm_optimize instead.');
[varargout{1:nargout}] = ecg_beat_fitter_gmm_optimize(varargin{:});
