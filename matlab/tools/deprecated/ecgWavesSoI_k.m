function varargout = ecgWavesSoI_k(varargin)
% ecgWavesSoI_k - Deprecated: use ecg_waves_soi_k instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ecgWavesSoI_k has been deprecated. Use ecg_waves_soi_k instead.');
[varargout{1:nargout}] = ecg_waves_soi_k(varargin{:});
