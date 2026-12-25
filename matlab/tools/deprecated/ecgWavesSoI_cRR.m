function varargout = ecgWavesSoI_cRR(varargin)
% ecgWavesSoI_cRR - Deprecated: use ecg_waves_soi_crr instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ecgWavesSoI_cRR has been deprecated. Use ecg_waves_soi_crr instead.');
[varargout{1:nargout}] = ecg_waves_soi_crr(varargin{:});
