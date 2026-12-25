function varargout = ecgWavesSoI_RR(varargin)
% ecgWavesSoI_RR - Deprecated: use ecg_waves_soi_rr instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ecgWavesSoI_RR has been deprecated. Use ecg_waves_soi_rr instead.');
[varargout{1:nargout}] = ecg_waves_soi_rr(varargin{:});
