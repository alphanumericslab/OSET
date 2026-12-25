function varargout = SQI4(varargin)
% SQI4 - Deprecated: use sqi_rank_spectral_energy instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SQI4 has been deprecated. Use sqi_rank_spectral_energy instead.');
[varargout{1:nargout}] = sqi_rank_spectral_energy(varargin{:});
