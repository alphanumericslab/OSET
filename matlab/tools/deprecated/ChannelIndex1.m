function varargout = ChannelIndex1(varargin)
% ChannelIndex1 - Deprecated: use sqi_fetal_band_energy instead.
%
%   ChannelIndex1(x) filters x at its own rate (the legacy index), i.e.
%   sqi_fetal_band_energy(x, 1000).
%
% Revision History:
%   2026: Passes fs = 1000 (sqi_fetal_band_energy now requires fs and
%       resamples x to 1 kHz). Outputs unchanged.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex1 has been deprecated. Use sqi_fetal_band_energy instead.');
[varargout{1:nargout}] = sqi_fetal_band_energy(varargin{1}, 1000); % the unused ranking mode dropped; fs = 1000: no resampling (legacy)
