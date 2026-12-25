function [index, rank] = ChannelIndex14(x, ff, fs, varargin)
% ChannelIndex14 - Deprecated: use sqi_beat_shape_variability instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex14 has been deprecated. Use sqi_beat_shape_variability instead.');
if nargin == 3
    beat_width = round(0.25*fs);
else
    beat_width = varargin{1};
end
num_peak_det_itr = 1;
method = 'AVG_BEAT_MAX_PEAK_ALIGNED';
plot_results = 0;
% beat_width is the legacy half-window: sqi_beat_shape_variability takes the full width (2*hw + 1)
[index, rank] = sqi_beat_shape_variability(x, ff, fs, method, num_peak_det_itr, 2*beat_width + 1, [], plot_results); % default ranking mode ('descend')
