function index = ChannelIndex13(x,ff,fs, wlen)
% ChannelIndex13 - Deprecated: use sqi_pseudo_periodicity instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex13 has been deprecated. Use sqi_pseudo_periodicity instead.');
method = 'TRACE';
num_peak_det_itr = 1;
[index, ~] = sqi_pseudo_periodicity(x, ff, fs, method, num_peak_det_itr);
