function y = BPFilter3(x, fc, bw, wname)
% BPFilter3 - Deprecated: use bp_filter_dft_windowed instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('BPFilter3 has been deprecated. Use bp_filter_dft_windowed instead.');
y = bp_filter_dft_windowed(x, fc, bw, wname);
