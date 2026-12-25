function y = BPFilter(x, fl, fu)
% BPFilter - Deprecated: use bp_filter_dft instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('BPFilter has been deprecated. Use bp_filter_dft instead.');
y = bp_filter_dft(x, fl, fu);
