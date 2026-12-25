function y = BPFilter4(x,fc,bw,order)
% BPFilter4 - Deprecated: use bp_filter_complex_ma_alt instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('BPFilter4 has been deprecated. Use bp_filter_complex_ma_alt instead.');
y = bp_filter_complex_ma_alt(x,fc,bw,order);
