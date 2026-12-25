function y = LPFilter(x, fc)
% LPFilter - Deprecated: use lp_filter_zero_phase instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('LPFilter has been deprecated. Use lp_filter_zero_phase instead.');
y = lp_filter_zero_phase(x, fc);
