function [mn, vr_mn, md, vr_md] = RWAverage(x)
% RWAverage - Deprecated: use robust_weighted_average instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('RWAverage has been deprecated. Use robust_weighted_average instead.');
[mn, vr_mn, md, vr_md] = robust_weighted_average(x);
