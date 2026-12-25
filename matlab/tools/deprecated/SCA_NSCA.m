function [y, W, A] = SCA_NSCA(x, f1, f2, I, order)
% SCA_NSCA - Deprecated: use sca_nsca instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SCA_NSCA has been deprecated. Use sca_nsca instead.');
[y, W, A] = sca_nsca(x, f1, f2, I, order);
