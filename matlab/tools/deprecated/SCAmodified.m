function [y, W, A] = SCAmodified(x, fl, fu)
% SCAmodified - Deprecated: use sca_bp instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SCAmodified has been deprecated. Use sca_bp instead.');
[y, W, A] = sca_bp(x, fl, fu, 'DFT_FILTER');
