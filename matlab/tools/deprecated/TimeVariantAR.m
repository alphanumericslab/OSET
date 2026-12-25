function [ARCoefsKF , ARCoefsKS] = TimeVariantAR(data, order, x0, q, R, p0, alpha)
% TimeVariantAR - Deprecated: use tvar_identify_kalman instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('TimeVariantAR has been deprecated. Use tvar_identify_kalman instead.');
[ARCoefsKF , ARCoefsKS] = tvar_identify_kalman(data, order, x0, q, R, p0, alpha);
