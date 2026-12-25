function f = IFMCorrelator(x, f0, BW, tau)
% IFMCorrelator - Deprecated: use ifm_correlator instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('IFMCorrelator has been deprecated. Use ifm_correlator instead.');
f = ifm_correlator(x, f0, BW, tau);
