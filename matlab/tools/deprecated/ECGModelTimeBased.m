function x = ECGModelTimeBased(params, time)
% ECGModelTimeBased - Deprecated: use gaussian_mixture_model instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGModelTimeBased has been deprecated. Use gaussian_mixture_model instead.');
x = gaussian_mixture_model(params, time);
