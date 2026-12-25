function y = TikhonovRegularization(x, diff_order_or_filter_coefs, lambda)
% TikhonovRegularization - Deprecated: use smoothness_prior_filter_tikhonov instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('TikhonovRegularization has been deprecated. Use smoothness_prior_filter_tikhonov instead.');
y = smoothness_prior_filter_tikhonov(x, diff_order_or_filter_coefs, lambda);
