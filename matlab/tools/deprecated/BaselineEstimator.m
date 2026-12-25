function baseline = BaselineEstimator(x_raw, baseline_removal_method, params)
% BaselineEstimator - Deprecated: use baseline_filter instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('BaselineEstimator has been deprecated. Use baseline_filter instead.');
baseline = baseline_filter(x_raw, baseline_removal_method, params);
