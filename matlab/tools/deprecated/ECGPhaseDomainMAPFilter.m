function [data_posterior_est, data_prior_est, n_var] = ECGPhaseDomainMAPFilter(data, peaks, params)
% ECGPhaseDomainMAPFilter - Deprecated: use ecg_den_phase_domain_gp instead.
%
%   Keeps the former default percentile of NOISE_VAR_EST_METHOD
%   'PERCENTILE': params.p = 0.5 (percent) when params.p is not given
%   (ecg_den_phase_domain_gp now defaults to 50, the median).
%
% Revision History:
%   2026: Passes the former default params.p = 0.5 (percent) for
%       'PERCENTILE' when params.p is not given.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGPhaseDomainMAPFilter has been deprecated. Use ecg_den_phase_domain_gp instead.');
if isfield(params, 'NOISE_VAR_EST_METHOD') && strcmp(params.NOISE_VAR_EST_METHOD, 'PERCENTILE') && ~isfield(params, 'p')
    params.p = 0.5; % former default percentile (percent)
end
[data_posterior_est, data_prior_est, n_var] = ecg_den_phase_domain_gp(data, peaks, params);
