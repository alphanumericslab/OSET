function q = delineate_12lead_bayes_method_params(spec)
% delineate_12lead_bayes_method_params - The chain params of one method of the
%   Bayesian fusion: the defaults updated by the method's own params, so that the
%   method runs exactly as it was trained.
%
%   Each method of the Bayesian fusion (ecg_delineate_fusion_bayes) has a
%   bias and covariance calibrated with a given set of delineator params; its
%   fiducial points are only consistent with that calibration when the
%   method is run with the same params. The calibration file stores only the
%   params that differ from the defaults, so the full set is rebuilt here:
%   delineate_12lead_defaults, the per-beat median fiducial source, then the
%   method's own params (which take precedence).
%
% Syntax:
%   q = delineate_12lead_bayes_method_params(spec)
%
% Inputs:
%   spec: Struct of the method's params (a calibration's "methods" entry, as
%       jsondecode reads it)
%
% Outputs:
%   q: Struct of the full chain params (fiducial_source 'per_beat_median' unless
%       spec gives another)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Defaults first, then the method's stored params override them field by field.
q = delineate_12lead_defaults();
q.fiducial_source = 'per_beat_median';
f = fieldnames(spec);
for i = 1 : numel(f)
    q.(f{i}) = spec.(f{i});
end
end
