function m = vcg_step_norm(d, norm_type)
% vcg_step_norm - Length of each column of a VCG difference matrix: euclidean or sum of absolute values.
%
%   Private helper of vcg_spatial_velocity and vcg_mean_spatial_velocity (Python
%   oset.ecg.features.vcg_spatial_velocity._norm). Each column of d is the change of the
%   vectorcardiographic (or multilead) vector between two samples, or its time derivative.
%   'euclidean' gives the spatial length sqrt(dX^2 + dY^2 + dZ^2), the usual spatial velocity;
%   'sum_abs' gives |dX| + |dY| + |dZ|, the variant that sums the absolute lead changes.
%
% Syntax:
%   m = vcg_step_norm(d, norm_type)
%
% Inputs:
%   d: Leads x n differences (or derivatives), leads as rows.
%   norm_type: 'euclidean' (sqrt of the sum of squares) or 'sum_abs' (sum of |d|).
%
% Outputs:
%   m: 1 x n lengths (units of d).
%   An unknown norm_type raises vcg_spatial_velocity:norm.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

switch char(norm_type)
    case 'euclidean'
        m = sqrt(sum(d.^2, 1));
    case 'sum_abs'
        m = sum(abs(d), 1);
    otherwise
        error('vcg_spatial_velocity:norm', 'unknown norm ''%s'' (euclidean, sum_abs)', char(norm_type));
end
end
