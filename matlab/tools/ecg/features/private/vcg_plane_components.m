function [a, b] = vcg_plane_components(v, plane)
% vcg_plane_components - The two components of a VCG vector or loop in one body plane.
%
%   Private helper of vcg_plane_angle, vcg_magnitude and vcg_rotation_index
%   (Python oset.ecg.features.vcg_plane_angle.PLANES): the projection of a vector on
%   a body plane is given by its two in-plane components, in the order that
%   defines the angle (first axis toward the second). Planes (rows 1 = X,
%   2 = Y, 3 = Z): 'frontal' (X, Y), 'horizontal' (X, Z), 'sagittal' (Z, Y).
%
% Syntax:
%   [a, b] = vcg_plane_components(v, plane)
%
% Inputs:
%   v: A vector (3 elements, any orientation) or a 3 x n loop.
%   plane: 'frontal', 'horizontal' or 'sagittal'.
%
% Outputs:
%   a, b: First and second components (scalars, or 1 x n rows).
%
% Revision History:
%   2026: First release (ecg-diagnosis project); MATLAB port of the Python version
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

switch char(plane)
    case 'frontal'
        r = [1 2];
    case 'horizontal'
        r = [1 3];
    case 'sagittal'
        r = [3 2];
    otherwise
        error('vcg_plane_components:plane', 'unknown plane ''%s'' (frontal, horizontal, sagittal)', char(plane));
end
v = double(v);
% A single vector gives scalars; a loop gives one row per component.
if isvector(v)
    a = v(r(1));
    b = v(r(2));
else
    a = v(r(1), :);
    b = v(r(2), :);
end
end
