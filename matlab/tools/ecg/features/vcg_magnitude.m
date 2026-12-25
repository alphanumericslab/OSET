function m = vcg_magnitude(vcg, opts)
% vcg_magnitude - Magnitude of every vector of a VCG loop, spatial or projected on a body plane.
%
%   The vectorcardiogram (VCG) represents the cardiac dipole by the three
%   orthogonal leads X (left +), Y (inferior +) and Z (posterior +), e.g.
%   Frank leads or leads synthesized from the 12-lead ECG. The spatial
%   magnitude of a vector is its Euclidean length (x^2 + y^2 + z^2)^(1/2)
%   (Kligfield et al. 2007); the planar magnitude is the length of its
%   projection on one of the body planes, i.e. of its two components in the
%   plane (frontal: X, Y; horizontal: X, Z; sagittal: Z, Y; see
%   vcg_plane_angle). Typical uses are the magnitude of the maximal QRS or T
%   vector and the magnitude profile of a loop. The output is in the
%   amplitude unit of the input.
%
% Syntax:
%   m = vcg_magnitude(vcg)
%   m = vcg_magnitude(vcg, Name=Value)
%
% Inputs:
%   vcg: 3 x n loop (rows X, Y, Z), or one vector (3 elements, any
%     orientation). Without a plane, any vector is read as one spatial
%     vector and a k x n matrix gives the lengths of its columns.
%   Name-Value options:
%   plane: [] (default, spatial magnitude), 'frontal', 'horizontal' or
%     'sagittal'.
%
% Outputs:
%   m: 1 x n magnitudes (a scalar for one vector), in the amplitude unit of
%     vcg.
%
% Example:
%   % Magnitude profile of the QRS loop and its frontal-plane projection
%   m3 = vcg_magnitude(vcg(:, qrs_on:qrs_off));
%   m2 = vcg_magnitude(vcg(:, qrs_on:qrs_off), plane='frontal');
%
% References:
%   P. Kligfield, L.S. Gettes, J.J. Bailey, et al., Recommendations for the
%   standardization and interpretation of the electrocardiogram, part I: the
%   electrocardiogram and its technology. A scientific statement from the
%   AHA, ACCF and HRS, Circulation 2007;115(10):1306-1324,
%   doi:10.1161/CIRCULATIONAHA.106.180200 (p. 6 of the PDF: the spatial
%   magnitude (x^2 + y^2 + z^2)^(1/2) of the orthogonal leads).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with it
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    vcg {mustBeNumeric}
    opts.plane = []
end
plane = opts.plane;
vcg = double(vcg);
% Spatial magnitude: the Euclidean length of each column (one vector of any orientation is one column).
if isempty(plane)
    if isvector(vcg)
        vcg = vcg(:);
    end
    m = sqrt(sum(vcg.^2, 1));
    return
end
% Planar magnitude: the length of the two components that lie in the plane.
[a, b] = vcg_plane_components(vcg, plane);
m = hypot(a, b);
end
