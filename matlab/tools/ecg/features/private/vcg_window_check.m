function vcg = vcg_window_check(vcg, start, stop)
% vcg_window_check - Checks that a window lies inside a VCG loop and returns the loop as a matrix.
%
%   Private helper of the VCG window measures (vcg_max_vector,
%   vcg_mean_vector, vcg_mean_spatial_velocity, vcg_rotation_index; Python
%   oset.ecg.features._vcg_window._check). The window [start, stop] must
%   satisfy 1 <= start <= stop <= n, n the number of samples of the loop;
%   otherwise the error vcg_window:window is raised. A NaN bound fails no
%   comparison and passes the check. A vector input is read as one lead
%   (1 x n).
%
% Syntax:
%   vcg = vcg_window_check(vcg, start, stop)
%
% Inputs:
%   vcg: Leads x samples loop (a vector is one lead).
%   start, stop: Window, as (fractional) 1-based sample indices.
%
% Outputs:
%   vcg: The loop, leads x samples, double.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: Any vector (row or column) is one lead in both languages: a k x 1 array is one lead of k samples
%       (Python read it as k leads of one sample); matrices stay leads x samples
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

vcg = double(vcg);
if isvector(vcg)
    vcg = vcg(:).';
end
n = size(vcg, 2);
% The window must lie inside the loop and not be reversed.
if start < 1 || stop > n || stop < start
    error('vcg_window:window', 'window %g..%g is not inside the loop (1..%d)', start, stop, n);
end
end
