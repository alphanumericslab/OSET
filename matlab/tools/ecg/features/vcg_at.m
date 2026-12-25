function v = vcg_at(vcg, t)
% vcg_at - The vector of a vectorcardiographic loop at a fractional sample index, by linear interpolation.
%
%   Fiducial points from delineation (wave onsets, offsets, peaks) and the
%   edges of the windows of the VCG features fall between samples. The loop
%   is read as a straight line between consecutive samples, so its vector at
%   a fractional index t is the linear interpolation of the two samples
%   around t: between samples i and i + 1 (i = floor(t)),
%   vcg(:, i) * (1 - f) + vcg(:, i + 1) * f with f = t - i. At a whole index
%   it is that sample; at the last sample (t = n), which has no right
%   neighbour, it is the last sample itself. No extrapolation: an index
%   outside 1..n (or NaN) is an error (vcg_at:range). The VCG window
%   features (vcg_mean_vector, vcg_mean_spatial_velocity,
%   vcg_rotation_index) evaluate the loop this way at their fractional
%   window edges.
%
%   See also vcg_mean_vector, vcg_mean_spatial_velocity, vcg_rotation_index.
%
% Syntax:
%   v = vcg_at(vcg, t)
%
% Inputs:
%   vcg: k x n loop, leads x samples, with any number of leads k (e.g. 3
%     rows X, Y, Z). A vector (row or column) is one lead (1 x n). A matrix
%     is not transposed: an n x k matrix is read as n leads of k samples.
%   t: Fractional 1-based sample index, 1 <= t <= n (Python vcg_at: the
%     0-based index t - 1).
%
% Outputs:
%   v: k x 1 vector of the loop at t, in the amplitude unit of the loop.
%
% Example:
%   % A 3-lead loop of four samples; the QRS onset found by delineation lies a
%   % quarter of the way from sample 2 to sample 3, so the vector there is
%   % 3/4 of sample 2 plus 1/4 of sample 3:
%   vcg = [0 2 4 6; 1 1 3 3; 0 -1 -2 -3];
%   v = vcg_at(vcg, 2.25)   % [2.5; 1.5; -1.25]
%   v = vcg_at(vcg, 4)      % the last sample: [6; 3; -3]
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project; private helper of the VCG
%       window measures)
%   2026: Public function (moved out of private/); a NaN index is an error (vcg_at:range)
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
    vcg = vcg(:).'; % a vector is one lead
end
n = size(vcg, 2);
% No extrapolation: t must lie on the loop (a NaN index fails this test too).
if ~(t >= 1 && t <= n)
    error('vcg_at:range', 'sample index %g is not inside the loop (1..%d)', t, n);
end
% Interpolate between the samples on either side of t
i = floor(t);
% The last sample has no right neighbour: the vector is that sample.
if i == n
    v = vcg(:, i);
    return
end
frac = t - i;
v = vcg(:, i) * (1 - frac) + vcg(:, i + 1) * frac;
end
