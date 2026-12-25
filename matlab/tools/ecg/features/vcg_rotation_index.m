function r = vcg_rotation_index(vcg, start, stop, opts)
% vcg_rotation_index - Direction of rotation of a VCG loop in one plane, -100 to 100.
%
%   Each step of the loop from knot k to k + 1 sweeps the signed area
%   c_k = a_k b_(k+1) - b_k a_(k+1) about the origin (a, b: the plane's two
%   components, see vcg_plane_angle). The index is 100 sum(c_k) / sum(|c_k|):
%   +100 when every step turns counterclockwise about the origin in the
%   (a, b) axes drawn with a to the right and b upward, -100 when every step
%   turns clockwise, near 0 for a figure-of-eight with equal lobes. Its
%   magnitude says how consistent the direction is. With clockwise_positive
%   the sign is reversed. The area is taken about the origin, not about the
%   loop's own centre: a straight segment that misses the origin turns one
%   way throughout and gives +/-100, and a closed loop that does not enclose
%   the origin gives less than 100 in magnitude. A loop whose swept area
%   sum(|c_k|) is at most area_tol times its largest squared radius has no
%   direction (NaN): only radial steps, along lines through the origin (up
%   to rounding). A sample that is not finite also gives NaN. For the
%   horizontal plane (a = X left +, b = Z posterior +) the axes show the loop
%   as seen from above. The loop is a straight line between samples, its ends
%   interpolated.
%
% Syntax:
%   r = vcg_rotation_index(vcg, start, stop)
%   r = vcg_rotation_index(vcg, start, stop, Name=Value)
%
% Inputs:
%   vcg: 3 x n loop (rows X, Y, Z; any amplitude unit: the index does not depend on it).
%   start, stop: Window, as (fractional) 1-based sample indices,
%     1 <= start < stop <= n.
%   Name-Value options:
%   plane: 'frontal', 'horizontal' (default) or 'sagittal'.
%   clockwise_positive: Reverse the sign (clockwise positive). Default false.
%   area_tol: Unitless; a loop whose swept area is at most this times its
%     largest squared radius has no direction. Default 1e-9.
%
% Outputs:
%   r: Scalar in -100 .. 100 (percent, dimensionless; counterclockwise positive, or clockwise
%     positive with clockwise_positive); NaN when the loop sweeps no area
%     about the origin (only radial steps) or a sample is not finite.
%
% Example:
%   % Direction of the QRS loop of a Frank-lead VCG (3 x n) in the horizontal
%   % plane, between the delineated QRS onset and offset (fractional indices):
%   r = vcg_rotation_index(vcg, qrs_on, qrs_off, plane="horizontal");
%   % A quarter circle traced counterclockwise in the frontal plane gives +100:
%   th = linspace(0, pi/2, 20);
%   loop = [cos(th); sin(th); zeros(size(th))];
%   r = vcg_rotation_index(loop, 1, 20, plane="frontal")   % 100
%
% References:
%   The signed area of a closed polygon (shoelace formula). The index and its
%   normalisation are this function's own definition; no published rotation
%   index is followed.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in sync with its
%       reviewed version (fixes, help text and comments)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    vcg {mustBeNumeric}
    start (1,1) double
    stop (1,1) double
    opts.plane {mustBeTextScalar} = 'horizontal'
    opts.clockwise_positive (1,1) logical = false
    opts.area_tol (1,1) double = 1e-9
end
plane = char(opts.plane);
clockwise_positive = opts.clockwise_positive;
area_tol = opts.area_tol;
vcg = double(vcg);
n = size(vcg, 2);
% The window must lie inside the loop and have a length.
if start < 1 || stop > n || stop <= start
    error('vcg_rotation_index:window', 'window %g..%g is not inside the loop (1..%d)', start, stop, n);
end
% The loop at the knots (window ends interpolated, every whole sample between), projected on the plane.
knots = vcg_window_knots(start, stop);
pts = zeros(size(vcg, 1), numel(knots));
for j = 1 : numel(knots)
    pts(:, j) = vcg_at(vcg, knots(j));
end
[a, b] = vcg_plane_components(pts, plane);
% Signed area (cross product) of each step about the origin: positive for a counterclockwise turn.
c = a(1 : end - 1) .* b(2 : end) - b(1 : end - 1) .* a(2 : end);
total = sum(abs(c));
% No direction (NaN) when the swept area is at most area_tol times the largest squared radius (steps that sweep no
% area about the origin, up to rounding), or when a sample is not finite.
scale = max(a.^2 + b.^2);
if ~isfinite(total) || total <= area_tol * scale
    r = NaN;
    return
end
% Net over total swept area, in percent: +-100 when every step turns the same way.
r = 100 * sum(c) / total;
if clockwise_positive
    r = -r;
end
end
