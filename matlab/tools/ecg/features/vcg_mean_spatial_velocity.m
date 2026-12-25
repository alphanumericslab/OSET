function m = vcg_mean_spatial_velocity(vcg, fs, start, stop, opts)
% vcg_mean_spatial_velocity - Mean spatial velocity of a VCG loop over a window (amplitude unit per second).
%
%   The spatial velocity is the speed at which the tip of the cardiac vector
%   moves along the vectorcardiographic (VCG) loop (see vcg_spatial_velocity).
%   Its mean over a window [start, stop] is the length of the path the loop
%   travels in the window divided by the window duration. The loop is read as
%   a straight line between samples; its knots in the window are the two ends
%   (interpolated) and every whole sample between them. The path length is the
%   sum of the step lengths between successive knots, each step measured by
%   its Euclidean length ('euclidean') or by |dx| + |dy| + |dz| ('sum_abs',
%   the consecutive-sample differences of Kligfield et al. 2007, p. 6 of the
%   PDF), and the mean is the path length times fs / (stop - start). For the
%   piecewise-linear loop this is the exact time average of the speed and does
%   not depend on the sampling rate. Typical windows are the QRS complex or the
%   T wave of an average beat.
%
% Syntax:
%   m = vcg_mean_spatial_velocity(vcg, fs, start, stop)
%   m = vcg_mean_spatial_velocity(vcg, fs, start, stop, Name=Value)
%
% Inputs:
%   vcg: Leads x samples loop (e.g. rows X, Y, Z); a vector (row or
%     column) is one lead (1 x n). A matrix is never transposed.
%   fs: Sampling frequency (Hz).
%   start, stop: Window, as (fractional) 1-based sample indices inside the
%     loop, stop > start.
%   Name-Value options:
%   norm: 'euclidean' (default) or 'sum_abs'.
%
% Outputs:
%   m: Scalar mean spatial velocity, in the amplitude unit of vcg per second.
%   Errors: vcg_mean_spatial_velocity:window for a window with no length,
%     vcg_at:range for a window end outside the loop, vcg_spatial_velocity:norm
%     for an unknown norm.
%
% Example:
%   % Mean spatial velocity (uV/s) of the QRS loop of a VCG (3 x n, uV) at 1000 Hz
%   v = vcg_mean_spatial_velocity(vcg, 1000, qrs_on, qrs_off);
%
% References:
%   P. Kligfield, L.S. Gettes, J.J. Bailey, et al., Recommendations for the
%   standardization and interpretation of the electrocardiogram, part I: the
%   electrocardiogram and its technology. A scientific statement from the
%   AHA, ACCF and HRS, Circulation 2007;115(10):1306-1324,
%   doi:10.1161/CIRCULATIONAHA.106.180200 (p. 6 of the PDF: the spatial
%   velocity |dx| + |dy| + |dz|).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with it
%   2026: Any vector (row or column) is one lead in both languages: a k x 1 array is one lead of k samples
%       (Python read it as k leads of one sample); matrices stay leads x samples
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    vcg {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    start (1,1) double
    stop (1,1) double
    opts.norm {mustBeTextScalar} = 'euclidean'
end
norm_type = char(opts.norm);
if stop <= start
    error('vcg_mean_spatial_velocity:window', 'window %g..%g has no length', start, stop);
end
% The loop at the knots: the window ends (interpolated) and every whole sample between them.
knots = vcg_window_knots(start, stop);
v0 = vcg_at(vcg, knots(1));
pts = zeros(numel(v0), numel(knots));
pts(:, 1) = v0;
for j = 2 : numel(knots)
    pts(:, j) = vcg_at(vcg, knots(j));
end
% Path length: the sum of the step lengths between knots; divided by the duration (stop - start) / fs.
path = sum(vcg_step_norm(diff(pts, 1, 2), norm_type));
m = path * double(fs) / (stop - start);
end
