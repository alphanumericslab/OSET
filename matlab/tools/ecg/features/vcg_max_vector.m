function [k, v] = vcg_max_vector(vcg, start, stop, opts)
% vcg_max_vector - The maximum vector of a VCG loop over a window of samples.
%
%   The sample of largest magnitude (spatial, or of the projection on a plane)
%   among the samples from start to stop (ends included when they fall on a
%   sample); the first sample wins a tie. The magnitude is the spatial
%   magnitude (x^2 + y^2 + z^2)^(1/2) (Kligfield et al. 2007, p. 6 of the PDF)
%   or that of the projection on a body plane (vcg_magnitude). The window ends
%   are fractional 1-based sample indices; the maximum is taken over the whole
%   samples inside it, so the result is a recorded sample, not an interpolated
%   one. Samples whose magnitude is NaN are skipped; when every sample of the
%   window is NaN the index is NaN and the vector is [NaN; NaN; NaN].
%
% Syntax:
%   [k, v] = vcg_max_vector(vcg, start, stop)
%   [k, v] = vcg_max_vector(vcg, start, stop, Name=Value)
%
% Inputs:
%   vcg: 3 x n loop (rows X, Y, Z), leads x samples (any amplitude unit). A vector (row or
%     column) is one lead (1 x n), whose magnitude is |x|; a matrix is never
%     transposed.
%   start, stop: Window, as (fractional) 1-based sample indices,
%     1 <= start <= stop <= n.
%   Name-Value options:
%   plane: [] (default, spatial magnitude), 'frontal', 'horizontal' or
%     'sagittal'.
%
% Outputs:
%   k: 1-based sample index of the maximum vector (the first sample wins a
%     tie); NaN when every sample of the window is NaN.
%   v: The vector at k, 3 x 1, in the amplitude unit of vcg; NaN(3, 1) when every sample of the window is
%     NaN.
%
%   An error is raised when the window is not inside the loop or holds no
%   sample.
%
% Example:
%   % Maximum QRS vector of a Frank-lead VCG (3 x n, mV) between the QRS onset and offset
%   [k, v] = vcg_max_vector(vcg, qrs_on, qrs_off);
%   [kf, vf] = vcg_max_vector(vcg, qrs_on, qrs_off, plane='frontal');
%
% References:
%   P. Kligfield et al., Recommendations for the standardization and
%   interpretation of the electrocardiogram, part I: the electrocardiogram and
%   its technology (AHA/ACC/HRS), Circulation 2007;115:1306-1324,
%   doi:10.1161/CIRCULATIONAHA.106.180200 (p. 6 of the PDF: the
%   spatial magnitude (x^2 + y^2 + z^2)^(1/2) of the orthogonal leads).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: Re-synced to the reviewed Python version: an all-NaN window gives a NaN index and
%       vector, NaN samples are skipped
%   2026: Any vector (row or column) is one lead in both languages (Python read a k x 1 array as k leads of one
%       sample); the maximum of a one-lead loop is its sample of largest |x| (MATLAB read the window of a one-lead
%       loop as one spatial vector and returned its first sample)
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
    opts.plane = []
end
plane = opts.plane;
% The window must lie inside the loop (errors otherwise)
vcg = vcg_window_check(vcg, start, stop);
% The whole samples inside the fractional window [start, stop].
i0 = ceil(start);
i1 = floor(stop);
if i1 < i0
    error('vcg_max_vector:empty', 'window %g..%g holds no sample', start, stop);
end
% An all-NaN window has no maximum: NaN index and vector instead of the first NaN sample.
% The magnitude of each sample (column) of the window: a one-lead window is a row of samples, not one spatial vector.
w = vcg(:, i0 : i1);
if isempty(plane)
    mag = sqrt(sum(w.^2, 1));
else
    mag = vcg_magnitude(w, plane=plane);
end
if all(isnan(mag))
    k = NaN;
    v = nan(size(vcg, 1), 1);
    return
end
% NaN samples are skipped (max ignores NaN, as numpy nanargmax); the index is returned in the sample base of the
% whole loop.
[~, j] = max(mag);
k = i0 + j - 1;
v = vcg(:, k);
end
