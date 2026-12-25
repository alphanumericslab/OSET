function v = vcg_mean_vector(vcg, start, stop)
% vcg_mean_vector - The mean vector of a VCG loop over a window: the area of each lead divided by the window length.
%
%   The mean vector of a loop (e.g. the mean QRS or T vector between the
%   wave onset and offset) is the time average of the heart vector over the
%   window; its direction is the mean electrical axis of the wave in space
%   and its components are the lead areas divided by the duration.
%
%   start and stop are (fractional) 1-based sample indices. The loop is read
%   as a straight line between samples, so the mean vector is the exact area
%   of each lead (trapezoidal rule, ends interpolated) divided by
%   (stop - start): it does not depend on the sampling rate for a
%   piecewise-linear signal sampled at its knots. The output is in the
%   amplitude unit of the loop.
%
% Syntax:
%   v = vcg_mean_vector(vcg, start, stop)
%
% Inputs:
%   vcg: Leads x samples loop (e.g. rows X, Y, Z; any amplitude unit); a vector (row or
%     column) is one lead (1 x n). A matrix is never transposed.
%   start, stop: Window, as (fractional) 1-based sample indices,
%     1 <= start <= stop <= n.
%
% Outputs:
%   v: Leads x 1 mean of each lead; the vector at start when the window has
%     no length. In the amplitude unit of vcg.
%
% Example:
%   % Mean QRS vector of an average-beat VCG (rows X, Y, Z) between QRS onset and offset
%   v_qrs = vcg_mean_vector(vcg, qrs_on, qrs_off);
%
% References:
%   P. Kligfield et al., Recommendations for the standardization and
%   interpretation of the electrocardiogram, part I: the electrocardiogram and
%   its technology (AHA/ACC/HRS), Circulation 2007;115:1306-1324,
%   doi:10.1161/CIRCULATIONAHA.106.180200 (p. 6 of the PDF: the
%   spatial magnitude (x^2 + y^2 + z^2)^(1/2) of the orthogonal leads).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with its reviewed fixes, help text and comments
%   2026: Any vector (row or column) is one lead in both languages: a k x 1 array is one lead of k samples
%       (Python read it as k leads of one sample); matrices stay leads x samples
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

vcg = vcg_window_check(vcg, start, stop);
% A window of no length: the (interpolated) vector at that instant.
if stop == start
    v = vcg_at(vcg, start);
    return
end
% Knots: the window ends (interpolated) and every whole sample between them.
knots = vcg_window_knots(start, stop);
pts = zeros(size(vcg, 1), numel(knots));
for j = 1 : numel(knots)
    pts(:, j) = vcg_at(vcg, knots(j));
end
% Trapezoidal area of each lead between the knots, divided by the window's length in samples.
widths = diff(knots);
area = sum((pts(:, 1 : end - 1) + pts(:, 2 : end)) / 2 .* widths, 2);
v = area / (stop - start);
end
