function [A, AA, B] = PiCAMatrixes(x, peaks, peaks2)
% PiCAMatrixes - Deprecated: use pica_matrices_double_peaks instead.
%
%   Calls pica_matrices_double_peaks with legacy = true: the matrices are
%   the sums over the reference samples, as before 2026 (the new function
%   returns their averages). Otherwise the same as
%   pica_matrices_double_peaks.
%
% Revision History:
%   2026: Calls pica_matrices_double_peaks with legacy = true (matlab_issues
%       item 212).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PiCAMatrixes has been deprecated. Use pica_matrices_double_peaks instead.');
[A, AA, B] = pica_matrices_double_peaks(x, peaks, peaks2, true);
