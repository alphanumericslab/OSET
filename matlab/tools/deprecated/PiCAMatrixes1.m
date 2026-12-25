function [A, B] = PiCAMatrixes1(x, peaks)
% PiCAMatrixes1 - Deprecated: use pica_matrices instead.
%
%   Calls pica_matrices with legacy = true: the matrices are the sums over
%   the reference samples, as before 2026 (the new function returns their
%   averages). Otherwise the same as pica_matrices.
%
% Revision History:
%   2026: Calls pica_matrices with legacy = true (matlab_issues item 212).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PiCAMatrixes1 has been deprecated. Use pica_matrices instead.');
[A, B] = pica_matrices(x, peaks, true);
