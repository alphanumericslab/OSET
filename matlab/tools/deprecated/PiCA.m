function [y, W, A] = PiCA(x, peaks1, varargin)
% PiCA - Deprecated: use pica instead.
%
%   PiCA(x, peaks1, peaks2, mode) calls pica(x, peaks1, peaks2, mode, true):
%   the implementation before 2026 (legacy = true; in mode 2, eig without
%   regularization of a non-positive-definite second matrix; matrices summed,
%   not averaged, over the reference samples). The new pica (legacy =
%   false, the default) gives the same components up to the scale in mode
%   0, slightly different ones in mode 1 (the two rhythms averaged instead
%   of weighted by their sample counts) and real, sorted, unit-variance
%   components in mode 2.
%
% Revision History:
%   2026: Calls pica with legacy = true; warning identifier
%       OSET:PiCA:deprecated (matlab_issues item 132).
%   2026: legacy = true also keeps the matrices summed over the reference
%       samples (pica averages them, matlab_issues item 212).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('OSET:PiCA:deprecated', ['PiCA has been deprecated and runs the legacy implementation ' ...
    '(pica with legacy = true). Use pica (legacy = false, the default) instead.']);
args = [varargin, cell(1, 2 - numel(varargin))];
[y, W, A] = pica(x, peaks1, args{1 : 2}, true);
