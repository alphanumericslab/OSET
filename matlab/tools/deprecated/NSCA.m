function [y, W, A, B, C] = NSCA(x, I, J)
% NSCA - Deprecated: use nsca instead.
%
%   NSCA(x, I, J) calls nsca(x, I, J, [], true): the implementation before
%   2026 (legacy = true; eig without regularization of the second
%   covariance matrix). The new nsca (legacy = false, the default) gives the
%   same results when that matrix is positive definite.
%
% Revision History:
%   2026: Calls nsca with legacy = true; warning identifier
%       OSET:NSCA:deprecated (matlab_issues item 132).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('OSET:NSCA:deprecated', ['NSCA has been deprecated and runs the legacy implementation ' ...
    '(nsca with legacy = true). Use nsca (legacy = false, the default) instead.']);
[y, W, A, B, C] = nsca(x, I, J, [], true);
