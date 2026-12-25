function v = fit_at(x, a, b, order, at)
% fit_at - Value at sample at of the least-squares polynomial of the given
%   order fitted on x(a:b) (1-based, inclusive), for st_level_model.
%
%   st_level_model reads the ST level on a straight line or a quadratic
%   fitted to the ST segment (and, with reference 'pr_line', the reference
%   level on a line fitted to the PR segment) instead of on one noisy
%   sample. The fit's axis starts at 0 on sample a, which keeps the powers
%   of t small; in st_level_model the reading point lies inside [a, b].
%
% Syntax:
%   v = fit_at(x, a, b, order, at)
%
% Inputs:
%   x: The curve (one lead of the average beat), row vector.
%   a, b: The fitted segment (1-based samples).
%   order: Polynomial order.
%   at: The reading sample (1-based).
%
% Outputs:
%   v: The fit's value at sample at.
%
% Revision History:
%   2026: First release (ecg-diagnosis project, R98); MATLAB port of the
%       Python version (st_level_model._fit_at), moved to OSET
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% The axis starts at 0 on the segment's first sample.
t = a : b;
cf = polyfit(t - a, x(a : b), order);
v = polyval(cf, at - a);
end
