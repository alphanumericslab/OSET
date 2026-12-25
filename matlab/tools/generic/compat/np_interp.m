function yq = np_interp(xq, x, y, left, right)
% np_interp - One-dimensional linear interpolation with numpy.interp semantics.
%
%   Piecewise-linear interpolation of the samples (x, y) at the points xq,
%   computed as numpy.interp does: for xq in [x(j), x(j+1)) the value is
%   slope * (xq - x(j)) + y(j) (one fused multiply-add, as numpy's compiled
%   loop), with slope = (y(j+1) - y(j)) / (x(j+1) - x(j))
%   and j the last index with x(j) <= xq; xq equal to a sample point returns
%   its y exactly. Outside the range the result is the constant left (default
%   y(1)) or right (default y(end)); a NaN query gives NaN (with a single
%   sample point, numpy and this helper return y instead). Repeated x values
%   are allowed (as in numpy; MATLAB's interp1 rejects them). x must be
%   increasing (not checked, as in numpy).
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls numpy directly).
%
% Syntax:
%   yq = np_interp(xq, x, y)
%   yq = np_interp(xq, x, y, left, right)
%
% Inputs:
%   xq: Query points (any size).
%   x: Increasing sample points (vector, any orientation, not empty).
%   y: Sample values, a real vector of the length of x.
%   left, right (optional): Values below x(1) and above x(end) ([]: y(1),
%       y(end)).
%
% Outputs:
%   yq: Interpolated values, the size of xq.
%
% Example:
%   % Resample an RR-interval series (s) on a uniform 4 Hz grid
%   tr = [0.8 1.6 2.5 3.3 4.1]; rr = [0.80 0.82 0.90 0.81 0.79];
%   rr4 = np_interp(0 : 0.25 : 4, tr, rr);
%
% References:
%   numpy.interp: https://numpy.org/doc/stable/reference/generated/numpy.interp.html
%
% Revision History:
%   2026: Shared numpy/scipy compatibility helper for the MATLAB ports
%       (ecg-diagnosis project).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~isnumeric(xq) || ~isnumeric(x) || ~isnumeric(y) || ~isreal(x) || ~isreal(xq)
    error('np_interp:input', 'xq, x and y must be numeric (x and xq real)');
end
x = double(x(:));
y = double(y(:));
n = numel(x);
if n == 0
    error('np_interp:empty', 'array of sample points is empty');
end
if numel(y) ~= n
    error('np_interp:length', 'fp and xp are not of the same length.');
end
if nargin < 4 || isempty(left), left = y(1); end
if nargin < 5 || isempty(right), right = y(n); end
sz = size(xq);
xq = double(xq(:));
yq = zeros(numel(xq), 1);
% A single sample point: a step from left to right (numpy's special case).
if n == 1
    yq(:) = y(1);
    yq(xq < x(1)) = left;
    yq(xq > x(1)) = right;
    yq = reshape(yq, sz);
    return
end
% j: 0-based index of the last sample point <= xq (numpy binary_search_with_guess):
% -1 below the range, n above x(end). The bisection runs on all queries at
% once; act marks the ones whose bracket [lo, hi) is not yet a single point.
lo = zeros(numel(xq), 1);
hi = n * ones(numel(xq), 1);
act = lo < hi;
while any(act)
    mid = floor((lo(act) + hi(act)) / 2);
    ge = xq(act) >= x(mid + 1);
    la = lo(act); ha = hi(act);
    la(ge) = mid(ge) + 1;
    ha(~ge) = mid(~ge);
    lo(act) = la; hi(act) = ha;
    act = lo < hi;
end
j = lo - 1;
j(xq > x(n)) = n;                % strictly above the last point
% Out-of-range queries and queries at the last point take constants.
yq(j == -1) = left;
yq(j == n) = right;
yq(j == n - 1) = y(n);
% Interior queries: a query on a sample point returns its y exactly, the
% others the fused slope * (xq - x(j)) + y(j) of numpy's loop.
in = j >= 0 & j < n - 1;
ji = j(in) + 1;                  % 1-based
xi = xq(in);
yi = zeros(size(xi));
exact = x(ji) == xi;
yi(exact) = y(ji(exact));
k = ~exact;
jk = ji(k);
slope = (y(jk + 1) - y(jk)) ./ (x(jk + 1) - x(jk));
v = fma_emul(slope, xi(k) - x(jk), y(jk));
bad = isnan(v);
if any(bad)                      % numpy: if NaN in one direction, try the other
    jb = jk(bad);
    xb = xi(k); xb = xb(bad);
    w = fma_emul(slope(bad), xb - x(jb + 1), y(jb + 1));
    still = isnan(w) & y(jb) == y(jb + 1);
    w(still) = y(jb(still));
    v(bad) = w;
end
yi(k) = v;
yq(in) = yi;
yq(isnan(xq)) = NaN;                 % NaN compares false in the search
yq = reshape(yq, sz);
end
