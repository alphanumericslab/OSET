function v = np_percentile(x, q)
% np_percentile - Percentile with numpy's default 'linear' method (numpy.percentile).
%
%   The percentile of the flattened data with numpy.percentile's default
%   method ('linear'): the sorted data are interpolated at the 0-based
%   virtual index (n - 1) * q / 100, with numpy's two-sided interpolation
%   formula (a + (b - a) * g below g = 0.5, b - (b - a) * (1 - g) from 0.5).
%   MATLAB's prctile uses another definition ((i - 0.5) / n positions), so
%   its values differ. As in numpy (axis=None), any NaN makes the result NaN.
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls numpy directly).
%
% Syntax:
%   v = np_percentile(x, q)
%
% Inputs:
%   x: Real numeric array, not empty (flattened, like numpy with axis=None).
%   q: Percentile(s) in percent, 0 to 100 (scalar or array).
%
% Outputs:
%   v: Percentile(s), the size of q, in the units of x.
%
% Example:
%   % Robust amplitude range of an ECG lead (5th to 95th percentile)
%   ecg = randn(1, 5000);
%   r = np_percentile(ecg, [5 95]);
%
% References:
%   numpy.percentile: https://numpy.org/doc/stable/reference/generated/numpy.percentile.html
%   Hyndman RJ, Fan Y. Sample quantiles in statistical packages. The American
%   Statistician. 1996;50(4):361-365 (method 7), doi:10.1080/00031305.1996.10473566.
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

if ~(isnumeric(x) || islogical(x)) || ~isreal(x) || isempty(x)
    error('np_percentile:input', 'x must be a non-empty real numeric array');
end
if ~isnumeric(q) || ~isreal(q) || any(isnan(q(:))) || any(q(:) < 0 | q(:) > 100)
    error('np_percentile:q', 'Percentiles must be in the range [0, 100]');
end
s = sort(double(x(:)));
n = numel(s);
v = zeros(size(q));
if any(isnan(s))
    v(:) = NaN;
    return
end
% Each percentile: linear interpolation between the order statistics
% around the virtual index, with numpy's two-sided formula (the sum is
% anchored on the nearer neighbour, which changes the rounding).
for i = 1 : numel(q)
    vi = (n - 1) * (double(q(i)) / 100);       % 0-based virtual index
    lo = min(max(floor(vi), 0), n - 1);
    hi = min(lo + 1, n - 1);                 % q = 100 has no upper neighbour
    g = vi - floor(vi);
    a = s(lo + 1);
    b = s(hi + 1);
    d = b - a;
    if g >= 0.5
        v(i) = b - d * (1 - g);
    else
        v(i) = a + d * g;
    end
end
end
