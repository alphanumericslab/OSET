function m = np_median(x)
% np_median - Median of a vector as numpy.median computes it: the middle value,
%   or (a + b) / 2 of the two middle values.
%
%   MATLAB's median rounds the mean of the two middle values differently from
%   numpy (in about 1 case in 8), which would move the outlier gate and the
%   robust statistics of the BLUE fusion by one unit in the last place.
%
% Syntax:
%   m = np_median(x)
%
% Inputs:
%   x: Numeric vector without NaN (any orientation)
%
% Outputs:
%   m: The median (NaN for an empty x)
%
% References:
%   numpy.median: https://numpy.org/doc/stable/reference/generated/numpy.median.html
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

n = numel(x);
if n == 0
    m = NaN;
    return
end
s = sort(double(x(:)));
k = floor(n / 2);
if mod(n, 2)
    m = s(k + 1);
else
    m = (s(k) + s(k + 1)) / 2;
end
end
