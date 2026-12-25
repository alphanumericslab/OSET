function m = median_mid(vals)
% median_mid - Median of a non-empty vector: the middle value, or the mean of the two middle values for an even count.
%
%   MATLAB port of _rhythm_common.median (renamed: median is a MATLAB
%   function). The mean of the two middle values is computed as (a + b)/2, in
%   the same order of operations as the Python version, so that both give the
%   same floating-point result.
%
% Syntax:
%   m = median_mid(vals)
%
% Inputs:
%   vals: Non-empty numeric vector.
%
% Outputs:
%   m: The median.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

s = sort(vals);
n = numel(s);
if mod(n, 2)
    m = s((n + 1)/2);
else
    m = (s(n/2) + s(n/2 + 1))/2.0;
end
end
