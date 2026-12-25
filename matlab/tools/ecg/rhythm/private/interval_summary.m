function [mean_v, sd, cv, rng, rng_pct] = interval_summary(vals)
% interval_summary - Mean, sample SD, CV, range and range in percent of the mean of a series (NaN where not defined).
%
%   Descriptive statistics of a series of intervals for rhythm_regularity:
%   the arithmetic mean, the sample standard deviation (n - 1), the
%   coefficient of variation sd / mean, and the range max - min, also in
%   percent of the mean. Port of rhythm_regularity._summary of the Python
%   version (renamed: summary is a MATLAB function); sums and extrema are
%   taken left to right as in Python (py_sum, py_max, py_min), so that the
%   two versions agree to the last bit.
%
% Syntax:
%   [mean_v, sd, cv, rng, rng_pct] = interval_summary(vals)
%
% Inputs:
%   vals: 1 x n intervals (ms).
%
% Outputs:
%   mean_v: Mean (NaN for no value).
%   sd: Sample SD (n - 1; NaN with fewer than two values).
%   cv: sd / mean_v (NaN when either is NaN or the mean is 0).
%   rng: Longest minus shortest value (NaN with fewer than two values).
%   rng_pct: rng in percent of the mean (NaN with fewer than two values or a zero mean).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

PCT = 100.0; % percent per unit
n = numel(vals);
% Sample SD (n - 1); the SD, the range and its percentage need two intervals.
if n > 0
    mean_v = py_sum(vals)/n; % left to right, as Python sum
else
    mean_v = NaN;
end
if n >= 2
    sd = sqrt(py_sum((vals - mean_v).^2)/(n - 1));
else
    sd = NaN;
end
if isnan(sd) || isnan(mean_v) || mean_v == 0
    cv = NaN;
else
    cv = sd/mean_v;
end
if n >= 2
    rng = py_max(vals) - py_min(vals);
else
    rng = NaN;
end
if n < 2 || mean_v == 0
    rng_pct = NaN;
else
    rng_pct = (py_max(vals) - py_min(vals))/mean_v*PCT;
end
end
