function j = first_valley(v, a, b, th, rise, rise_ratio)
% first_valley - First valley of a velocity curve below a threshold
%
%   The first valley of v below th in the samples [a, b] (1-based, inclusive). A
%   valley is a local minimum below th after which v rises to rise_ratio (unitless,
%   default 1.5) times its value within rise samples (default 10): a valley, not a
%   shoulder of a slowly falling curve. Used to end the QRS at the deep velocity
%   minimum before a steep ST-T segment, where the velocity never stays below the
%   run-below threshold long enough for the usual rule to end the QRS.
%
% Syntax:
%   j = first_valley(v, a, b, th)
%   j = first_valley(v, a, b, th, rise, rise_ratio)
%
% Inputs:
%   v: Velocity curve (vector)
%   a, b: Search range (1-based samples)
%   th: Threshold
%   rise: Samples within which the curve must rise (default 10)
%   rise_ratio: Rise factor (unitless, default 1.5)
%
% Outputs:
%   j: Sample index of the valley (1-based) or []
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 5 || isempty(rise), rise = 10; end
if nargin < 6 || isempty(rise_ratio), rise_ratio = 1.5; end
n = numel(v);
% The first and last samples have no two neighbours and cannot be a local minimum.
for j = max(2, a) : min(n - 1, b)
    % Local minimum below th, then a rise (1e-9 so that a zero minimum on a flat curve does not count).
    if v(j) < th && v(j) <= v(j - 1) && v(j) <= v(j + 1) && ...
            max(v(j : min(n, j + rise))) >= rise_ratio * v(j) + 1e-9
        return
    end
end
j = [];
end
