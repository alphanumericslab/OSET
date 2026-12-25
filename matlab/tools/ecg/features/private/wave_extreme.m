function [best_v, best_t] = wave_extreme(x, t0, t1, lvl, how)
% wave_extreme - Value against the level and sample index of the extreme on the knots of a window.
%
%   Private helper of ecg_wave_amplitude and ecg_wave_point (Python
%   oset.ecg.features.ecg_wave_amplitude._extreme). On the piecewise-linear signal the
%   extreme of a window lies on one of its knots; the first one is kept on a tie (time
%   order, so that the result does not depend on the platform).
%
% Syntax:
%   [best_v, best_t] = wave_extreme(x, t0, t1, lvl, how)
%
% Inputs:
%   x: The lead, a row vector.
%   t0, t1: Window bounds (fractional 1-based sample indexes, t0 <= t1).
%   lvl: [v0, t0, slope] of piecewise_level.
%   how: 'max', 'min' or 'abs'.
%
% Outputs:
%   best_v: Value of the extreme against the level (signed).
%   best_t: Its sample index (1-based).
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/amplitude.py.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Scan the knots in time order: the window ends and every whole sample between them.
best_v = [];
best_t = [];
best_key = [];
for t = piecewise_breakpoints(t0, t1)
    v = piecewise_sample(x, t) - piecewise_level_at(lvl, t);
    % One ranking key for the three extremes: highest, lowest (negated), farthest from the level.
    switch how
        case 'max'
            key = v;
        case 'min'
            key = -v;
        otherwise
            key = abs(v);
    end
    if isempty(best_v) || key > best_key % strict: a later equal value does not replace the first
        best_v = v;
        best_t = t;
        best_key = key;
    end
end
end
