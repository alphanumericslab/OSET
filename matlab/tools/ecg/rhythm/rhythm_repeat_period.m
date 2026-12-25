function period = rhythm_repeat_period(values, tol, max_period, opts)
% rhythm_repeat_period - Smallest period (1 to max_period) with which a beat series repeats within a tolerance.
%
%   Period 1: constant, 2: alternating long-short, 3: a cycle of three. On
%   RR intervals this tells a regular rhythm (period 1) from group beating:
%   bigeminy or 3:2 Wenckebach give period 2, trigeminy or 4:3 conduction
%   period 3.
%   Every value agrees within tol with all the values a whole number of
%   periods away (for each phase of the cycle the largest minus the smallest
%   value is at most tol). A period counts only when the series holds at
%   least min_cycles full cycles of it. NaN when no period fits or the series
%   has fewer than min_cycles values. The values are taken in their order in
%   the series; gaps in the beat index are not looked at. The tolerance and
%   the longest period are the caller's choice and have no default. The values
%   should be finite: as in Python max and min, a NaN makes the spread test
%   depend on its position in the phase.
%
%   The period is a number of values (beats); the tolerance is in the unit
%   of the series (e.g. ms for RR intervals).
%
%   See also: rhythm_runs
%
% Syntax:
%   period = rhythm_repeat_period(values, tol, max_period)
%   period = rhythm_repeat_period(values, tol, max_period, min_cycles=2)
%
% Inputs:
%   values: The series (e.g. RR intervals in ms), in beat order, any
%       orientation.
%   tol: Largest spread of a phase, in the series unit (>= 0).
%   max_period: Longest period looked for (>= 1).
%   Name-Value options (defaults in brackets):
%       min_cycles: Fewest full cycles a period must have in the series [2].
%
% Outputs:
%   period: The period in beats; NaN when none fits or the series is too
%       short.
%
% Example:
%   % Ventricular bigeminy: short coupling and long compensatory RR intervals (ms).
%   rr = [520 1080 530 1070 515 1085];
%   period = rhythm_repeat_period(rr, 40, 3);   % 2
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/more_seriesperiod.py (fits_period, repeat_period).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    values {mustBeNumericOrLogical}
    tol (1,1) double
    max_period (1,1) double
    opts.min_cycles (1,1) double = 2 % cycles: default of more_seriesperiod.repeat_period
end

min_cycles = opts.min_cycles;
if max_period < 1 || min_cycles < 1
    error('rhythm_repeat_period:period', 'max_period and min_cycles must be at least 1');
end
if tol < 0
    error('rhythm_repeat_period:tol', 'tol must not be negative');
end
v = vec(values);
period = NaN;
% Too short to compare even period 1 over min_cycles values.
if numel(v) < min_cycles
    return
end
% Smallest period first, so a constant series reads as period 1 rather than any multiple of it.
for p = 1 : max_period
    if numel(v) < p*min_cycles
        break % longer periods have fewer than min_cycles full cycles too
    end
    if fits_period(v, p, tol)
        period = p;
        return
    end
end
end
