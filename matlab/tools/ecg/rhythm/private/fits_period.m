function ok = fits_period(values, period, tol)
% fits_period - True when, for every phase of the cycle, the values period apart span at most tol.
%
%   A series repeats with this period when the values at the same phase of
%   the cycle (every period-th value from each start) agree within tol. The
%   span is max - min taken as in the Python version (py_max, py_min), and a
%   NaN span is not above tol. MATLAB port of
%   rhythm_repeat_period._fits_period.
%
% Syntax:
%   ok = fits_period(values, period, tol)
%
% Inputs:
%   values: 1 x n series (e.g. RR intervals, ms).
%   period: Period (number of values, >= 1).
%   tol: Largest spread of a phase (unit of values).
%
% Outputs:
%   ok: Logical scalar, true when every phase spans at most tol.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

ok = true;
for r = 1 : period
    phase = values(r : period : end);
    if ~isempty(phase) && py_max(phase) - py_min(phase) > tol
        ok = false;
        return
    end
end
end
