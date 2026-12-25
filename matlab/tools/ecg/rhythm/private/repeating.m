function out = repeating(f, period, min_cycles)
% repeating - Stretches of whole cycles (period - 1 unflagged beats, then a flagged one) as [start, cycles] rows.
%
%   Private helper of rhythm_runs, kind 'repeating' (rhythm_runs._repeating
%   of the Python version). A cycle is period - 1 unflagged beats followed by
%   a flagged one, e.g. with the flags of the ectopic beats, period 2 is
%   bigeminy (normal, ectopic, normal, ectopic ...) and period 3 trigeminy.
%   The sequence is scanned beat by beat; at the first cycle found, every
%   following back-to-back cycle is taken into the same stretch and the
%   scan resumes after it, so stretches do not overlap. Stretches of fewer
%   than min_cycles cycles are dropped.
%
% Syntax:
%   out = repeating(f, period, min_cycles)
%
% Inputs:
%   f: 1 x n logical flags, one per beat.
%   period: Cycle length (beats, >= 2).
%   min_cycles: Fewest cycles of a stretch.
%
% Outputs:
%   out: m x 2 matrix of [1-based first beat, number of cycles]; 0 x 2 when
%       there is none.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

out = zeros(0, 2);
n = numel(f);
i = 1;
% Scan beat by beat; at a cycle, take every following cycle and jump past them, so stretches do not overlap.
while i <= n
    if cycle_at(f, i, period, n)
        start = i;
        cycles = 0;
        while cycle_at(f, i, period, n)
            cycles = cycles + 1;
            i = i + period;
        end
        if cycles >= min_cycles
            out(end + 1, :) = [start, cycles]; %#ok<AGROW>
        end
    else
        i = i + 1;
    end
end
end

function ok = cycle_at(f, j, period, n)
% cycle_at - A cycle starts at j when it fits in the sequence, its first period - 1 beats are unflagged and its last flagged.
ok = j + period - 1 <= n && ~any(f(j : j + period - 2)) && f(j + period - 1); % 1-based j
end
