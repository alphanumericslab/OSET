function first = runs_below(v, th, start, step, stop, k)
% runs_below - First sample of the first run of k samples below a threshold
%
%   Walks from start by step (+1 or -1) toward stop (inclusive) and returns the first
%   sample i where v stays below th for k samples (i, i + step, ...). A wave boundary
%   needs such a run (iso_ms) so that a single low sample inside the wave does not end
%   it; the caller takes i - step (the last sample above) as the boundary. [] when no
%   run is found before stop.
%
% Syntax:
%   first = runs_below(v, th, start, step, stop, k)
%
% Inputs:
%   v: Curve (vector), e.g. a wave's envelope on the average-beat axis
%   th: Threshold (units of v)
%   start, stop: First and last samples of the walk (1-based)
%   step: +1 (forward) or -1 (backward)
%   k: Run length (samples)
%
% Outputs:
%   first: Sample index (1-based) or []
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%         sync with it (fixes, help text and comments)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% cnt counts the current run below the threshold; first is where that run started.
i = start;
cnt = 0;
first = [];
while (step < 0 && i >= stop) || (step > 0 && i <= stop)
    if v(i) < th
        if cnt == 0
            first = i;
        end
        cnt = cnt + 1;
        if cnt >= k
            return
        end
    else
        cnt = 0;
    end
    i = i + step;
end
first = [];   % the walk reached stop without a full run
end
