function off = lead_off_past_turn(xl, al, off, g_end, stop, th, k, base, return_uv)
% lead_off_past_turn - Moves a lead's QRS offset past the extremum of a terminal
%   deflection that is still returning to the baseline
%
%   A lead's QRS offset is where its terminal deflection returns to the baseline or
%   flattens, not the extremum of that deflection. The slope rule (runs_below) also
%   stops at the broad nadir of a wide S wave (complete RBBB, lead I: |slope| below its
%   threshold for iso_ms at the bottom of the S), which would cut the S short. A
%   candidate off is kept when the lead lies within return_uv of its level at the QRS
%   onset (base), or when, up to the global QRS offset g_end, the lead does not move
%   back toward that level by more than return_uv (flattened: a plateau, an elevated J
%   point); otherwise the deflection is still returning, and the offset moves to the
%   earlier of where the lead is back within return_uv of base and where, after the
%   slope al has risen above th again, it next stays below th for k samples (up to
%   stop; kept when neither is found).
%
% Syntax:
%   off = lead_off_past_turn(xl, al, off, g_end, stop, th, k, base, return_uv)
%
% Inputs:
%   xl: The lead (low-passed, uV), vector
%   al: Absolute slope of the lead (uV/ms), vector
%   off: Candidate offset (1-based sample)
%   g_end: Global QRS offset (1-based sample)
%   stop: Last sample of the search (1-based)
%   th: Slope threshold (uV/ms)
%   k: Run length (samples)
%   base: Lead level at the global QRS onset (uV)
%   return_uv: Return amplitude (uV)
%
% Outputs:
%   off: The lead's QRS offset (1-based sample)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Each pass moves the offset forward; the bound on the passes only guards the loop.
for it = 1 : numel(xl) %#ok<FXUP>
    dev = xl(off) - base;   % deflection from the onset level (uV)
    % Back at the baseline, or past the global QRS offset: the offset stands.
    if abs(dev) <= return_uv || off >= g_end
        return
    end
    back = sign(dev) * (dev - (xl(off + 1 : g_end) - base));   % movement toward the base level
    % The lead does not move back toward the baseline before the global offset: flattened, the offset stands.
    if isempty(back) || max(back) <= return_uv
        return
    end
    % The deflection is still returning: candidates after the slope has risen above the threshold again.
    up = find(al(off + 1 : stop) >= th, 1);
    if isempty(up)
        return
    end
    f = runs_below(al, th, off + up, +1, stop, k);
    ends = [];
    if ~isempty(f)
        ends(end + 1) = f - 1;          %#ok<AGROW> where the slope flattens again
    end
    near = find(abs(xl(off + 1 : stop) - base) <= return_uv, 1);
    if ~isempty(near)
        ends(end + 1) = off + near;     %#ok<AGROW> where the lead is back at its base level
    end
    % The earlier of the two candidates; none later than the current offset: it stands.
    ends = ends(ends > off);
    if isempty(ends)
        return
    end
    off = min(ends);
end
end
