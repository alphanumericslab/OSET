function deg = morph12_p_terminal_axis(v, terminal_ms)
% morph12_p_terminal_axis - Frontal axis (deg) of the terminal P wave (port of _terminal_axis of ecg_morphology_p_12lead).
%
%   In I and aVF, the mean level over the last terminal_ms of the P wave,
%   against the level at P onset, is the projection of the terminal P vector
%   on the lead; the two projections give the frontal axis (ecg_frontal_axis).
%   The P points are the record's (detection points) where given, else the
%   lead's own: the record's points come from the multilead curves, one
%   window for I and aVF, so both projections share it.
%
% Syntax:
%   deg = morph12_p_terminal_axis(v, terminal_ms)
%
% Inputs:
%   v: A view of the delineation (detections_12lead_view)
%   terminal_ms: The terminal P wave: its last this many ms (ms)
%
% Outputs:
%   deg: The axis (deg); NaN without leads I and aVF, without a P wave in
%       either, or when the axis is undefined (both projections zero)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = detections_12lead_constants();
deg = NaN;
g = v.detection_points;
if ~isstruct(g)
    g = struct();
end
vals = zeros(1, 2);
names = {'I', 'aVF'};
for j = 1 : 2
    k = find(strcmp(v.leads, names{j}), 1);
    if isempty(v.avg) || isempty(k)
        return
    end
    pts = v.avg_points{k};
    [on, on_ok] = detections_12lead_number(point_source(g, pts, 'p_onset'), 'p_onset');
    [off, off_ok] = detections_12lead_number(point_source(g, pts, 'p_offset'), 'p_offset');
    if ~(on_ok && off_ok && off > on)
        return
    end
    x = double(v.avg(k, :));
    on = round(on);
    off = round(off);
    % the terminal window never starts before P onset (P waves shorter than terminal_ms)
    lo = max(off - round(terminal_ms * v.fs / c.ms_per_s), on);
    vals(j) = mean(x(lo : min(off, numel(x)))) - x(on);     % min: Python slicing stops at the end of the beat
end
a = ecg_frontal_axis(vals(1), vals(2));
if isfinite(a)
    deg = a;
end
end

function s = point_source(g, pts, name)
% point_source - The struct a P point is read from: the record's points g when they hold the field name
% (even if its value is missing), else the lead's own points pts, as Python's g.get(name, pts.get(name)).
if isfield(g, name)
    s = g;
else
    s = pts;
end
end
