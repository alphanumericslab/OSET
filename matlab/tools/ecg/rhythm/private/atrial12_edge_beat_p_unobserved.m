function tf = atrial12_edge_beat_p_unobserved(v, min_events)
% atrial12_edge_beat_p_unobserved - Whether the first beat's P wave was not observed because its atrial window lies before the record start (atrial_activity_12lead).
%
%   _edge_beat_p_unobserved of the Python version. True when the first
%   beat's P onset is not delineated, its QRS onset is closer to the record
%   start than the median PR (samples; the upper middle value for an even
%   count) of the other beats, and every other beat with a QRS onset has a
%   delineated P onset. Such a beat is unobserved, not a beat without a P
%   wave.
%
% Syntax:
%   tf = atrial12_edge_beat_p_unobserved(v, min_events)
%
% Inputs:
%   v: The view of the delineation (detections_12lead_view)
%   min_events: Fewest beats (count; min_atrial_events of
%       atrial_activity_12lead)
%
% Outputs:
%   tf: True or false; [] with fewer than min_events beats
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: The fewest beats is the caller's min_events (min_atrial_events; was the module constant MIN_EVENTS)
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

tf = [];
nb = numel(v.beats);
if nb < min_events
    return
end
% The PR intervals (samples, sorted) of the other beats that have both a QRS onset and a P onset.
q = arrayfun(@(b) detections_12lead_number(b.points, 'qrs_onset'), v.beats);
po = arrayfun(@(b) detections_12lead_number(b.points, 'p_onset'), v.beats);
rest = 1 + find(~isnan(q(2 : end)));
prs = sort(q(rest(~isnan(po(rest)))) - po(rest(~isnan(po(rest)))));
% The first beat's P wave would lie before the record start when its QRS onset is nearer the start than the median
% PR (the upper middle value for an even count); q(1) - 1: the 0-based QRS onset is the distance from the record start
tf = ~isnan(q(1)) && isnan(po(1)) && ~isempty(prs) && all(~isnan(po(rest))) ...
    && q(1) - 1 < prs(floor(numel(prs) / 2) + 1);
end
