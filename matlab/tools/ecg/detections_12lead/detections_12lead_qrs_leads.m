function out = detections_12lead_qrs_leads(v, window)
% detections_12lead_qrs_leads - QRS window on the average beat of every lead whose QRS can be analysed.
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.qrs_leads); not part of the public API.
%
%   A lead's QRS can be analysed when it has an average beat and numeric QRS
%   onset and offset points, the offset after the onset; other leads are left
%   out. window selects the QRS bounds:
%   - 'union' widens the lead's own window to the record's (global) QRS
%     points, the delineator's own (v.detection_points): a lead's own points
%     can cut a slow terminal S wave or a delta wave (seen on PTB-XL RBBB and
%     WPW records), whereas the global points bound every lead's QRS
%     (earliest onset in any lead to the latest offset in any lead). The
%     lead's own points are kept when the global points are not numeric or not
%     ordered.
%   - 'lead' keeps the lead's own points.
%
% Syntax:
%   out = detections_12lead_qrs_leads(v, window)
%
% Inputs:
%   v: A view of the delineation (detections_12lead_view)
%   window: 'union' or 'lead'
%
% Outputs:
%   out: 1 x n struct array, in the order of v.leads, fields lead (char), beat
%       (1 x samples, the lead's average beat, uV), onset and offset (1-based
%       samples of the average beat, double); 1 x 0 without average beats
%
%   Errors: detections_12lead_qrs_leads:qrs_window, for an unknown window.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~(ischar(window) || isstring(window)) || ~any(strcmp(window, {'union', 'lead'}))
    error('detections_12lead_qrs_leads:qrs_window', 'qrs_window: ''%s'' is not ''union'' or ''lead''', ...
        char(string(window)));
end
% The record's QRS bounds (delineator's own global points), used to widen each lead's window in 'union' mode.
g = v.detection_points;
[g_on, g_on_ok] = detections_12lead_number(g, 'qrs_onset');
[g_off, g_off_ok] = detections_12lead_number(g, 'qrs_offset');
out = struct('lead', {}, 'beat', {}, 'onset', {}, 'offset', {});
% A failed delineation has no average beats: no lead to analyse.
if isempty(v.avg)
    out = reshape(out, 1, 0);
    return
end
for i = 1 : numel(v.leads)
    pts = v.avg_points{i};
    [on, on_ok] = detections_12lead_number(pts, 'qrs_onset');
    [off, off_ok] = detections_12lead_number(pts, 'qrs_offset');
    % Keep only leads with a well-ordered numeric QRS onset and offset.
    if on_ok && off_ok && off > on
        if strcmp(window, 'union') && g_on_ok && g_off_ok && g_off > g_on
            on = min(on, g_on);
            off = max(off, g_off);
        end
        out(end + 1) = struct('lead', v.leads{i}, 'beat', double(v.avg(i, :)), 'onset', on, 'offset', off); %#ok<AGROW>
    end
end
out = reshape(out, 1, []);
end
