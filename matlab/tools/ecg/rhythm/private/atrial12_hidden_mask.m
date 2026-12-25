function m = atrial12_hidden_mask(v, p, with_first)
% atrial12_hidden_mask - Samples where a P wave may be hidden by a ventricular complex (atrial_activity_12lead).
%
%   _hidden_mask and _hidden_with_first of the Python atrial_activity_12lead.
%   Every beat's QRS onset - hide_pre_ms to its T offset (QRS onset + hide_t_ms without
%   one, never beyond the next QRS onset; a beat without a QRS onset starts
%   hide_lead_in_s before its R peak). There an atrial wave may be hidden or
%   distorted by the ventricular complex, so the march and the selection do
%   not require it to be visible.
%
%   With with_first, also the ST-T of the beat before the record: from one
%   median RR before the first QRS onset (less hide_pre_ms) to the dominant
%   beat's T offset after it (global points; hide_t_ms without them), never
%   beyond the first QRS onset. A P wave at the record start may lie in that
%   unseen beat's T wave.
%
%   The sample arithmetic is done on 0-based samples, as in the Python
%   version, so that every rounding (half away from zero) is the same.
%
% Syntax:
%   m = atrial12_hidden_mask(v, p)
%   m = atrial12_hidden_mask(v, p, with_first)
%
% Inputs:
%   v: The view of the delineation (detections_12lead_view)
%   p: The parameters of atrial_activity_12lead
%   with_first: Add the ST-T of the beat before the record (default false)
%
% Outputs:
%   m: 1 x samples logical mask over the record
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3
    with_first = false;
end
c = detections_12lead_constants();
n = size(v.signals, 2);
m = false(1, n);
fs = v.fs;
nb = numel(v.beats);
% 0-based points (NaN where not delineated), so that the sample arithmetic and its rounding match Python.
on = arrayfun(@(b) detections_12lead_number(b.points, 'qrs_onset'), v.beats) - 1;
toff = arrayfun(@(b) detections_12lead_number(b.points, 't_offset'), v.beats) - 1;
r = double([v.beats.r_peak]) - 1;
% Every beat: from hide_pre_ms before its QRS onset to its T offset, cut at the next QRS onset so that a late or
% default T offset never runs into the next beat.
for i = 1 : nb
    if isnan(on(i))
        q = r(i) - round(p.hide_lead_in_s * fs);
    else
        q = on(i);
    end
    if isnan(toff(i))
        e = round(q + p.hide_t_ms * fs / c.ms_per_s);
    else
        e = round(toff(i));
    end
    if i < nb
        if isnan(on(i + 1))
            nq = r(i + 1);
        else
            nq = on(i + 1);
        end
        e = min(e, round(nq));
    end
    % both ends clipped to the record: a negative end would count from the record's end
    m = set_range(m, max(round(q - p.hide_pre_ms * fs / c.ms_per_s), 0), max(min(e, n), 0));
end
if ~with_first || nb == 0
    return
end
% The beat before the record: its QRS onset one median RR before the first one, its T wave as long as the
% dominant beat's (QRS onset to T offset of the global points), cut at the first QRS onset.
if isnan(on(1))
    q0 = r(1) - round(p.hide_lead_in_s * fs);
else
    q0 = on(1);
end
if nb < 2
    return
end
vq = q0 - median(diff(r));
gp = v.detection_points;
g_t = detections_12lead_number(gp, 't_offset');
g_q = detections_12lead_number(gp, 'qrs_onset');
if ~isnan(g_t) && ~isnan(g_q)
    vt = vq + (g_t - g_q);
else
    vt = vq + p.hide_t_ms * fs / c.ms_per_s;
end
vt = min(vt, q0);
if vt > 0
    m = set_range(m, max(round(vq - p.hide_pre_ms * fs / c.ms_per_s), 0), round(vt));
end
end

function m = set_range(m, s0, s1)
% set_range - Python m[s0:s1] = True on a MATLAB logical row: s0 and s1 are 0-based, s1 exclusive, a
% negative s1 counts from the end, and an empty range leaves m unchanged.
n = numel(m);
if s1 < 0
    s1 = max(n + s1, 0);
end
s1 = min(s1, n);
if s1 > s0
    m(s0 + 1 : s1) = true;
end
end
