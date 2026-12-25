function [pm, ok] = rhythm12_marched_p(v, a, rr, p)
% rhythm12_marched_p - P onsets of the marched atrial rhythm of atrial_activity_12lead, for the AV relation of rhythm_analysis_12lead.
%
%   The events on the rhythm and the positions where it puts a P wave hidden
%   in a QRS-T (not those at the ends of the record), when the march was
%   accepted and its cycle is shorter than the march_rr_stat ('median' or
%   'mean') RR interval by more than pp_tol_pct (more P waves than QRS
%   complexes). In 2:1 or higher-grade
%   block every other P wave falls in a QRS or T wave and is not detected;
%   the march of atrial_rhythm_march extends the regular atrial cycle over
%   those positions, so the AV relation sees them. Port of
%   rhythm_analysis_12lead._marched_p.
%
% Syntax:
%   [pm, ok] = rhythm12_marched_p(v, a, rr, p)
%
% Inputs:
%   v: The delineation view (detections_12lead_view)
%   a: The working atrial analysis (detections_12lead_atrial_state), or []
%   rr: RR intervals (ms)
%   p: Struct of the options (pp_tol_pct: percent by which the atrial cycle
%       must be shorter than the RR statistic; march_rr_stat: 'median' or
%       'mean', that RR statistic; march_edge_ms: no inferred P wave within
%       this distance of the record ends, ms)
%
% Outputs:
%   pm: 1 x k marched P onsets (1-based samples; may be empty)
%   ok: False when there is no marched rhythm to use (Python None)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: march_rr_stat ('median' default, or 'mean'): the RR statistic of the test (OSET review)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = detections_12lead_constants();
pm = zeros(1, 0);
ok = false;
if isempty(a) || isempty(a.march) || ~isstruct(a.march)
    return
end
mr = a.march;
if ~isequal(logical(mr.accepted), true) || isempty(rr)
    return
end
% only an atrial rhythm faster than the ventricles has blocked P waves to restore (ventricular cycle: the
% march_rr_stat of the RR intervals)
if strcmp(p.march_rr_stat, 'mean')
    rr_ref = mean(rr);
else
    rr_ref = median(rr);
end
if ~(mr.cycle_ms < (1.0 - p.pp_tol_pct / 100.0) * rr_ref)
    return
end
n = size(v.signals, 2);
% as atrial_rhythm_march's edge_ms: no hidden P wave is inferred near the record ends
edge = p.march_edge_ms * v.fs / c.ms_per_s;
g = reshape(double(mr.grid), 1, []);
ev = reshape(double(mr.event), 1, []);
hd = reshape(logical(mr.hidden), 1, []);
% Detected events on the rhythm, and the excused misses (hidden P waves) away from the record ends.
keep = ~isnan(ev) | (hd & (g - 1 >= edge) & (g - 1 < n - edge));   % the edges on the 0-based grid
pm = g(keep);
ok = true;
end
