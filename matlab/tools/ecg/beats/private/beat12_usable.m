function out = beat12_usable(v, pacing, quality, p)
% beat12_usable - Per beat true when it is fit for measurement (the usable flag of beat_classify_12lead).
%
%   A beat is usable when its QRS correlates with its shape cluster's template
%   at least usable_min_corr (no QRS distorted by noise), and fewer than
%   usable_artifact_share of the present independent leads have artifact in
%   the 1-s window of its R-peak (the stroke count of sqi_ecg_12lead). The
%   linearly independent leads I, II, V1-V6 are used (a derived limb lead
%   repeats I and II; all leads when none of them is delineated); without
%   quality all of them count as present. With a quality in which no lead is
%   present, no beat is usable (nothing was recorded to measure). With leads
%   present but no independent one (e.g. only aVR, aVL, aVF), the share is
%   taken over the present leads, derived ones included. These fallbacks keep
%   the artifact test on recorded leads: a share over leads that are not
%   present would be 0 and let the correlation alone decide. Port of
%   beat_classify_12lead._usable.
%
% Syntax:
%   out = beat12_usable(v, pacing, quality, p)
%
% Inputs:
%   v: The delineation view (detections_12lead_view, with the recorded ECG)
%   pacing: The output struct of pacing_analysis_12lead, or []
%   quality: The output struct of sqi_ecg_12lead, or []
%   p: Struct of the options (usable_min_corr, usable_artifact_share,
%       stroke_uv, strokes_per_s, stroke_counts_as, mains_hz, mains_q)
%
% Outputs:
%   out: 1 x beats logical (all false when quality marks no lead present)
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project); MATLAB port
%   2026: A quality with no lead present makes every beat unusable (all
%       leads were counted as present); with leads present but no
%       independent one, the artifact share is over the present leads,
%       derived ones included
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = detections_12lead_constants();
nb = numel(v.beats);
has_quality = ~isempty(quality) && isstruct(quality) && isfield(quality, 'present');
% A quality that marks no lead present: nothing was recorded, so no beat is fit for measurement
if has_quality && ~any(logical(quality.present))
    out = false(1, nb);
    return
end
corr = v.cluster_corr;
if numel(corr) ~= nb
    corr = ones(1, nb);
end
% Leads of the artifact test: the independent leads I, II, V1-V6 (all leads when none is delineated)
[is, rows] = ismember(c.independent, v.leads);
rows = rows(is);
if isempty(rows)
    rows = 1 : numel(v.leads);
end
% Leads present but no independent one: the share over the present leads, derived ones included
if has_quality && ~any(logical(quality.present(rows)))
    rows = 1 : numel(v.leads);
end
[art, ~, starts] = detections_12lead_artifact_windows(v.raw, v.fs, pacing, p.stroke_uv, p.strokes_per_s, ...
    p.stroke_counts_as, p.mains_hz, p.mains_q);
art = art(rows, :);
present = true(1, numel(rows));
if has_quality
    qp = logical(quality.present);
    present = qp(rows);
end
% Per beat: the 1-s artifact window that holds its R-peak, and the share of present leads with artifact there
out = false(1, nb);
nw = numel(starts);
for i = 1 : nb
    w = min(max(sum(starts <= v.beats(i).r_peak), 1), max(nw, 1));   % searchsorted right - 1, clipped (1-based)
    if size(art, 2) && any(present)
        share = mean(art(present, w));
    else
        share = 0.0;
    end
    out(i) = corr(i) >= p.usable_min_corr && share < p.usable_artifact_share;
end
end
