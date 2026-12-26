function [out, why, judged] = atrial12_select_p(v, a, merged, p)
% atrial12_select_p - The atrial events of discrete P activity (stage 5 of atrial_activity_12lead): atrial_event_select on the candidate events, then a second look for the P wave of a dominant beat still without one.
%
%   _select_p and _fill_missing_p of the Python version. One P wave per beat
%   (the beat's own, else the latest candidate at a PR within
%   select_pr_range_ms); the other candidates only when they lie on the
%   marched atrial rhythm faster than the ventricles (its cycle below
%   (1 - pp_constant_tol_pct/100) times the p.march_select_rr_stat, 'mean'
%   (default) or 'median', of the RR intervals; correlation at least
%   select_rhythm_corr_min) or match the P template outside the QRS-T
%   complexes (at least the selection threshold; select_hidden_corr_min
%   inside them). A P wave in the ST-T residue of the cancellation is
%   dropped.
%
%   The second look (select_fill): a dominant beat left without a P wave (its
%   P wave below the record-wide threshold of the atrial peaks, or the
%   delineation's match below its correlation limit) gets a local P search
%   (detections_12lead_local_p_search) at the median PR of the beats that
%   have one (within select_pr_tol_ms), kept when the P template matches
%   there (at least the threshold). Nothing is added without a P template,
%   with fewer than discrete_min_p beats with a P wave at a PR in
%   select_pr_range_ms, or for a beat whose window starts within
%   select_fill_edge_ms of the record start.
%
% Syntax:
%   [events, why, judged] = atrial12_select_p(v, a, merged, p)
%
% Inputs:
%   v: The view of the delineation (detections_12lead_view)
%   a: The working analysis (atrial12_analysis, with the march of
%       atrial12_classify)
%   merged: n x 3 [onset, corr, from_beat] candidate events
%   p: The parameters of atrial_activity_12lead
%
% Outputs:
%   events: k x 3 [onset (1-based sample), corr, from_beat] selected events,
%       sorted by onset
%   why: 1 x candidates cell of the reasons of atrial_event_select
%   judged: n x 3 [onset, corr, from_beat] candidates given to
%       atrial_event_select, in the order of why: merged plus the P waves of
%       non-dominant beats added here
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: The correlation lag is the parameter p_corr_lag_ms (was a module constant)
%   2026: march_rr_stat ('median' default, or 'mean') is the RR statistic of the test of a marched atrial rhythm
%         faster than the ventricles (was the mean RR) (OSET review)
%   2026 (v5.1.0): The RR statistic of the march test is p.march_select_rr_stat ('mean' by default: more P waves
%         than QRS complexes; the median lost the blocked P waves of Wenckebach sequences longer than 4:3)
%   2026 (v5.1.0): Third output judged, the candidates the reasons belong to (atrial_activity_12lead returns them
%         as candidates)
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = detections_12lead_constants();
fs = v.fs;
nb = numel(v.beats);
rr = rr_interval_series(double([v.beats.r_peak]), fs);
% the march counts only when its atrial cycle is faster than the ventricles (non-conducted P waves, AV block); the
% ventricular cycle is the march_select_rr_stat of the RR intervals (mean by default: 'more P waves than QRS
% complexes' holds when the atrial cycle is below the mean RR; in a Wenckebach sequence the median RR is one of
% the conducted, shortening RR intervals and falls below the PP interval for 5:4 and longer sequences)
if strcmp(p.march_select_rr_stat, 'mean')
    rr_ref = mean(rr);
else
    rr_ref = median(rr);
end
mr = a.march;
nm = size(merged, 1);
rhy = false(nm, 1);
if ~isempty(mr) && mr.accepted && ~isempty(rr) && numel(mr.on_grid) == nm && ...
        mr.cycle_ms < (1.0 - p.pp_constant_tol_pct / 100.0) * rr_ref
    rhy = reshape(logical(mr.on_grid), [], 1);
end
th = select_threshold(a, p);
% the P wave of a beat of another cluster is the beat's P wave when no candidate lies within merge_ms of it and it
% also matches the P template of the average beat (at least th)
if numel(v.beat_p_corr) == nb
    bpc = v.beat_p_corr;
else
    bpc = nan(1, nb);
end
m = p.merge_ms * fs / c.ms_per_s;
% candidates: [onset, corr, from_beat, on_rhythm, beat (1-based; 0 for none)]
core_on = round(a.core_p(:, 2));
items = zeros(nm, 5);
for i = 1 : nm
    b = 0;
    if merged(i, 3)
        k = find(core_on == fix(merged(i, 1)), 1, 'last');   % a Python dict: the last beat of one onset wins
        if ~isempty(k)
            b = a.core_p(k, 1);
        end
    end
    items(i, :) = [merged(i, :), rhy(i), b];
end
for i = 1 : nb
    o = detections_12lead_number(v.beats(i).points, 'p_onset');
    if v.beats(i).normal || isnan(o) || isnan(bpc(i))
        continue
    end
    cr = detections_12lead_corr_at(a, o, fs, p.p_corr_lag_ms);
    if ~any(abs(merged(:, 1) - o) <= m) && isfinite(cr) && cr >= th
        items(end + 1, :) = [round(o), cr, 1, 0, i]; %#ok<AGROW>
    end
end
[~, ix] = sort(items(:, 1));                     % stable, as Python's sort
items = items(ix, :);
% QRS duration of the incomplete-beat rule: the average beat's, else select_default_qrs_ms
gp = v.detection_points;
g_on = detections_12lead_number(gp, 'qrs_onset');
g_off = detections_12lead_number(gp, 'qrs_offset');
if ~isnan(g_on) && ~isnan(g_off)
    qrs_ms = (g_off - g_on) * c.ms_per_s / fs;
else
    qrs_ms = p.select_default_qrs_ms;
end
pt = @(k) arrayfun(@(b) detections_12lead_number(b.points, k), v.beats);
[keep, why] = atrial_event_select(items(:, 1).', items(:, 2).', items(:, 5).', pt('qrs_onset'), pt('qrs_offset'), ...
    pt('t_offset'), fs, size(v.signals, 2), 'on_rhythm', logical(items(:, 4).'), ...
    'hidden', atrial12_hidden_mask(v, p, true), 'corr_min', th, 'hidden_corr_min', p.select_hidden_corr_min, ...
    'rhythm_corr_min', p.select_rhythm_corr_min, 'pr_range_ms', p.select_pr_range_ms, ...
    'pr_tol_ms', p.select_pr_tol_ms, 'qrs_ms', qrs_ms, 'edge_ms', p.select_edge_ms);
out = items(keep, 1 : 3);
why = reshape(why, 1, []);
judged = items(:, 1 : 3);                        % the candidates the reasons belong to
% second look for the P wave of a dominant beat the record-wide threshold missed
if p.select_fill
    out = fill_missing_p(v, a, out, th, p);
end
end

function th = select_threshold(a, p)
% The correlation of a non-conducted P wave with the P template: select_corr_min, else the one-morphology limit
th = p.select_corr_min;
if isempty(th)
    if ~isempty(a.tpl)
        th = p.p_consistent_corr;
    else
        th = p.p_self_consistent_corr;
    end
end
end

function out = fill_missing_p(v, a, events, th, p)
% A dominant beat left without a P wave: a local P search at the median PR of the beats that have one, kept when
% the P template matches there (see the description)
c = detections_12lead_constants();
fs = v.fs;
out = events;
if isempty(a.tpl) || isempty(events)
    return
end
po = events(:, 1).';
q = arrayfun(@(b) detections_12lead_number(b.points, 'qrs_onset'), v.beats);
% the PR of every beat with a P wave in the PR range, and the dominant beats with none
prs = zeros(1, 0);
miss = zeros(1, 0);
for i = 1 : numel(v.beats)
    if isnan(q(i))
        continue
    end
    if i > 1 && ~isnan(q(i - 1))
        lo = q(i - 1);
    else
        lo = -Inf;
    end
    j = find(po > lo & po < q(i));
    if ~isempty(j)
        val = (q(i) - po(j(end))) * c.ms_per_s / fs;
        if p.select_pr_range_ms(1) <= val && val <= p.select_pr_range_ms(2)
            prs(end + 1) = val; %#ok<AGROW>
        end
    elseif v.beats(i).normal
        miss(end + 1) = i; %#ok<AGROW>
    end
end
if numel(prs) < p.discrete_min_p || isempty(miss)
    return
end
pr = median(prs);
tol = p.select_pr_tol_ms;
% a local search in the PR window of each such beat, then the template check
for i = miss
    lo = q(i) - (pr + tol) * fs / c.ms_per_s;
    hi = q(i) - (pr - tol) * fs / c.ms_per_s;
    if lo - 1 < p.select_fill_edge_ms * fs / c.ms_per_s       % 0-based sample, as the Python edge test
        continue
    end
    o = detections_12lead_local_p_search(a, lo, hi + round(p.select_fill_extend_s * fs), fs);
    if isnan(o) || ~(lo <= o && o <= hi)
        continue
    end
    cr = detections_12lead_corr_at(a, o, fs, p.p_corr_lag_ms);
    if isfinite(cr) && cr >= th
        out(end + 1, :) = [fix(o), cr, 0]; %#ok<AGROW>
    end
end
[~, ix] = sort(out(:, 1));
out = out(ix, :);
end
