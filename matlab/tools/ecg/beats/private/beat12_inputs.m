function bi = beat12_inputs(v, a, p)
% beat12_inputs - Per-beat inputs of the beat classifier of beat_classify_12lead.
%
%   Returns, per beat, the QRS onset and end (samples), the QRS duration
%   (ms), the PR interval (ms), the P wave's template correlation and
%   whether it is a distinct premature P wave. A beat without a delineated
%   QRS onset gets its cluster's median onset-to-R distance (the distance
%   belongs to the QRS shape, which the beats of a cluster share). The P
%   wave of a beat is the latest atrial event of atrial_activity_12lead
%   between the previous QRS onset and the beat's QRS onset (the one that
%   may conduct it). It is distinct (p_clear) when it lies after the
%   previous beat's T end, not hidden in it, and comes early on the atrial
%   cycle: its PP interval below p_premature_ratio times the sinus PP (the
%   median PP between consecutive dominant beats, else of all the events).
%   Without atrial events PR and correlation are NaN and every P wave counts
%   as distinct (the classifier's default; with no PR the flag never decides
%   a class). Port of beat_classify_12lead._beat_inputs.
%
% Syntax:
%   bi = beat12_inputs(v, a, p)
%
% Inputs:
%   v: The delineation view (detections_12lead_view)
%   a: The working atrial analysis (detections_12lead_atrial_state), or []
%   p: Struct of the options (p_premature_ratio, unitless PP ratio)
%
% Outputs:
%   bi: Struct with fields r, labels, qrs_onset, qrs_offset (1-based samples,
%       NaN missing), qrs_ms, pr_ms, p_corr (1 x beats), p_clear (1 x beats
%       logical) and atrial (the atrial activity label, [] without one)
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project); MATLAB port
%   2026: The atrial (P-wave) prematurity test uses p_premature_ratio (was
%       premature_ratio, the ventricular RR-ratio limit)
%   2026 (v5.1.0): An incomplete beat (label 0: no cluster, no points) gets
%       the dominant cluster's median onset-to-R distance, kept inside the
%       record
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = detections_12lead_constants();
nb = numel(v.beats);
r = double([v.beats.r_peak]);
labels = v.labels;
if numel(labels) ~= nb
    labels = ones(1, nb);                       % one cluster (1-based; Python 0)
end
on = arrayfun(@(b) detections_12lead_number(b.points, 'qrs_onset'), v.beats);
off = arrayfun(@(b) detections_12lead_number(b.points, 'qrs_offset'), v.beats);
% A beat without a delineated QRS onset: its cluster's median distance from the R-peak (the onset-to-R distance
% belongs to the QRS shape, which the beats of a cluster share; the median is robust to a mis-delineated member)
for k = unique(labels)
    m = labels == k;
    d = on(m) - r(m);
    if any(isfinite(d))
        fill = median(d(isfinite(d)));          % numpy nanmedian
        f = m & ~isfinite(on);
        on(f) = r(f) + fill;
    end
end
% An incomplete beat (label 0: no cluster, no points) gets the dominant cluster's median distance, kept inside the
% record: the beat is still a QRS complex of the record for the RR and PR relations of its neighbors
d0 = on(labels == 1) - r(labels == 1);
inc = labels < 1 & ~isfinite(on);
if any(inc) && any(isfinite(d0))
    on(inc) = min(max(r(inc) + median(d0(isfinite(d0))), 1), size(v.signals, 2));
end
qrs = (off - on) * c.ms_per_s / v.fs;
pr = nan(1, nb);
pc = nan(1, nb);
clr = true(1, nb);
activity = [];
if ~isempty(a)
    activity = a.activity;
    merged = a.merged;
    po = reshape(merged(:, 1), 1, []);
    cc = reshape(merged(:, 2), 1, []);
    % The sinus PP interval: the median interval between the P waves of consecutive dominant beats, else
    % the median interval of all the atrial events
    cp = a.core_p;
    spp = [];
    if ~isempty(cp)
        [keys, ~, g] = unique(cp(:, 1), 'stable');
        last = accumarray(g, (1 : size(cp, 1)).', [], @max);     % a repeated beat keeps its last onset (dict)
        vals = cp(last, 2);
        for t = 1 : numel(keys)
            i = keys(t);
            j = find(keys == i - 1, 1);
            if ~isempty(j) && i >= 2 && i <= nb && v.beats(i).normal && v.beats(i - 1).normal
                spp(end + 1) = (vals(t) - vals(j)) * c.ms_per_s / v.fs; %#ok<AGROW>
            end
        end
    end
    if ~isempty(spp)
        sinus_pp = median(spp);
    elseif numel(po) > 2
        sinus_pp = median(diff(po)) * c.ms_per_s / v.fs;
    else
        sinus_pp = NaN;
    end
    % The P wave of every beat: the latest event after the previous QRS onset (an earlier one belongs to the
    % previous beat). It is distinct when after the previous T end and early on the atrial cycle.
    for i = 1 : nb
        if ~isfinite(on(i))
            continue
        end
        lo = -Inf;
        if i > 1 && isfinite(on(i - 1))
            lo = on(i - 1);
        end
        j = find(po > lo & po < on(i));
        if ~isempty(j)
            k = j(end);
            pr(i) = (on(i) - po(k)) * c.ms_per_s / v.fs;
            pc(i) = cc(k);
            t_prev = [];
            if i > 1 && isfield(v.beats(i - 1).points, 't_offset')
                t_prev = v.beats(i - 1).points.t_offset;
            end
            early = k > 1 && isfinite(sinus_pp) && ...
                (po(k) - po(k - 1)) * c.ms_per_s / v.fs < p.p_premature_ratio * sinus_pp; % atrial prematurity
            clr(i) = (isempty(t_prev) || po(k) > t_prev) && early;
        end
    end
end
bi = struct('r', r, 'labels', labels, 'qrs_onset', on, 'qrs_offset', off, 'qrs_ms', qrs, 'pr_ms', pr, ...
    'p_corr', pc, 'p_clear', clr, 'atrial', {activity});
end
