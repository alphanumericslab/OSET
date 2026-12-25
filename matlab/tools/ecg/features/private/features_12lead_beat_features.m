function f = features_12lead_beat_features(f, rec, splits, avg, leads, lead_pts, fs, qrs_notch_min_dip_uv, limits)
% features_12lead_beat_features - The features of ecg_features_12lead read from
%   the beat series, the beat classes and the atrial events: beat counts and
%   runs, rhythm patterns, premature and escape beats, the R-on-T PVC and
%   QRS_notched (MATLAB port of beat_features of the private Python module
%   oset.ecg.features._features_12lead_detections).
%
%   Every feature is a measurement, not a diagnosis: counts, intervals (ms),
%   rates (bpm) and flags read from the beat series, the beat classes and the
%   atrial events. A flag that combines several parts uses three-valued (Kleene)
%   logic: 1 when one part holds, 0 when every part is 0, NaN otherwise. The
%   interval tolerances and pattern lengths (limits) default to the
%   DEFAULT_LIMITS of features_12lead_constants (OSET defaults, see there).
%   Samples are 1-based; the edge-beat rule of P_before_each_QRS reads the first
%   QRS onset as its distance from the record start (its sample minus 1, the
%   0-based index of the Python version).
%
% Syntax:
%   f = features_12lead_beat_features(f, rec, splits, avg, leads, lead_pts, fs, qrs_notch_min_dip_uv, limits)
%
% Inputs:
%   f: The feature struct
%   rec: Struct of the beats (ecg_features_12lead's beat_record): r (R peaks),
%       points (cell array of the beats' point structs, delineator names, record
%       axis: a field left out is not delineated, [] absent), classes (cell
%       array of the beat classes) and has_classes, normal (the dominant beats)
%       and has_normal, p_waves (atrial events) and has_p, activity (atrial
%       activity, [] when not known), n_samples (record length), global (the
%       global points of the average beat: Pon ... Uoff)
%   splits: Cell array (leads x 3) of the QRS, P and T splits {state, waves} of
%       the leads
%   avg: The average beats (leads x samples, uV)
%   leads: Cell array of the leads (the rows of avg and splits)
%   lead_pts: Cell array of the leads' point structs (Pon ... Uoff)
%   fs: Sampling frequency (Hz)
%   qrs_notch_min_dip_uv: Smallest turn back (uV) that separates two peaks of a
%       QRS wave; [] (no limit)
%   limits: Struct rr_ms, pp_ms, pr_ms (ms), max_period (beats), notch_peaks
%       (count); a field left out takes its default; [] for the defaults
%
% Outputs:
%   f: The feature struct with the beat features
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

K = features_12lead_constants();
lim = K.DEFAULT_LIMITS;
if isstruct(limits)
    names = fieldnames(limits);
    for i = 1 : numel(names)
        lim.(names{i}) = limits.(names{i});
    end
end
r = rec.r;
nb = numel(r);
bp = @(name) beat_points(rec.points, name);
if rec.has_p && nb > 0
    per_rr = p_per_rr(sort(rec.p_waves), r);
    has_per_rr = true;
else
    per_rr = zeros(0, 2);
    has_per_rr = false;
end
[pr, has_pr] = beat_intervals(fs, bp('p_onset'), bp('qrs_onset'));
% The atrial events per RR interval; the per-beat PR intervals.
if isempty(pr)
    f.PR_beats_median_ms = NaN;
    f.PR_beats_range_ms = NaN;
else
    f.PR_beats_median_ms = median_of(pr(:, 2));
    f.PR_beats_range_ms = max(pr(:, 2)) - min(pr(:, 2));
end
f = pr_at_block(f, per_rr, has_per_rr, pr, has_pr);
f.P_to_R_range_ms = p_to_r_range(r, rec, fs, false, K);
f.P_to_R_conducted_range_ms = p_to_r_range(r, rec, fs, rec.has_classes, K);
% Beat classes: counts, percentages, runs of ventricular premature beats.
f.APC_count = count_of(rec, {'atrial_premature'});
f.JPC_count = count_of(rec, {'junctional_premature'});
f.VPC_count = count_of(rec, K.VPC);
if rec.n_samples
    dur_s = rec.n_samples / fs;
else
    dur_s = NaN;
end
if isfinite(f.VPC_count)
    f.VPC_per_10s_count = f.VPC_count * K.TEN_S / dur_s;
else
    f.VPC_per_10s_count = NaN;
end
f.non_premature_QRS_rate_bpm = non_premature_rate(r, rec, fs, K);
f.junctional_escape_count = count_of(rec, {'junctional_escape'});
f.ventricular_escape_count = count_of(rec, {'ventricular_escape'});
f.ventricular_paced_pct = pct_of(rec, K.PACED_V, K);
f.paced_pct = pct_of(rec, K.PACED_ANY, K);
f = vpc_runs(f, r, rec, fs, K);
f = rp_of(f, r, rec, fs);
% Patterns of the rhythm.
f = patterns(f, rec, bp, pr, has_pr, per_rr, has_per_rr, fs, lim, K);
f.QRS_notched = qrs_notched(splits, avg, leads, lead_pts, fs, qrs_notch_min_dip_uv, lim.notch_peaks, K);
f = premature_escape(f, rec, bp, fs, K);
f.short_coupled_PVC_R_on_T = r_on_t(rec, bp, K);
end

% ------------------------------------------------------------------------------------------------- values
% A beat point is [] (absent; Python None), NaN (not delineated) or a number.
function tf = nm(v)
tf = ~isempty(v) && isnan(v);
end

function tf = is_num(v)
tf = ~isempty(v) && ~isnan(v);
end

function v = flag(tf)
v = double(logical(tf));
end

function c = beat_points(points, name)
% The point name of every beat (NaN where the beat lacks it; [] where it is absent).
c = cell(1, numel(points));
for i = 1 : numel(points)
    p = points{i};
    if isstruct(p) && isfield(p, name)
        v = p.(name);
        if isempty(v), c{i} = []; else, c{i} = double(v); end
    else
        c{i} = NaN;
    end
end
end

function [pairs, ok] = beat_intervals(fs, starts, ends)
% [beat, ms] rows of end - start for every beat with both points; ok false (Python None: not measured) when no beat
% has both and some point is not delineated (NaN) while none is absent ([]).
K = features_12lead_constants();
pairs = zeros(0, 2);
n_absent = 0; n_missing = 0;
for i = 1 : min(numel(starts), numel(ends))
    a = starts{i}; b = ends{i};
    if nm(a) || nm(b)
        n_missing = n_missing + 1;
    elseif isempty(a) || isempty(b)
        n_absent = n_absent + 1;
    else
        pairs(end + 1, :) = [i, (b - a) * K.MS_PER_S / fs]; %#ok<AGROW>
    end
end
ok = ~(isempty(pairs) && n_missing && ~n_absent);
end

function m = median_of(values)
% Median of a non-empty list: the middle value, or the mean of the two middle values for an even count.
s = sort(values(:));
k = floor(numel(s) / 2);
if mod(numel(s), 2)
    m = s(k + 1);
else
    m = (s(k) + s(k + 1)) / 2.0;
end
end

function out = p_per_rr(p_times, r)
% [beat, count] for every beat after the first: the atrial events after the previous R peak, up to this one.
out = zeros(max(numel(r) - 1, 0), 2);
for i = 2 : numel(r)
    out(i - 1, :) = [i, sum(p_times > r(i - 1) & p_times <= r(i))];
end
end

function v = rate(interval_ms)
% Rate (bpm) of a mean interval (ms); NaN for a non-positive interval.
if interval_ms > 0, v = 60000.0 / interval_ms; else, v = NaN; end
end

function v = count_of(rec, wanted)
% Number of beats of the wanted classes; NaN without classes.
if ~rec.has_classes
    v = NaN;
else
    v = double(sum(ismember(rec.classes, wanted)));
end
end

function [starts, lengths] = runs_of(flags)
% (start, length) of every run of consecutive true flags (rhythm_runs, kind 'flags').
[starts, lengths] = rhythm_runs(flags, kind='flags');
end

function c = repeating_cycles(flags, period)
% Total number of cycles in the stretches where every period-th beat is flagged (2: bigeminy, 3: trigeminy), from
% rhythm_runs (kind 'repeating').
[~, cycles] = rhythm_runs(flags, kind='repeating', period=period);
c = double(sum(cycles));
end

% ------------------------------------------------------------------------------------------------- features
function f = pr_at_block(f, per_rr, has_per_rr, pr, has_pr)
% PR change and shortening around the RR intervals holding one blocked atrial event (two events).
K = features_12lead_constants();
if ~has_per_rr || ~has_pr
    f.PR_change_at_block_ms = NaN;
    f.PR_shortening_at_block_ms = NaN;
    return
end
% A blocked atrial event leaves two events in one RR interval; compare the PR of the conducted beat before the
% block with that of the beat after it (in Wenckebach periodicity the PR shortens after the dropped QRS).
blocked = per_rr(per_rr(:, 2) == K.PAIR, 1);
pairs = zeros(0, 2);
for i = reshape(blocked, 1, [])
    a = find(pr(:, 1) == i - 1, 1, 'last');
    b = find(pr(:, 1) == i, 1, 'last');
    if ~isempty(a) && ~isempty(b)
        pairs(end + 1, :) = [pr(a, 2), pr(b, 2)]; %#ok<AGROW>
    end
end
if isempty(blocked) || isempty(pairs)
    f.PR_change_at_block_ms = NaN;
    f.PR_shortening_at_block_ms = NaN;
    return
end
% pairs: (PR before the block, PR after it)
f.PR_change_at_block_ms = max(abs(pairs(:, 2) - pairs(:, 1)));
f.PR_shortening_at_block_ms = min(pairs(:, 1) - pairs(:, 2));
end

function v = p_to_r_range(r, rec, fs, conducted, K)
% Range over the beats (the beats not of an escape class when conducted) of the time from the latest atrial event
% before the R peak.
if ~rec.has_p
    v = NaN;
    return
end
ps = sort(rec.p_waves);
vals = zeros(1, 0);
for i = 1 : numel(r)
    if conducted && any(strcmp(rec.classes{i}, K.ESCAPE))
        continue
    end
    before = ps(ps < r(i));
    if ~isempty(before)
        vals(end + 1) = (r(i) - before(end)) * K.MS_PER_S / fs; %#ok<AGROW>
    end
end
if numel(vals) >= K.PAIR
    v = max(vals) - min(vals);
else
    v = NaN;
end
end

function v = non_premature_rate(r, rec, fs, K)
% 60000 x (k - 1) / the span of the k classified beats that are not premature (the underlying rhythm).
if ~rec.has_classes
    v = NaN;
    return
end
keep = r(~ismember(rec.classes, K.NOT_OF_THE_RHYTHM));
if numel(keep) < K.PAIR
    v = NaN;
    return
end
v = rate((keep(end) - keep(1)) * K.MS_PER_S / fs / (numel(keep) - 1));
end

function v = pct_of(rec, wanted, K)
% Percentage of the beats of the wanted classes; NaN without classes.
if ~rec.has_classes || isempty(rec.classes)
    v = NaN;
    return
end
v = K.PCT * sum(ismember(rec.classes, wanted)) / numel(rec.classes);
end

function f = vpc_runs(f, r, rec, fs, K)
% Couplets, the longest run, its rate and duration, bigeminy and trigeminy cycles of the VPCs.
keys = {'VPC_pairs_count', 'VPC_longest_run_count', 'VPC_run_rate_bpm', 'VPC_run_duration_s', ...
    'VPC_bigeminy_cycles_count', 'VPC_trigeminy_cycles_count'};
if ~rec.has_classes
    for i = 1 : numel(keys), f.(keys{i}) = NaN; end
    return
end
% Runs of consecutive VPCs: couplets are runs of two; the rate is that of the mean RR interval inside the longest
% run.
flags = ismember(rec.classes, K.VPC);
[starts, lengths] = runs_of(flags);
f.VPC_pairs_count = double(sum(lengths == K.PAIR));
if isempty(lengths)
    start = []; n = 0;
else
    [n, k] = max(lengths);       % the first of the longest runs
    start = starts(k);
end
f.VPC_longest_run_count = double(n);
if n < K.PAIR
    f.VPC_run_rate_bpm = NaN;
    f.VPC_run_duration_s = NaN;
else
    rr = diff(r(start : start + n - 1)) * K.MS_PER_S / fs;
    total = 0;
    for v = rr
        total = total + v;       % left to right, as Python's sum
    end
    f.VPC_run_rate_bpm = rate(total / numel(rr));
    f.VPC_run_duration_s = (r(start + n - 1) - r(start)) / fs;
end
f.VPC_bigeminy_cycles_count = repeating_cycles(flags, 2);
f.VPC_trigeminy_cycles_count = repeating_cycles(flags, 3);
end

function f = rp_of(f, r, rec, fs)
% Median R-to-atrial-event and atrial-event-to-next-R times over the RR intervals with one atrial event.
K = features_12lead_constants();
if ~rec.has_p || isempty(r)
    f.RP_interval_ms = NaN;
    f.P_to_next_R_ms = NaN;
    return
end
ps = sort(double(rec.p_waves));
pairs = zeros(0, 2);
for i = 1 : numel(r) - 1
    a = r(i); b = r(i + 1);
    inside = ps(a < ps & ps < b);
    if numel(inside) == 1
        pairs(end + 1, :) = [(inside - a) * K.MS_PER_S / fs, (b - inside) * K.MS_PER_S / fs]; %#ok<AGROW>
    end
end
if isempty(pairs)
    f.RP_interval_ms = NaN;
    f.P_to_next_R_ms = NaN;
else
    f.RP_interval_ms = median_of(pairs(:, 1));
    f.P_to_next_R_ms = median_of(pairs(:, 2));
end
end

function v = regularity(values, tol_ms, max_period, K)
% 'regular', 'regularly_irregular' or 'irregular' from the repeat period (up to max_period beats) of an interval
% series; [] with fewer values than a pattern needs.
if numel(values) < K.PATTERN_MIN_CYCLES
    v = [];
    return
end
% Smallest repeat period of the series within tol_ms: 1 is a regular rhythm; a longer period (up to max_period, by
% default quadrigeminy) a repeating pattern of intervals; none fits: irregular.
p = rhythm_repeat_period(values, tol_ms, max_period, min_cycles=K.PATTERN_MIN_CYCLES);
if ~isfinite(p)
    v = 'irregular';
elseif p == 1
    v = 'regular';
else
    v = 'regularly_irregular';
end
end

function f = patterns(f, rec, bp, pr, has_pr, per_rr, has_per_rr, fs, lim, K)
% The rhythm patterns: P waves per QRS, regularity of the R-R and P-P intervals, constant PR, a P wave before every
% QRS and a QRS after every P wave, PR lengthening up to a dropped QRS, and the presence of QRS complexes.
r = rec.r;
nb = numel(r);
activity = rec.activity;
fibrillatory = ~isempty(activity) && any(strcmp(activity, K.FIBRILLATORY));
none = ~isempty(activity) && strcmp(activity, 'none');
% P waves per QRS; the regularity of the R-R and P-P intervals.
if fibrillatory || nb < K.PAIR
    f.P_QRS_ratio = NaN;
elseif none
    f.P_QRS_ratio = 0.0;
elseif ~rec.has_p
    f.P_QRS_ratio = NaN;
else
    c = p_per_rr(rec.p_waves, r);
    total = 0;
    for k = reshape(c(:, 2), 1, [])
        total = total + k;
    end
    f.P_QRS_ratio = double(total / size(c, 1));
end
rr = (r(2 : end) - r(1 : end - 1)) * K.MS_PER_S / fs;
f.ventricular_rhythm = regularity(rr, lim.rr_ms, lim.max_period, K);
if fibrillatory || none || ~rec.has_p
    f.atrial_rhythm = [];        % no detector supplies the regularity of flutter or fibrillatory waves
else
    p = rec.p_waves;
    f.atrial_rhythm = regularity((p(2 : end) - p(1 : end - 1)) * K.MS_PER_S / fs, lim.pp_ms, lim.max_period, K);
end
% PR constant within lim.pr_ms; a P wave before every QRS; at most one atrial event per RR interval.
if ~has_pr || size(pr, 1) < K.PAIR
    f.PR_constant = NaN;
else
    f.PR_constant = flag(max(pr(:, 2)) - min(pr(:, 2)) <= lim.pr_ms);
end
p_on = p_onsets_without_edge_beat(bp, K);
if isempty(p_on) || any(cellfun(@nm, p_on))
    f.P_before_each_QRS = NaN;
else
    f.P_before_each_QRS = flag(~any(cellfun(@isempty, p_on)));
end
if ~rec.has_p || ~has_per_rr || isempty(per_rr)
    f.QRS_after_each_P = NaN;
else
    f.QRS_after_each_P = flag(max(per_rr(:, 2)) <= 1);
end
f.PR_lengthens_until_dropped_QRS = pr_lengthens(r, rec, pr, has_pr, K);
f.QRS_complexes_present = flag(nb > 0);
end

function pts = p_onsets_without_edge_beat(bp, K)
% The beats' P onsets, the first left out when its P wave would start before the record: it is not delineated
% (NaN), it has a QRS onset, every other beat's P onset is delineated, and its QRS onset lies less than the median
% PR (samples) of the other beats after the record start.
pts = bp('p_onset');
% The rule applies only when the first beat is the one undelineated P onset among enough beats.
if numel(pts) < K.EDGE_BEAT_MIN_BEATS || ~nm(pts{1}) || any(cellfun(@nm, pts(2 : end)))
    return
end
% The first QRS onset is too close to the record start to hold a P wave of the usual PR (upper median).
q = bp('qrs_onset');
prs = zeros(1, 0);
for i = 2 : min(numel(pts), numel(q))
    if ~isempty(pts{i}) && is_num(q{i})
        prs(end + 1) = q{i} - pts{i}; %#ok<AGROW>
    end
end
if ~is_num(q{1}) || isempty(prs)
    return
end
s = sort(prs);
% the record start is sample 1: the first QRS onset lies q{1} - 1 samples after it (Python's 0-based index)
if q{1} - 1 >= s(floor(numel(s) / 2) + 1)
    return
end
pts = pts(2 : end);
end

function v = pr_lengthens(r, rec, pr, has_pr, K)
% Two or more consecutive PR intervals lengthen and the RR interval after the last of them holds two or more atrial
% events (1); 0 when no such run; NaN without atrial events or PR intervals.
if ~rec.has_p || ~has_pr
    v = NaN;
    return
end
% Atrial events per RR interval, keyed by the beat that closes it; runs of increasing PR over the beats.
count = p_per_rr(rec.p_waves, r);
if isempty(pr)
    v = 0.0;
    return
end
[starts, lengths] = rhythm_runs(pr(:, 2), kind='monotone', index=pr(:, 1), increasing=true, tol=0.0);
% The RR interval after the last beat of the run holds a blocked atrial event: the QRS is dropped.
for k = 1 : numel(starts)
    j = find(count(:, 1) == starts(k) + lengths(k), 1, 'last');
    if ~isempty(j) && count(j, 2) >= K.PAIR
        v = 1.0;
        return
    end
end
v = 0.0;
end

function v = qrs_notched(splits, avg, leads, lead_pts, fs, min_dip, min_peaks, K)
% A QRS wave of one of the twelve leads with min_peaks (count; default 2) or more peaks on its side of the QRS-onset
% level, two peaks being separate when the signal turns back by more than min_dip (uV; no default): Kleene "or"
% over the waves.
unknown = false;
for i = 1 : numel(K.STANDARD_LEADS)
    ld = K.STANDARD_LEADS{i};
    k = find(strcmp(leads, ld), 1, 'last');
    if isempty(k) || strcmp(splits{k, 1}{1}, 'nm')
        unknown = true;
        continue
    end
    s = splits{k, 1};
    if ~strcmp(s{1}, 'ok')
        continue
    end
    w = s{2};
    % The waves of the lead's QRS complex on the average beat, against the level at QRS onset.
    x = avg(find(strcmp(leads, ld), 1), :);
    ref = ecg_reference_level(x, fs, lead_pts{k}.QRSon, kind='point');
    for j = 1 : numel(w.names)
        on = double(w.onset(j)); off = double(w.offset(j)); sgn = double(w.sign(j));
        if isempty(min_dip)
            % Without the limit: a wave that never changes direction is not notched; any other is unknown.
            n = ecg_wave_peaks(x, fs, on, off, sign=sgn, ref=ref, min_dip=0.0);
            if ~isfinite(n) || n >= min_peaks
                unknown = true;
            end
        else
            n = ecg_wave_peaks(x, fs, on, off, sign=sgn, ref=ref, min_dip=double(min_dip));
            if ~isfinite(n)
                unknown = true;
            elseif n >= min_peaks
                v = 1.0;
                return
            end
        end
    end
end
if unknown, v = NaN; else, v = 0.0; end
end

function [beat, known] = first_beat(rec, wanted)
% Index of the first beat of the wanted classes; [] without one; known false without classes (Python NaN).
known = rec.has_classes;
beat = [];
if known
    beat = find(ismember(rec.classes, wanted), 1);
end
end

function f = premature_escape(f, rec, bp, fs, K)
% Is there a premature (escape) beat; the P wave, QRS duration and normality of the first one.
[q, has_q] = beat_intervals(fs, bp('qrs_onset'), bp('qrs_offset'));
p_on = bp('p_onset');
kinds = {'premature', K.PREMATURE; 'escape', K.ESCAPE};
for i = 1 : 2
    % beat: an index, [] (no such beat), or not known (the classes are not known: every feature is not measured).
    [beat, known] = first_beat(rec, kinds{i, 2});
    if ~known
        f.([kinds{i, 1} '_beat']) = NaN;
    else
        f.([kinds{i, 1} '_beat']) = flag(~isempty(beat));
    end
    if ~known || isempty(beat)
        p_kind = []; dur = NaN;
    else
        % The P wave's kind is a detection no detector supplies: 'none' without a P wave, else not measured.
        if isempty(p_on{beat}), p_kind = 'none'; else, p_kind = []; end
        dur = NaN;
        if has_q
            j = find(q(:, 1) == beat, 1, 'last');
            if ~isempty(j), dur = q(j, 2); end
        end
    end
    f.([kinds{i, 1} '_beat_P']) = p_kind;
    f.([kinds{i, 1} '_beat_QRS_dur_ms']) = dur;
end
[beat, known] = first_beat(rec, K.PREMATURE);
if ~known || isempty(beat) || ~rec.has_normal
    f.premature_beat_QRS_bizarre = NaN;
else
    f.premature_beat_QRS_bizarre = flag(~rec.normal(beat));
end
end

function v = r_on_t(rec, bp, K)
% A ventricular premature beat after a conducted beat with its R peak after that beat's QRS end and at or before
% its T peak (its own, else its QRS onset plus the QRS-onset-to-T-peak time of the average beat): 1; NaN otherwise
% (a 10-s record cannot exclude the ambulatory finding).
v = NaN;
if ~rec.has_classes
    return
end
classes = rec.classes; r = rec.r; g = rec.global;
t_peaks = bp('t_peak'); offs = bp('qrs_offset'); ons = bp('qrs_onset');
% Fallback T peak of a beat: its QRS onset plus the QRS-onset-to-T-peak time of the average beat.
if is_num(g.T) && is_num(g.QRSon)
    lag = g.T - g.QRSon;
else
    lag = [];
end
for i = 2 : numel(classes)
    if ~any(strcmp(classes{i}, K.VPC)) || ~any(strcmp(classes{i - 1}, K.R_ON_T_BEFORE))
        continue
    end
    if is_num(t_peaks{i - 1})
        tp = t_peaks{i - 1};
    elseif ~isempty(lag) && is_num(ons{i - 1})
        tp = ons{i - 1} + lag;
    else
        tp = [];
    end
    % The PVC's R peak falls after the previous beat's QRS end (else its R peak) and at or before its T peak.
    if is_num(offs{i - 1}), lo = offs{i - 1}; else, lo = r(i - 1); end
    if ~isempty(tp) && lo < r(i) && r(i) <= tp
        v = 1.0;
        return
    end
end
end
