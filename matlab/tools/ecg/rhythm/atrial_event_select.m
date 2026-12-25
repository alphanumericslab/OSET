function [keep, reason, beat_p] = atrial_event_select(onsets, corr, beat_of, qrs_onset, qrs_offset, t_offset, fs, n_samples, opts)
% atrial_event_select - Select the atrial events (P waves) of a record among candidate events.
%
%   Chooses the atrial events of a record with discrete atrial activity among
%   the candidate events of an atrial peak detector: one P wave per beat (the
%   conducted P wave) and, beyond those, only the events that are atrial
%   waves by their timing or their morphology (non-conducted P waves of an AV
%   block, P waves of an atrial rhythm dissociated from the ventricles), not
%   the residue of a QRS-T complex that the cancellation left in.
%     1. The P wave of every beat: the candidate already matched to the beat
%        (beat_of, e.g. the P wave of the beat's template; the last one when
%        several are). Else, among the candidates not yet selected and
%        matched to no beat whose onset lies after the preceding beat's QRS
%        offset and at a PR interval within pr_range_ms before the beat's QRS
%        onset, the latest candidate that matches the P template
%        (correlation at least corr_min) or is clear of the preceding beat's
%        T wave (its onset outside hidden; without hidden, after that beat's
%        T offset). A beat without a finite QRS onset, or without such a
%        candidate, has no P wave. 'Is there a P wave before every QRS ... is
%        there a QRS after every P wave?' (Emory report, pp. 59-60).
%     2. Every other candidate is kept when it lies on the regular atrial
%        rhythm marched out through the events (on_rhythm, e.g.
%        atrial_rhythm_march, when that rhythm is faster than the ventricles:
%        'The hidden P waves can be found by measuring the regularity of the
%        atrial rhythm (the P-P interval)', Emory report, p. 93) with a
%        template correlation of at least rhythm_corr_min, or when it matches
%        the P template (correlation at least corr_min) outside the samples
%        where a QRS-T complex lies (hidden, where the residue of the
%        cancellation looks like a wave), or inside them with a correlation
%        of at least hidden_corr_min.
%     3. A candidate after the last beat whose QRS complex, if it were
%        conducted, would not be complete within the record (its onset + the
%        median PR of step 1 + pr_tol_ms + qrs_ms beyond n_samples - edge_ms)
%        is the P wave of an incomplete beat: its AV relation cannot be
%        judged and it is dropped when drop_incomplete (the count of P waves
%        per QRS complex then is not biased by the cut).
%
%   Times are 1-based sample indices at the sampling frequency fs (Hz);
%   durations are in ms; NaN marks a point that was not delineated.
%
%   See also: atrial_rhythm_march, atrial_peak_detect, av_conduction_pattern
%
% Syntax:
%   [keep, reason, beat_p] = atrial_event_select(onsets, corr, beat_of, qrs_onset, ...
%       qrs_offset, t_offset, fs, n_samples)
%   [...] = atrial_event_select(..., Name=Value)
%
% Inputs:
%   onsets: 1-based onsets (samples) of the candidate atrial events (any
%       orientation).
%   corr: per candidate, its correlation with the P template (NaN when unknown).
%   beat_of: per candidate, the 1-based index of the beat it is already matched to as
%       that beat's P wave (e.g. by the beat's template); 0 or NaN when none.
%   qrs_onset, qrs_offset, t_offset: per beat (increasing), 1-based QRS onset, QRS
%       offset and T offset (NaN when not delineated; a missing QRS offset counts as
%       the onset).
%   fs: sampling frequency (Hz).
%   n_samples: length of the record (samples).
%   Name-Value options (defaults in brackets):
%     'on_rhythm': logical per candidate, true when it lies on an accepted regular
%         atrial rhythm [all false].
%     'hidden': logical per sample, true where a QRS-T complex lies [none].
%     'corr_min': template correlation of a P wave [0.8].
%     'hidden_corr_min': template correlation of a P wave inside hidden (step
%         2); []: none is kept there by its morphology [[]].
%     'rhythm_corr_min': template correlation of a candidate on the atrial rhythm
%         (step 2), so that the rhythm does not take in the residue it happens to
%         cross; [] for any [[]].
%     'pr_range_ms': PR interval of a conducted P wave (ms) [[80 400]].
%     'pr_tol_ms': tolerance on the median PR of the incomplete-beat rule (ms) [40].
%     'qrs_ms': QRS duration of the incomplete-beat rule (ms), e.g. the
%         dominant beat's [100].
%     'edge_ms': samples at the end of the record where a QRS is not detected (ms) [0].
%     'drop_incomplete': drop the P waves of an incomplete last beat (step 3) [true].
%
% Outputs:
%   keep: 1 x candidates logical, true when the candidate is selected.
%   reason: 1 x candidates cell of char: 'beat' (the P wave of a beat), 'rhythm' (on
%       the atrial rhythm), 'morphology' (a P wave by its template), 'incomplete'
%       (dropped, step 3) or 'residue' (dropped).
%   beat_p: 1 x beats, the 1-based index of every beat's P wave among the candidates
%       (NaN: none).
%
% References:
%   M. Fatemi, An Overview of Electrocardiography: Devices, Features and
%   Diagnosis (Emory report, 2016), pp. 59-60 (a P wave before every QRS, a
%   QRS after every P wave), pp. 93-94 (marching out the P waves).
%   Kusumoto FM, Schoenfeld MH, Barrett C, et al. 2018 ACC/AHA/HRS Guideline on the
%   Evaluation and Management of Patients With Bradycardia and Cardiac Conduction
%   Delay. Circulation 2019;140:e382-e482. doi:10.1161/CIR.0000000000000628
%   (non-conducted P waves of second-degree AV block on 'P waves with a constant rate').
%   No published source gives the PR range, the correlation thresholds or the
%   edge rule; they are parameters.
%   Page numbers are PDF page indices.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: hidden_corr_min keeps only candidates inside hidden (a candidate
%       outside it was kept on that lower threshold); help text and
%       comments re-synced with the reviewed Python version (OSET review)
%   2026: Step 3: the median PR leaves out the beats without a QRS onset
%       (their NaN PR made the median NaN and silently turned step 3 off).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    onsets {mustBeNumeric}
    corr {mustBeNumeric}
    beat_of {mustBeNumeric}
    qrs_onset {mustBeNumeric}
    qrs_offset {mustBeNumeric}
    t_offset {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    n_samples (1,1) double
    opts.on_rhythm = []
    opts.hidden = []
    opts.corr_min (1,1) double = 0.8
    opts.hidden_corr_min {mustBeNumeric} = []
    opts.rhythm_corr_min {mustBeNumeric} = []
    opts.pr_range_ms (1,2) double = [80.0 400.0]
    opts.pr_tol_ms (1,1) double = 40.0
    opts.qrs_ms (1,1) double = 100.0
    opts.edge_ms (1,1) double = 0.0
    opts.drop_incomplete (1,1) logical = true
end
o = opts;

on = double(onsets(:).');
cc = double(corr(:).');
bo = double(beat_of(:).');
bo(isnan(bo)) = 0;
bo = fix(bo);                       % 1-based beat index, 0 (or less) for none
q = double(qrs_onset(:).');
qo = double(qrs_offset(:).');
to = double(t_offset(:).');
% A missing QRS offset counts as the QRS onset.
qo(~isfinite(qo)) = q(~isfinite(qo));
ne = numel(on); nb = numel(q);
if isempty(o.on_rhythm)
    rhy = false(1, ne);
else
    rhy = logical(o.on_rhythm(:).');
end
if isempty(o.hidden)
    hid = [];
else
    hid = logical(o.hidden(:).');
end
% Candidates that match the P template; s converts ms to samples.
good = isfinite(cc) & cc >= o.corr_min;
s = fs/1000;
keep = false(1, ne);
reason = repmat({'residue'}, 1, ne);
beat_p = nan(1, nb);
% Step 1: the P wave of every beat. A candidate already matched to the beat wins (the last one when several).
for i = 1 : nb
    core = find(bo == i);
    if ~isempty(core)
        k = core(end);
    else
        if ~isfinite(q(i))
            continue
        end
        % Unselected, unmatched candidates after the preceding QRS offset at a PR within pr_range_ms (ms).
        if i > 1 && isfinite(qo(i - 1))
            lo = qo(i - 1);
        else
            lo = -inf; % the first beat has no preceding QRS
        end
        pr = (q(i) - on)/s;
        j = find(on > lo & pr >= o.pr_range_ms(1) & pr <= o.pr_range_ms(2) & ~keep & bo < 1);
        if isempty(j)
            continue
        end
        % A candidate inside a QRS-T complex (or, without hidden, before the preceding T offset) may be the
        % residue of the cancellation; it is taken only when it also matches the P template.
        if ~isempty(hid)
            in_t = mask_at_index(hid, on(j));
        else
            if i > 1 && isfinite(to(i - 1))
                in_t = on(j) <= to(i - 1);
            else
                in_t = on(j) <= -inf; % i = 1: no preceding T
            end
        end
        clear_ = good(j) | ~in_t;
        if ~any(clear_)
            continue
        end
        % The latest admissible candidate, the one nearest the QRS onset.
        jc = j(clear_);
        k = jc(end);
    end
    keep(k) = true;
    reason{k} = 'beat';
    beat_p(i) = k;
end
% Step 2: other candidates, kept on the atrial rhythm (with an optional template check, so the rhythm does not take
% in the residue it crosses) or by their morphology: corr_min outside hidden, hidden_corr_min inside it.
for k = 1 : ne
    if keep(k)
        continue
    end
    if rhy(k) && (isempty(o.rhythm_corr_min) || (isfinite(cc(k)) && cc(k) >= o.rhythm_corr_min))
        keep(k) = true; reason{k} = 'rhythm';
    else
        inside = mask_at_index(hid, on(k));
        if (good(k) && ~inside) || (~isempty(o.hidden_corr_min) && inside && isfinite(cc(k)) && ...
                cc(k) >= o.hidden_corr_min)
            keep(k) = true; reason{k} = 'morphology';
        end
    end
end
% Step 3: after the last QRS onset, a non-beat P wave whose conducted QRS (median PR of step 1 + pr_tol_ms + qrs_ms)
% would end within edge_ms of the record end belongs to an incomplete beat. Without any beat P wave (with a QRS
% onset) there is no PR.
if o.drop_incomplete && nb
    has = ~isnan(beat_p) & isfinite(q);
    if any(has)
        prs = (q(has) - on(beat_p(has)))/s;
        pr_med = median(prs);
        if any(isfinite(q))
            last = max(q(~isnan(q)));
        else
            last = -inf; % no QRS onset known: every candidate is after
        end
        lim = n_samples - o.edge_ms*s;
        for k = 1 : ne
            % (on - 1): the 0-based onset of the rule, compared with n_samples
            if keep(k) && ~strcmp(reason{k}, 'beat') && on(k) > last && ...
                    (on(k) - 1) + (pr_med + o.pr_tol_ms + o.qrs_ms)*s >= lim
                keep(k) = false; reason{k} = 'incomplete';
            end
        end
    end
end
end
