function out = av_conduction_pattern(p_onsets, qrs_onsets, fs, opts)
% av_conduction_pattern - AV relation of a record: PR per beat, blocked P waves, conduction ratio and pattern.
%
%   Relates the atrial events (P-wave onsets) to the QRS complexes of a
%   record: PR per beat, P waves per RR interval, blocked P waves, the
%   conduction ratio, and the AV conduction pattern (1:1, Mobitz I, Mobitz
%   II, complete block, other) with AV dissociation.
%
%   Definitions (per beat i, q_i its QRS onset):
%   - last P-to-R: q_i minus the onset of the latest P wave after q_(i-1)
%     and before q_i; the PR of the beat when that interval lies in
%     pr_range_ms (conducting P wave).
%   - P waves per RR: the P onsets in (q_(i-1), q_i].
%   - blocked P wave: a P wave with no QRS onset pr_range_ms after it (that
%     is not the conducting P wave of a beat); it drops a QRS when the RR
%     interval around it is at least drop_rr_ratio median PP intervals and it
%     is 'on time' (the PP interval before it within pp_tol_pct of the median
%     PP interval; a premature non-conducted P wave is a blocked PAC, Emory
%     report, p. 90), unless drop_on_time is false.
%   - constant P rate: PP range (longest minus shortest) within pp_tol_pct of
%     the mean PP (the sinus-arrhythmia boundary 'varies by < 0.16sec or <
%     10%', Emory report, pp. 60, 63); regular ventricular rhythm: RR range
%     within rr_tol_ms (120 ms: an irregular R-R interval is a range of more
%     than 120 ms, Emory report, p. 63).
%   - Mobitz I: a blocked P wave after conducted beats whose PR lengthens,
%     the last PR before the block longer than the first PR after it by more
%     than pr_tol_ms ('the first PR interval after the dropped beat is
%     shorter than the last conducted PR interval', Drezner et al. 2017,
%     p. 3; Kusumoto et al. 2019, Table 3, p. 9). Mobitz II: a blocked P wave
%     at a constant P rate with the PR before and after the block within
%     pr_tol_ms (0.02 s: Barold and Herweg 2024, p. 2; Barold and Hayes 2001,
%     p. 2), not 2:1 (Kusumoto et al. 2019, p. 9: 'excluding 2:1
%     atrioventricular block').
%   - complete block: more P waves than QRS complexes, a constant P rate, a
%     regular ventricular rhythm and a last-P-to-R range above
%     dissociation_range_ms with no conducting relation ('No evidence of
%     atrioventricular conduction', Kusumoto et al. 2019, p. 9; 'more P waves
%     than QRS complexes, and the ventricular rhythm is regular', Drezner et
%     al. 2017, p. 21).
%   - AV dissociation: the last-P-to-R interval varies by more than
%     dissociation_range_ms over the beats, fewer than assoc_share_min of
%     them keep it within half that range of its median, without a Mobitz I
%     or Mobitz II cycle (every beat conducted at a PR in pr_range_ms)
%     explaining it ('Atrial and ventricular complexes independent',
%     Minnesota Code, p. 4; 'variable P-R intervals', Minnesota Code, p. 5;
%     'considerable variation of the apparent PR intervals', Philips DXL
%     Physician's Guide, p. 41).
%   - one_to_one: every RR interval holds one P wave and every beat a
%     conducting P wave.
%   - ratio: '1:1', or 'N:1' when at least ratio_share of the RR intervals
%     hold N P waves (N = 2, 3), else 'other'.
%   The pattern is decided in this order of precedence: 1:1 (ratio 1:1,
%   every eligible beat conducted, no dissociation), complete block, Mobitz
%   I (every drop preceded by a lengthening PR), Mobitz II (every drop with
%   an equal PR before and after it, a constant P rate, not 2:1), other
%   (whenever a ratio is known).
%
%   Onsets are 1-based samples at fs (Hz); intervals are in ms. A record with
%   fewer than two P waves or two beats returns the per-beat values and []
%   for the pattern.
%
% Syntax:
%   out = av_conduction_pattern(p_onsets, qrs_onsets, fs)
%   out = av_conduction_pattern(p_onsets, qrs_onsets, fs, Name=Value)
%
% Inputs:
%   p_onsets: 1-based onsets of every P wave (atrial event), increasing,
%       any orientation.
%   qrs_onsets: 1-based QRS onset of every beat, increasing, any orientation.
%   fs: Sampling frequency (Hz).
%   Name-Value options (defaults in brackets):
%       eligible: Logical per beat, the beats that may be conducted (e.g. not
%           ventricular ectopic, escape or paced); the conduction pattern is
%           judged on them [[]: all].
%       pr_range_ms: PR range of a conducting P wave (ms) [[80 400]].
%       pr_tol_ms: Two PR intervals within this tolerance are equal (ms) [20].
%       pp_tol_pct: Constant P rate tolerance, % of the mean PP [10].
%       rr_tol_ms: Regular ventricular rhythm tolerance (RR range, ms) [120].
%       dissociation_range_ms: Last-P-to-R range above which atria and
%           ventricles are dissociated (ms) [80].
%       ratio_share: Share of the RR intervals with N P waves for an N:1
%           ratio [0.8].
%       drop_rr_ratio: A blocked P wave drops a QRS only when the RR interval
%           around it is at least this many median PP intervals (a
%           non-conducted P wave leaves a pause) [1.5].
%       drop_on_time: Only a blocked P wave on time (its PP interval within
%           pp_tol_pct of the median PP) drops a QRS: 'The nonconducted PAC
%           will have an abnormal P wave and will occur prematurely. In Type
%           I, the P wave is normal and occurs on schedule, not prematurely'
%           (Emory report, p. 90) [true].
%       assoc_share_min: Atria and ventricles are dissociated only when fewer
%           than this share of the beats have their last-P-to-R within half
%           the dissociation range of its median [0.7].
%       pp_constant: The caller's judgement of a constant P rate (logical;
%           e.g. robust to a P wave hidden in a QRS) [[]: the PP range within
%           pp_tol_pct of the mean PP].
%
% Outputs:
%   out: Struct with a fixed set of fields, every field always present (a
%       missing label or logical is [], a missing number NaN):
%       pattern: 'one_to_one', 'mobitz_I', 'mobitz_II', 'complete_block',
%           'other', or [] when it cannot be told.
%       ratio: '1:1', '2:1', '3:1', 'other' or [].
%       dissociation: Logical or [].
%       pr_ms: Row, per beat PR (ms), NaN without a conducting P wave.
%       last_p_to_r_ms: Row, per beat last-P-to-R (ms), NaN without a P wave.
%       p_of_beat: Row, per beat 1-based index of the conducting P, NaN for
%           none.
%       p_per_rr: Row, per beat number of P waves in the RR interval before
%           it (a count; -1 for the first beat).
%       blocked_p: Row, 1-based indices of the blocked P waves.
%       blocked_on_time: Logical row per blocked P.
%       pr_before_drop: 'increasing', 'constant', 'none' or [].
%       pp_constant: Logical or [].
%       rr_regular: Logical or [].
%       drops: K x 3 matrix, rows (beat before, beat after, P index), 1-based.
%       assoc_share: The share of the eligible beats whose last-P-to-R lies
%           within half of dissociation_range_ms of its median; NaN with
%           fewer than two such beats or fewer than two P waves or beats.
%
% References:
%   Kusumoto FM, Schoenfeld MH, Barrett C, et al. 2018 ACC/AHA/HRS Guideline
%   on the Evaluation and Management of Patients With Bradycardia and Cardiac
%   Conduction Delay. Circulation 2019;140:e382-e482.
%   doi:10.1161/CIR.0000000000000628 (Table 3).
%   Barold SS, Herweg B. Front Cardiovasc Med 2024;11:1450705.
%   doi:10.3389/fcvm.2024.1450705. Barold SS, Hayes DL. Mayo Clin Proc
%   2001;76:44-57. doi:10.4065/76.1.44. Drezner JA, et al. Br J Sports Med
%   2017;51:704-731. doi:10.1136/bjsports-2016-097331.
%   M. Fatemi, An Overview of Electrocardiography: Devices, Features and
%   Diagnosis (Emory report, 2016), pp. 60, 63, 90.
%   The Minnesota Code Classification System for Electrocardiographic
%   Findings, University of Minnesota, ECG Coding Center, 2003, pp. 4-5.
%   Philips DXL ECG Algorithm Physician's Guide, Revision J, 2025, p. 41.
%   No published source gives the dissociation range, the ratio share or the
%   drop and association limits; they are parameters.
%   Page numbers are PDF page indices.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); the
%       120 ms RR-range limit of a regular ventricular rhythm is the
%       irregular R-R boundary of the Emory report
%   2026: assoc_share always in the result (NaN on the early return); a
%       missing label is [] (was ''); re-synced to the reviewed Python version
%   2026: p_of_beat is float with NaN for a beat without a conducting P
%       wave (was -1), as in MATLAB and in p_qrs_pairing (OSET review;
%       Python change only, MATLAB unchanged)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    p_onsets {mustBeNumeric}
    qrs_onsets {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    opts.eligible = []
    opts.pr_range_ms (1,2) double = [80 400]
    opts.pr_tol_ms (1,1) double = 20
    opts.pp_tol_pct (1,1) double = 10
    opts.rr_tol_ms (1,1) double = 120
    opts.dissociation_range_ms (1,1) double = 80
    opts.ratio_share (1,1) double = 0.8
    opts.pp_constant = []
    opts.drop_rr_ratio (1,1) double = 1.5
    opts.assoc_share_min (1,1) double = 0.7
    opts.drop_on_time (1,1) logical = true
end

p = double(p_onsets(:)).';
q = double(qrs_onsets(:)).';
nb = numel(q); npw = numel(p);
if isempty(opts.eligible)
    el = true(1, nb);
else
    el = logical(opts.eligible(:).');
end
prr = opts.pr_range_ms;
% Samples to ms.
tom = @(v) v*1000/fs;
lp = nan(1, nb);
pr = nan(1, nb);
pob = nan(1, nb);   % 1-based, NaN for none
per = -ones(1, nb);
% Per beat: the latest P wave since the preceding QRS onset (its last P-to-R; the PR when in pr_range_ms) and the
% P waves in the RR interval ending at the beat.
for i = 1 : nb
    if i > 1
        lo = q(i - 1);
    else
        lo = -Inf; % the first beat: every P before it
    end
    idx = find(p > lo & p < q(i));
    if i > 1 % the first beat has no RR interval (stays -1)
        per(i) = sum(p > q(i - 1) & p <= q(i));
    end
    if ~isempty(idx)
        j = idx(end);
        lp(i) = tom(q(i) - p(j));
        if prr(1) <= lp(i) && lp(i) <= prr(2)
            pr(i) = lp(i);
            pob(i) = j;
        end
    end
end
% Blocked P waves: not the conducting P wave of a beat and no QRS onset at a conducting PR after them.
conducted = pob(~isnan(pob));
blocked = zeros(1, 0);
for j = 1 : npw
    if any(conducted == j)
        continue
    end
    after = q(q >= p(j) & q <= p(j) + prr(2)*fs/1000);
    if ~isempty(after) && tom(after(1) - p(j)) >= prr(1)
        continue % a QRS follows at a conducting PR (an ineligible beat's P, e.g. fusion)
    end
    if nb > 0 && (p(j) < q(1) || p(j) > q(end))
        continue % before the first or after the last QRS: cannot be told
    end
    blocked(end + 1) = j; %#ok<AGROW>
end
% A blocked P wave is on time when the PP interval before it is within pp_tol_pct of the median PP (ms).
if npw > 1
    pp = diff(p)*1000/fs;
else
    pp = zeros(1, 0);
end
if ~isempty(pp)
    pp_med = median(pp);
else
    pp_med = NaN;
end
on_time = false(1, numel(blocked));
for b = 1 : numel(blocked)
    j = blocked(b);
    on_time(b) = j > 1 && isfinite(pp_med) && abs(pp(j - 1) - pp_med) <= opts.pp_tol_pct/100*pp_med;
end
% Constant P rate and regular ventricular rhythm from the PP and RR ranges; [] with fewer than two intervals.
pp_constant = opts.pp_constant;
if isempty(pp_constant)
    if numel(pp) >= 2
        pp_constant = (max(pp) - min(pp)) <= opts.pp_tol_pct/100*mean(pp);
    end
end
if nb > 1
    rr = diff(q)*1000/fs;
else
    rr = zeros(1, 0);
end
rr_regular = [];
if numel(rr) >= 2
    rr_regular = max(rr) - min(rr) <= opts.rr_tol_ms;
end
out = struct('pr_ms', pr, 'last_p_to_r_ms', lp, 'p_of_beat', pob, 'p_per_rr', per, ...
    'blocked_p', blocked, 'blocked_on_time', on_time, 'pp_constant', [], 'rr_regular', [], ...
    'pattern', [], 'ratio', [], 'dissociation', [], 'pr_before_drop', [], 'drops', zeros(0, 3), ...
    'assoc_share', NaN);
out.pp_constant = pp_constant;
out.rr_regular = rr_regular;
% Fewer than two P waves or two beats: no pattern can be told.
if npw < 2 || nb < 2
    return
end
% Drops: a blocked P wave (on time, unless drop_on_time is off) between two eligible beats whose RR interval is a
% pause of at least drop_rr_ratio median PP intervals.
drops = zeros(0, 3);
for b = 1 : numel(blocked)
    j = blocked(b);
    k = sum(q < p(j)) + 1; % beat after the blocked P (numpy searchsorted, side left, + 1)
    if (on_time(b) || ~opts.drop_on_time) && k >= 2 && k <= nb && el(k - 1) && el(k) && ...
            isfinite(pp_med) && tom(q(k) - q(k - 1)) >= opts.drop_rr_ratio*pp_med
        drops(end + 1, :) = [k - 1, k, j]; %#ok<AGROW>
    end
end
out.drops = drops;
% Conduction ratio from the P counts of the RR intervals between two eligible beats.
ii = 2 : nb;
cnt = per(ii(el(ii) & el(ii - 1)));
if ~isempty(cnt)
    if all(cnt == 1)
        out.ratio = '1:1';
    else
        out.ratio = 'other';
        for nratio = [2 3] % the 2:1 and 3:1 conduction ratios
            if mean(cnt == nratio) >= opts.ratio_share
                out.ratio = sprintf('%d:1', nratio);
            end
        end
    end
end
% Range of the last P-to-R over the eligible beats (NaN with fewer than two), and the share of the beats whose
% last-P-to-R lies within half the dissociation range of the median: a fixed relation.
lpe = lp(el & isfinite(lp));
if numel(lpe) >= 2
    lp_range = max(lpe) - min(lpe);
    assoc = mean(abs(lpe - median(lpe)) <= opts.dissociation_range_ms/2);
else
    lp_range = NaN;
    assoc = NaN;
end
% PR before / after each drop: lengthening ('increasing', or 'jump' when the run before the drop does not lengthen
% by more than pr_tol_ms), equal within pr_tol_ms ('constant'), or 'other'.
kinds = {};
for r = 1 : size(drops, 1)
    a = drops(r, 1); b = drops(r, 2);
    if ~(isfinite(pr(a)) && isfinite(pr(b)))
        continue
    end
    if pr(a) - pr(b) > opts.pr_tol_ms
        % The PR shortens after the drop. Wenckebach also needs the PR to lengthen over the conducted beats before
        % it (back to the previous drop; a single conducted beat counts as lengthening); a flat run whose PR is
        % merely longer than the PR after the drop is a 'jump'.
        seq = pr(a);
        m = a - 1;
        while m >= 1 && el(m) && isfinite(pr(m)) && per(m + 1) == 1 % one P in the RR to m + 1: no drop
            seq = [pr(m), seq]; %#ok<AGROW>
            m = m - 1;
        end
        if numel(seq) < 2 || seq(end) - seq(1) > opts.pr_tol_ms
            kinds{end + 1} = 'increasing'; %#ok<AGROW>
        else
            kinds{end + 1} = 'jump'; %#ok<AGROW>
        end
    elseif abs(pr(a) - pr(b)) <= opts.pr_tol_ms
        kinds{end + 1} = 'constant'; %#ok<AGROW>
    else
        kinds{end + 1} = 'other'; %#ok<AGROW>
    end
end
% One kind for the record only when every drop agrees; 'none' when there is no drop.
if ~isempty(drops)
    if ~isempty(kinds) && all(strcmp(kinds, 'increasing'))
        out.pr_before_drop = 'increasing';
    elseif ~isempty(kinds) && all(strcmp(kinds, 'constant'))
        out.pr_before_drop = 'constant';
    else
        out.pr_before_drop = [];
    end
elseif ~isempty(out.ratio)
    out.pr_before_drop = 'none';
end
% a Mobitz cycle explains a varying last-P-to-R only when every eligible beat (with a P wave before it) is conducted
conducted_all = all(isfinite(pr(el & isfinite(lp))));
explained = ~isempty(drops) && any(strcmp(out.pr_before_drop, {'increasing', 'constant'})) && conducted_all;
if isfinite(lp_range)
    out.dissociation = lp_range > opts.dissociation_range_ms && assoc < opts.assoc_share_min && ~explained;
end
out.assoc_share = assoc;
% The pattern, in order of precedence: 1:1, complete block, Mobitz I, Mobitz II (not at 2:1), other.
% every eligible beat conducted (the first beat counts only when a P wave precedes it in the record)
chk = el;
if nb > 0 && ~isfinite(lp(1))
    chk(1) = false;
end
all_pr = any(chk) && all(isfinite(pr(chk)));
diss = truthy(out.dissociation);
if strcmp(out.ratio, '1:1') && all_pr && ~diss
    out.pattern = 'one_to_one';
elseif diss && npw > nb && truthy(pp_constant) && truthy(rr_regular)
    out.pattern = 'complete_block';
elseif ~isempty(drops) && strcmp(out.pr_before_drop, 'increasing')
    out.pattern = 'mobitz_I';
elseif ~isempty(drops) && strcmp(out.pr_before_drop, 'constant') && truthy(pp_constant) && ~strcmp(out.ratio, '2:1')
    out.pattern = 'mobitz_II';
elseif ~isempty(out.ratio)
    out.pattern = 'other';
end
end

function y = truthy(v)
% truthy - True only for a non-empty, true scalar: a missing judgement ([]) counts as false.
y = ~isempty(v) && logical(v(1));
end
