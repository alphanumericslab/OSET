function [classes, info] = beat_class_rhythm(r_peaks, fs, dominant, opts)
% beat_class_rhythm - Class of every beat from its shape cluster, QRS width, timing and preceding P wave.
%
%   Classifies every beat of a record (dominant, premature atrial /
%   junctional / ventricular, interpolated, fusion, aberrant, junctional /
%   ventricular escape, paced, unclassified) from its QRS shape cluster, its
%   QRS width, its timing against the local RR interval of the dominant
%   beats and the P wave before it. The method follows the reading rules of
%   ECG interpretation manuals (MEANS, Philips DXL, Emory report): a beat is
%   placed by its shape (dominant cluster or not), its width (narrow:
%   supraventricular conduction; wide: ventricular origin or aberrant
%   conduction), its timing (premature, on time or late against the local
%   dominant cycle) and the presence and shape of a P wave at a conducting
%   PR interval. Fusion is decided in a second pass, once it is known whether
%   the record has ventricular ectopic beats.
%
%   Rules, per beat (the first beat has no preceding RR interval and is
%   judged on shape and P wave only, and on the pause after it,
%   first_beat_pause):
%   - paced: the paced kind given by the caller (pace spikes) wins.
%   - timing: RR ratio = preceding RR / reference RR, the reference being the
%     median of up to ref_window RR intervals between two dominant beats
%     before the beat (after it when there are none before; when the record
%     has no two consecutive dominant beats, as in bigeminy, the mean of the
%     RR intervals before and after the beat, the basic cycle under a
%     compensatory pause; for the last beat, the median of the
%     dominant-to-dominant RR intervals, or of all RR intervals when there is
%     none). Premature:
%     ratio < premature_ratio (0.9, empirical, no published source); late (escape):
%     ratio > escape_ratio (MEANS: '> 1.2' escape, MEANS Physicians' Manual,
%     pp. 40, 42).
%   - P wave: a P wave precedes the QRS when its onset lies pr_range_ms
%     before the QRS onset (normal PR 120-200 ms, Emory report, p. 60; a
%     profound first-degree block reaches 400 ms, Drezner et al. 2017, p. 3);
%     it is the sinus P wave when its multilead correlation with the sinus P
%     template is at least p_corr_min (unknown without a template).
%   - wide: QRS duration >= wide_qrs_ms (the 120 ms of the MEANS Physicians'
%     Manual, pp. 39-42, and of the Emory definitions of ventricular beats)
%     or >= the dominant QRS duration + wide_delta_ms.
%   - dominant shape: atrial_premature when premature with a P wave that is
%     not the sinus P wave (Emory report, p. 66: 'a premature, abnormal P
%     wave'; Philips DXL Physician's Guide, p. 42: 'early appearance, normal
%     QRS duration, and atypical P-wave morphology'; a P wave of unknown
%     shape, without a template, is not enough by itself), and, when the P wave
%     matches the sinus template, when the beat is markedly premature (RR
%     ratio < pac_marked_ratio: a P wave that early is not on the sinus
%     cycle, whatever its shape; an ectopic focus near the sinus node gives a
%     sinus-like P wave) or premature with a PR differing from the dominant
%     PR by more than pac_pr_delta_ms (a premature P wave is often conducted
%     with a longer PR); junctional_premature when premature without a P wave
%     (Philips DXL Physician's Guide, p. 42: 'the same characteristics as
%     APCs, but without a P-wave'); junctional_escape when late without a P
%     wave, except right after a premature beat (RR ratio <
%     premature_ratio) whose pause is compensatory or shorter: the long RR
%     interval is then the pause of that beat, not a late escape (in bigeminy
%     without P-wave data the reference is the mean of the coupling interval
%     and the pause, so the post-pause sinus beat looks late). A compensatory
%     pause has a printed length: 'the measurement from the beat before the
%     PVC to the beat after the PVC is equal to two R-R intervals of
%     underlying rhythm' (Emory report, p. 82), so the exemption holds when
%     RR(i-1) + RR(i) <= 2 x reference RR x compensatory_pause_tol; a beat
%     that comes later than that (e.g. a sinus pause after a premature atrial
%     beat, ended by a junctional beat) is tested for lateness like any
%     other; else dominant.
%   - other shape, wide: premature -> aberrant when a distinct premature P
%     wave (p_clear) precedes it at a PR not shorter than the dominant PR
%     minus pr_tol_ms and it is not the sinus P wave, else
%     ventricular_interpolated when the next beat is dominant and the RR
%     intervals around it add up to no more than interp_sum_ratio reference
%     RR intervals (Philips DXL Physician's Guide, p. 42: 'Interpolated VPCs
%     have ventricular morphologic characteristics without compensatory
%     pauses'), else ventricular_premature; late -> ventricular_escape
%     without a P wave, aberrant with one; on time -> fusion when a P wave
%     precedes it at a PR shorter than the dominant PR by more than
%     fusion_pr_ms and the record has ventricular ectopic beats, aberrant
%     with a conducting P wave, else unclassified.
%   - other shape, narrow: premature -> atrial_premature with a P wave, else
%     junctional_premature; late without a P wave -> junctional_escape, with
%     the same exemption of the beat after a premature beat
%     (compensatory_pause_tol); else unclassified.
%   - with fibrillation or flutter (atrial = 'fibrillation' / 'flutter') the
%     P-wave and prematurity rules of supraventricular beats do not apply:
%     dominant shape -> dominant; other shape -> ventricular_premature when
%     wide and premature, aberrant when wide and not premature, else
%     unclassified.
%
%   R peaks are 1-based samples at fs (Hz); intervals and durations are in
%   ms; NaN marks a value that is missing or not delineated.
%
% Syntax:
%   [classes, info] = beat_class_rhythm(r_peaks, fs, dominant)
%   [classes, info] = beat_class_rhythm(r_peaks, fs, dominant, Name=Value)
%
% Inputs:
%   r_peaks: 1-based R-peak sample of every beat, increasing, any orientation.
%   fs: Sampling frequency (Hz).
%   dominant: Logical per beat, true for the beats of the dominant QRS shape.
%   Name-Value options (defaults in brackets):
%       qrs_ms: QRS duration of every beat (ms; NaN: not delineated)
%           [[]: all NaN].
%       pr_ms: Interval from the onset of the latest P wave before the QRS
%           onset to the QRS onset, per beat (ms; NaN: no P wave before it)
%           [[]: all NaN].
%       p_corr: Correlation of that P wave with the sinus P template (NaN:
%           unknown) [[]: all NaN].
%       paced: Cell array per beat of [] (or '') or the paced kind 'atrial',
%           'ventricular', 'av', 'biventricular' ('unknown' is not a class:
%           the beat is classified as unpaced) [[]: none].
%       atrial: 'discrete_p', 'flutter', 'fibrillation' or 'none' ['discrete_p'].
%       p_clear: Logical per beat, whether its P wave is a distinct premature
%           P wave (e.g. clear of the preceding beat's T wave and early
%           against the sinus PP interval). A wide premature beat is called
%           aberrant only with such a P wave (a PAC has 'a premature,
%           abnormal P wave', Emory report, p. 66; a PVC has 'no preceding
%           P-wave', 2022 ESC guidelines, p. 16, and a P wave found on the T
%           wave may be the residue of that T wave) [[]: all distinct].
%       premature_ratio, escape_ratio: RR-ratio limits of a premature and a
%           late beat (unitless; 0.9 empirical, no published source; 1.2 MEANS
%           Physicians' Manual, pp. 40, 42) [0.9, 1.2].
%       ref_window: Number of dominant-to-dominant RR intervals in the
%           reference; 0 (or less) uses none [4].
%       pr_range_ms: PR range of a P wave that precedes (and may conduct) the
%           QRS (ms) [[80 400]].
%       p_corr_min: Correlation from which the P wave is the sinus P wave
%           [0.8].
%       wide_qrs_ms, wide_delta_ms: Wide QRS: >= wide_qrs_ms or >= dominant
%           QRS + wide_delta_ms (ms) [120, 20].
%       pr_tol_ms: PR tolerance of a conducted premature P wave (ms; Barold
%           and Herweg 2024, p. 2) [20].
%       interp_sum_ratio: Largest (RR before + RR after) / reference RR of
%           an interpolated beat [1.3].
%       fusion_pr_ms: PR shortening (against the dominant PR) of a fusion
%           beat (ms) [40].
%       first_beat_pause: A wide beat of another shape without a preceding RR
%           interval (the first beat) and without a P wave is
%           ventricular_premature when the RR interval after it exceeds
%           escape_ratio times the median dominant RR interval (a pause;
%           'Usually a PVC is followed by a full compensatory pause', Emory
%           report, p. 82) [true].
%       pac_marked_ratio: RR ratio below which a premature dominant-shape
%           beat with a P wave is atrial_premature even when its P wave
%           matches the sinus template [[]: off].
%       pac_pr_delta_ms: |PR - dominant PR| above which a premature
%           dominant-shape beat with a sinus-like P wave is atrial_premature
%           [[]: off].
%       compensatory_pause_tol: Tolerance (unitless, a ratio) of the
%           compensatory pause that exempts the beat after a premature beat
%           from the lateness (escape) test: the beat is exempt when the
%           interval from the beat before the premature beat to this beat,
%           RR(i-1) + RR(i), is at most 2 x reference RR x
%           compensatory_pause_tol. The printed length of a compensatory
%           pause is exactly two RR intervals of the underlying rhythm (Emory
%           report, p. 82), i.e. a tolerance of 1; the default 1.2 adds the
%           margin by which this function calls an RR interval late
%           (escape_ratio, MEANS '> 1.2'), and it covers the pauses measured
%           on 1000 PTB-XL records by the ecg-diagnosis project (0.77 to 1.11
%           times two median RR intervals after 9 premature beats, all
%           compensatory or shorter). Inf exempts the beat whatever the pause
%           (the dominant-shape rule of OSET 5.0.0); 0 exempts no beat (the
%           narrow other-shape rule of OSET 5.0.0) [1.2].
%
% Outputs:
%   classes: 1 x nb cell array of char, the class of every beat.
%   info: Struct with fields rr_ratio (row, NaN for the first beat),
%       reference_rr_ms (row), has_p (logical row), sinus_p (row of 1, 0 or
%       NaN), wide (logical row), dominant_qrs_ms, dominant_pr_ms.
%
% References:
%   Welch Allyn, MEANS ECG Physicians' Manual for Welch Allyn CP Series
%   Electrocardiographs, DIR 80011564 Ver F, 2016, pp. 38-42 (RR ratio limits
%   0.9 / 1.2, QRS duration 120 ms). Philips DXL ECG Algorithm Physician's
%   Guide, Revision J, 2025, p. 42 (premature and interpolated complexes). M.
%   Fatemi, An Overview of Electrocardiography: Devices, Features and
%   Diagnosis (Emory report, 2016), pp. 60, 66, 82. Drezner JA, et al. Br J
%   Sports Med 2017;51:704-731. doi:10.1136/bjsports-2016-097331 (p. 3).
%   Zeppenfeld K, Tfelt-Hansen J, de Riva M, et al. 2022 ESC Guidelines for
%   the management of patients with ventricular arrhythmias and the
%   prevention of sudden cardiac death. Eur Heart J 2022;43(40):3997-4126.
%   doi:10.1093/eurheartj/ehac262 (p. 16: a PVC has no preceding P wave).
%   Barold SS, Herweg B. Mobitz type II second-degree atrioventricular block.
%   Front Cardiovasc Med 2024;11:1450705. doi:10.3389/fcvm.2024.1450705 (p. 2:
%   0.02 s PR tolerance).
%   No published source gives the reference window, the P-template
%   correlation, the interpolation or the fusion limits; they are parameters.
%   Page numbers are PDF page indices.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: ref_window = 0 uses no dominant RR interval (it used all of them
%       before the beat); the premature RR ratio 0.9 documented as empirical
%       (the vendor citation removed); help text and comments synchronized
%       with the reviewed Python version
%   2026: A dominant-shape beat right after a premature beat is not tested
%       for lateness (its long RR interval is the compensatory pause):
%       ventricular bigeminy without P-wave data gave 'junctional_escape' for
%       every post-pause sinus beat; it now gives 'dominant'.
%   2026 (v5.1.0): compensatory_pause_tol (default 1.2): the beat after a
%       premature beat is exempt from the lateness test only when RR(i-1) +
%       RR(i) <= 2 x reference RR x compensatory_pause_tol (a compensatory
%       pause or shorter), in the dominant-shape branch (5.0.0: exempt
%       whatever the pause, Inf) and now also in the narrow other-shape
%       branch (5.0.0: never exempt, 0)
%   2026 (v5.1.0): Help: the last fall-back of the reference RR is stated as in
%       the code and the Python help (it applies to the last beat only, and is
%       first the median of the dominant-to-dominant RR intervals)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    r_peaks {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    dominant
    opts.qrs_ms = []
    opts.pr_ms = []
    opts.p_corr = []
    opts.paced = []
    opts.atrial {mustBeTextScalar} = 'discrete_p'
    opts.p_clear = []
    opts.premature_ratio (1,1) double = 0.9
    opts.escape_ratio (1,1) double = 1.2
    opts.ref_window (1,1) double = 4
    opts.pr_range_ms (1,2) double = [80 400]
    opts.p_corr_min (1,1) double = 0.8
    opts.wide_qrs_ms (1,1) double = 120
    opts.wide_delta_ms (1,1) double = 20
    opts.pr_tol_ms (1,1) double = 20
    opts.interp_sum_ratio (1,1) double = 1.3
    opts.fusion_pr_ms (1,1) double = 40
    opts.first_beat_pause (1,1) logical = true
    opts.pac_marked_ratio = []
    opts.pac_pr_delta_ms = []
    opts.compensatory_pause_tol (1,1) double = 1.2
end

paced_kinds = {'atrial', 'ventricular', 'av', 'biventricular'};
paced_classes = {'atrial_paced', 'ventricular_paced', 'av_paced', 'biventricular_paced'};

r = double(r_peaks(:)).';
nb = numel(r);
dom = logical(dominant(:).');
q = row_or_nan(opts.qrs_ms, nb);
pr = row_or_nan(opts.pr_ms, nb);
pc = row_or_nan(opts.p_corr, nb);
if isempty(opts.paced)
    pk = cell(1, nb);
elseif iscell(opts.paced)
    pk = opts.paced(:).';
else
    pk = cellstr(opts.paced(:).').';
end
if isempty(opts.p_clear)
    p_clr = true(1, nb);
else
    p_clr = logical(opts.p_clear(:).');
end
% RR interval before every beat (ms; NaN for the first).
rr = nan(1, nb);
if nb > 1
    rr(2 : end) = diff(r)*1000/fs;
end
% RR intervals between two dominant beats, and their median over the record (all RR intervals when there are none).
ii = 2 : nb;
nn = ii(dom(ii) & dom(ii - 1));
if ~isempty(nn)
    all_nn = rr(nn);
else
    all_nn = rr(2 : end); % rr(1) is NaN (no beat before)
end
if ~isempty(all_nn)
    glob = median(all_nn);
else
    glob = NaN;
end
% Reference RR per beat: up to ref_window dominant RR intervals before the beat, else after it (not counting the
% RR interval right after the beat).
w = opts.ref_window;
ref = nan(1, nb);
for i = 2 : nb
    if w > 0
        before = py_tail(nn(nn < i), w);
        after = py_head(nn(nn > i + 1), w);
    else
        before = []; % a window of 0 uses no dominant RR interval
        after = [];
    end
    if ~isempty(before)
        use = before;
    else
        use = after;
    end
    if ~isempty(use)
        ref(i) = median(rr(use));
    elseif i < nb
        ref(i) = 0.5*(rr(i) + rr(i + 1)); % no two consecutive dominant beats (e.g. bigeminy)
    else
        ref(i) = glob;
    end
end
% Timing, P wave and sinus P wave (NaN: unknown without a correlation).
ratio = rr./ref;
has_p = isfinite(pr) & pr >= opts.pr_range_ms(1) & pr <= opts.pr_range_ms(2);
sinus_p = nan(1, nb);
fin = isfinite(pc);
sinus_p(fin) = double(pc(fin) >= opts.p_corr_min);
% Dominant QRS duration and dominant PR: medians over the dominant beats (NaN when none is known).
if any(isfinite(q(dom)))
    dq = median(q(dom), 'omitnan');
else
    dq = NaN;
end
if any(dom & has_p)
    dpr = median(pr(dom & has_p), 'omitnan');
else
    dpr = NaN;
end
wide = false(1, nb);
for i = 1 : nb
    if isfinite(q(i))
        wide(i) = q(i) >= opts.wide_qrs_ms || (isfinite(dq) && q(i) >= dq + opts.wide_delta_ms);
    end
end
fib = any(strcmp(char(opts.atrial), {'fibrillation', 'flutter'}));
prem = isfinite(ratio) & ratio < opts.premature_ratio;
late = isfinite(ratio) & ratio > opts.escape_ratio;
% The beat after a premature beat is exempt from the lateness test when its pause is compensatory or shorter: the
% interval from the beat before the premature beat to this beat is at most two reference RR intervals ('equal to
% two R-R intervals of underlying rhythm', Emory report, p. 82) times compensatory_pause_tol.
after_prem = false(1, nb);
for i = 3 : nb % the premature beat i - 1 has a preceding RR interval, so i >= 3
    after_prem(i) = prem(i - 1) && isfinite(ref(i)) && ...
        rr(i - 1) + rr(i) <= 2.0 * ref(i) * opts.compensatory_pause_tol;
end
classes = cell(1, nb);
% First pass: every class but fusion, which needs to know whether the record has ventricular ectopy.
for i = 1 : nb
    % A paced beat takes its paced class.
    kp = 0;
    if (ischar(pk{i}) || isstring(pk{i})) && ~isempty(pk{i})
        kp = find(strcmp(char(pk{i}), paced_kinds), 1);
        if isempty(kp), kp = 0; end
    end
    if kp > 0
        classes{i} = paced_classes{kp};
        continue
    end
    % Fibrillation or flutter: no P-wave or supraventricular prematurity rules.
    if fib
        if dom(i)
            classes{i} = 'dominant';
        elseif wide(i)
            if prem(i)
                classes{i} = 'ventricular_premature';
            else
                classes{i} = 'aberrant';
            end
        else
            classes{i} = 'unclassified';
        end
        continue
    end
    % Dominant shape: atrial premature with a P wave that is not sinus, or sinus-like but markedly premature or at a
    % PR off the dominant PR (both rules off by default); junctional without a P wave.
    if dom(i)
        marked = ~isempty(opts.pac_marked_ratio) && isfinite(ratio(i)) && ratio(i) < opts.pac_marked_ratio;
        pr_off = ~isempty(opts.pac_pr_delta_ms) && isfinite(dpr) && isfinite(pr(i)) && ...
            abs(pr(i) - dpr) > opts.pac_pr_delta_ms;
        if prem(i) && has_p(i) && (sinus_p(i) == 0 || marked || pr_off)
            classes{i} = 'atrial_premature';
        elseif prem(i) && ~has_p(i)
            classes{i} = 'junctional_premature';
        elseif late(i) && ~has_p(i) && ~after_prem(i) % not in the compensatory (or shorter) pause of a premature beat
            classes{i} = 'junctional_escape';
        else
            classes{i} = 'dominant';
        end
        continue
    end
    % Other shape, wide, premature: aberrant only when a distinct, non-sinus P wave conducts it at a PR not shorter
    % than the dominant PR minus pr_tol_ms; else interpolated (no compensatory pause) or ventricular premature.
    if wide(i)
        if prem(i)
            conducted = has_p(i) && p_clr(i) && (~isfinite(dpr) || pr(i) >= dpr - opts.pr_tol_ms) && sinus_p(i) ~= 1;
            if conducted
                classes{i} = 'aberrant';
            elseif i < nb && dom(i + 1) && isfinite(rr(i + 1)) && (rr(i) + rr(i + 1))/ref(i) <= opts.interp_sum_ratio
                classes{i} = 'ventricular_interpolated';
            else
                classes{i} = 'ventricular_premature';
            end
        elseif late(i)
            if has_p(i)
                classes{i} = 'aberrant';
            else
                classes{i} = 'ventricular_escape';
            end
        elseif ~isfinite(ratio(i)) && opts.first_beat_pause && ~has_p(i) && i < nb && ...
                isfinite(rr(i + 1)) && isfinite(glob) && rr(i + 1)/glob > opts.escape_ratio
            % No preceding RR interval (the first beat): judged on the pause after it, 'Usually a PVC is
            % followed by a full compensatory pause' (Emory report, p. 82).
            classes{i} = 'ventricular_premature';
        else
            % Decided in the second pass.
            classes{i} = 'on_time_wide';
        end
    % Other shape, narrow.
    else
        if prem(i)
            if has_p(i)
                classes{i} = 'atrial_premature';
            else
                classes{i} = 'junctional_premature';
            end
        elseif late(i) && ~has_p(i) && ~after_prem(i) % as the dominant shape: not in a compensatory pause
            classes{i} = 'junctional_escape';
        else
            classes{i} = 'unclassified';
        end
    end
end
% Second pass: an on-time wide beat is fusion when its P wave comes early against the dominant PR and the record has
% ventricular ectopic beats; aberrant with a P wave, else unclassified.
v_ectopy = any(ismember(classes, {'ventricular_premature', 'ventricular_interpolated', 'ventricular_escape'}));
for i = 1 : nb
    if ~strcmp(classes{i}, 'on_time_wide')
        continue
    end
    if has_p(i) && isfinite(dpr) && pr(i) < dpr - opts.fusion_pr_ms && v_ectopy
        classes{i} = 'fusion';
    elseif has_p(i)
        classes{i} = 'aberrant';
    else
        classes{i} = 'unclassified';
    end
end
info = struct('rr_ratio', ratio, 'reference_rr_ms', ref, 'has_p', has_p, 'sinus_p', sinus_p, ...
    'wide', wide, 'dominant_qrs_ms', dq, 'dominant_pr_ms', dpr);
end

function v = row_or_nan(x, n)
% row_or_nan - An optional per-beat input as a 1 x n double row; all NaN (not
% delineated) when it is not given.
if isempty(x)
    v = nan(1, n);
else
    v = double(x(:).');
end
end

function y = py_tail(x, w)
% py_tail - The last w elements of x (all of them when x is shorter), for an
% integer w > 0; the Python reference's x[-w:].
y = x(max(numel(x) - w + 1, 1) : end);
end

function y = py_head(x, w)
% py_head - The first w elements of x (all of them when x is shorter), for an
% integer w > 0; the Python reference's x[:w].
y = x(1 : min(w, numel(x)));
end
