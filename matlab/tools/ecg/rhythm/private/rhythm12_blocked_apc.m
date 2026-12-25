function count = rhythm12_blocked_apc(v, a, cls, q)
% rhythm12_blocked_apc - blocked_APC_count of rhythm_analysis_12lead: the blocked (non-conducted) premature atrial beats, 'a premature P wave not followed by a QRS complex', counted on the pauses of the record.
%
%   A pause (an RR at least pause_ratio times the median) after a dominant
%   beat that is itself on time (its own RR at least prev_ratio_min times the
%   median; the pause after a conducted premature beat is that beat's own)
%   counts when either
%   - a selected atrial event inside the pause is premature (at most
%     premature_pp_ratio median PP after the previous one) and no QRS onset
%     follows within conduct_ms (visible blocked P wave), or
%   - the T window of the beat before the pause holds a hidden atrial wave:
%     the QRS-T cancellation residual there (the peak over the window of
%     the RMS across the atrial leads, each lead's median over the window
%     removed) is at least residual_ratio times the median of the other beats'
%     windows and at least residual_min_uv (the premature P wave falls on the
%     T wave and is not detected).
%   A pause whose atrial events come on time is AV block or a sinus pause and
%   is not counted. 0 unless the atrial activity is discrete P waves; NaN (not
%   examined) with fewer than min_beats (4 by default) beats or without the
%   QRS-T residual. Low sensitivity: most blocked premature atrial beats are
%   not found. MATLAB port of rhythm_analysis_12lead._blocked_apc.
%
% Syntax:
%   count = rhythm12_blocked_apc(v, a, cls, q)
%
% Inputs:
%   v: The delineation view (detections_12lead_view)
%   a: The working atrial analysis (detections_12lead_atrial_state), or []
%   cls: 1 x beats cell array of the beat classes
%   q: Struct of the options (min_beats, pause_ratio, prev_ratio_min,
%       t_from_ms, t_to_ms, t_before_next_ms, residual_ratio,
%       residual_min_uv, premature_pp_ratio, conduct_ms)
%
% Outputs:
%   count: The count (double), or NaN when not examined
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: The fewest beats is the option min_beats (blocked_min_beats; was a constant)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

BLOCKED_MIN_WINDOW_MS = 60.0;   % ms: shortest T window of the hidden atrial wave of a blocked premature beat
c = detections_12lead_constants();
nb = numel(v.beats);
if nb < q.min_beats || isempty(a) || ~isfield(a, 'residual')
    count = NaN;
    return
end
if ~isequal(a.activity, 'discrete_p')
    count = 0;
    return
end
fs = v.fs;
n_of = @(ms) round(ms * fs / c.ms_per_s);
r = double([v.beats.r_peak]);
rr = rr_interval_series(r, fs);
med = median(rr);
res = double(a.residual);
% Residual level in the T window after each beat (ending before the next QRS): the peak over the window of the
% RMS across the atrial leads, each lead's median over the window removed; NaN when the window is too short or
% leaves the record.
win = nan(1, nb - 1);
for i = 1 : nb - 1
    lo = r(i) + n_of(q.t_from_ms);
    hi = r(i) + n_of(min(q.t_to_ms, rr(i) - q.t_before_next_ms));   % 1-based, one past the window's end
    if hi - lo < n_of(BLOCKED_MIN_WINDOW_MS) || hi - 1 > size(res, 2)
        continue
    end
    seg = res(:, lo : hi - 1);
    seg = seg - median(seg, 2);
    win(i) = max(sqrt(mean(seg .^ 2, 1)), [], 'includenan');
end
% The selected atrial events and the QRS onsets (the R peak when a beat has no QRS onset: the nearest ventricular
% fiducial, within about half a QRS of the onset and far inside conduct_ms)
po = [];
if ~isempty(a.merged)
    po = sort(reshape(a.merged(:, 1), 1, []));
end
if numel(po) >= 2
    pp = rr_interval_series(po, fs, 'kind', 'events');
else
    pp = [];
end
has_pp = ~isempty(pp);
if has_pp
    med_pp = median(pp);
end
qon = r;
for i = 1 : nb
    pts = v.beats(i).points;
    if isfield(pts, 'qrs_onset') && ~isempty(pts.qrs_onset)
        qon(i) = double(pts.qrs_onset);
    end
end
count = 0;
% Each pause after an on-time dominant beat: first a visible premature P wave, else a hidden one on the T wave.
for i = 2 : nb - 1
    if rr(i) < q.pause_ratio * med || ~strcmp(cls{i}, 'dominant') || rr(i - 1) < q.prev_ratio_min * med
        continue
    end
    hit = '';
    if has_pp
        inside = po(po > r(i) & po < r(i + 1));
        for o = inside
            prev = po(po < o);
            if ~isempty(prev) && (o - prev(end)) * c.ms_per_s / fs <= q.premature_pp_ratio * med_pp && ...
                    ~any(qon > o & qon <= o + n_of(q.conduct_ms))
                hit = 'visible';
                break
            end
        end
    end
    % Hidden wave: the T-window level against the median of the other beats' T windows
    if isempty(hit) && isfinite(win(i))
        others = win([1 : i - 1, i + 1 : end]);
        if any(isfinite(others))
            base = median(others(~isnan(others)));          % median of the measured windows
        else
            base = NaN;
        end
        if isfinite(base) && win(i) >= q.residual_ratio * base && win(i) >= q.residual_min_uv
            hit = 'hidden';
        end
    end
    if ~isempty(hit)
        count = count + 1;
    end
end
end
