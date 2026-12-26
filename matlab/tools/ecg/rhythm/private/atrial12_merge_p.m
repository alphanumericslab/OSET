function out = atrial12_merge_p(v, a, p)
% atrial12_merge_p - The candidate atrial events of atrial_activity_12lead: the per-beat P waves of the dominant beats, and the detected peaks not within merge_ms of one of them.
%
%   Private helper of atrial_activity_12lead (_merge_p of the Python
%   version). The delineated P waves of the dominant beats are the most
%   reliable atrial events; the atrial peak detector adds the P waves that
%   the beat-by-beat delineation does not see (non-conducted, dissociated or
%   ectopic atrial waves). The two lists are merged as follows:
%     1. A detected peak within merge_ms of a beat's P peak is that beat's P
%        wave: the beat's onset is kept, with the detector's template
%        correlation. Every other detected peak is a new candidate, with its
%        detected onset and correlation.
%     2. A beat's P wave the detector did not find gets its correlation from
%        detections_12lead_corr_at (best lag within p_corr_lag_ms).
%     3. Without a P template of the average beat, every correlation is
%        replaced by the correlation with a self template, the median of all
%        the events (local function self_corr), when there are at least
%        min_atrial_events events.
%     4. Two onsets closer than the atrial refractory period (refractory_ms)
%        are one wave: the beat's is kept, else the first.
%   corr is NaN where it is unknown.
%
% Syntax:
%   merged = atrial12_merge_p(v, a, p)
%
% Inputs:
%   v: The view of the delineation (detections_12lead_view)
%   a: The working analysis (atrial12_analysis)
%   p: The parameters of atrial_activity_12lead
%
% Outputs:
%   merged: n x 3 [onset (1-based sample), corr, from_beat (1 for a beat's
%       delineated P wave, 0 for a detected peak)], sorted by onset
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: The correlation lag and the fewest events are parameters (p_corr_lag_ms, min_atrial_events; were
%         module constants)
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
m = p.merge_ms * fs / c.ms_per_s;
core_pk = a.core_p(:, 3).';
nc = size(a.core_p, 1);
items = [round(a.core_p(:, 2)), nan(nc, 1), ones(nc, 1)];
info = a.info;
corr_core = nan(1, nc);
has_core = false(1, nc);
% A detected peak near a beat's P peak is that P wave (its correlation kept); the others are new candidates.
for j = 1 : numel(a.peaks)
    pk = a.peaks(j);
    if nc && min(abs(core_pk - pk)) <= m
        [~, k] = min(abs(core_pk - pk));
        corr_core(k) = info.corr(j);
        has_core(k) = true;
        continue
    end
    items(end + 1, :) = [fix(info.onset(j)), info.corr(j), 0]; %#ok<AGROW>
end
for i = 1 : nc
    if has_core(i)
        items(i, 2) = corr_core(i);
    else
        items(i, 2) = detections_12lead_corr_at(a, items(i, 1), fs, p.p_corr_lag_ms);
    end
end
[~, ix] = sort(items(:, 1));                     % stable, as Python's sort
items = items(ix, :);
if isempty(a.tpl) && size(items, 1) >= p.min_atrial_events
    items(:, 2) = self_corr(a, items(:, 1).', fs, p);
end
% Two onsets closer than the atrial refractory period are one wave: keep the beat's (or the first).
out = zeros(0, 3);
ref = p.refractory_ms * fs / c.ms_per_s;
for i = 1 : size(items, 1)
    it = items(i, :);
    if ~isempty(out) && it(1) - out(end, 1) < ref
        if it(3) && ~out(end, 3)
            out(end, :) = it;
        end
        continue
    end
    out(end + 1, :) = it; %#ok<AGROW>
end
end

function out = self_corr(a, onsets, fs, p)
% self_corr - Without a P template of the average beat: the multilead correlation of each atrial wave with the median of all
% of them (window self_window_ms from the onset, best lag within p_corr_lag_ms), so that P waves of one
% morphology are recognized as such (e.g. dissociated sinus P waves). The median template is robust to a minority
% of spurious events. All NaN when fewer than min_atrial_events events fit in the record with their window and lag.
c = detections_12lead_constants();
r = a.residual;
n = size(r, 2);
w = round(p.self_window_ms * fs / c.ms_per_s);
L = round(p.p_corr_lag_ms * fs / c.ms_per_s);
o0 = fix(onsets) - 1;                            % 0-based onsets, as the Python window tests
ok = o0(o0 - L >= 0 & o0 + w + L <= n);
out = nan(numel(onsets), 1);
if numel(ok) < p.min_atrial_events
    return
end
s = zeros(size(r, 1), w, numel(ok));
for i = 1 : numel(ok)
    s(:, :, i) = r(:, ok(i) + 1 : ok(i) + w);
end
% Sample-wise median of the windows, each lead's mean removed (correlation is insensitive to the offset).
tpl = median(s, 3);
tpl = tpl - mean(tpl, 2);
% Each event's best normalized multilead correlation with the template over the lags that keep its window in the
% record; NaN when no lag does.
for i = 1 : numel(onsets)
    best = -Inf;
    for lag = -L : L
        s0 = o0(i) + lag;
        s1 = s0 + w;
        if s0 < 0 || s1 > n
            continue
        end
        b = r(:, s0 + 1 : s1) - mean(r(:, s0 + 1 : s1), 2);
        den = sqrt(sum(tpl .* tpl, 'all') * sum(b .* b, 'all'));
        if den > 0
            best = max(best, sum(tpl .* b, 'all') / den);
        end
    end
    if isfinite(best)
        out(i) = best;
    end
end
end
