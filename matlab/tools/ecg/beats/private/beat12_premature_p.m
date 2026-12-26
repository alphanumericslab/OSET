function [bi, out] = beat12_premature_p(v, a, bi, cls, p)
% beat12_premature_p - Second look for the P wave of every narrow premature beat that beat_classify_12lead classed junctional.
%
%   The P wave of a premature atrial beat is 'premature, abnormal' (Emory
%   report), often small or on the preceding T wave, below the record-wide
%   threshold of the atrial peaks; without it the beat reads junctional. The
%   local search of atrial_activity_12lead looks from the longest PR of
%   pr_range_ms before the QRS onset (not before the preceding QRS offset +
%   premature_p_guard_ms) to the QRS onset; a P wave found at least the
%   shortest PR before the QRS onset gives the beat its PR, its template
%   correlation (best lag within p_corr_lag_ms) and a distinct P wave. Only
%   with discrete atrial activity (in fibrillation or flutter no P wave is
%   sought). Port of beat_classify_12lead._premature_p.
%
% Syntax:
%   [bi, out] = beat12_premature_p(v, a, bi, cls, p)
%
% Inputs:
%   v: The delineation view (detections_12lead_view)
%   a: The working atrial analysis (detections_12lead_atrial_state), or []
%   bi: The per-beat inputs (beat12_inputs)
%   cls: 1 x beats cell array of the beat classes
%   p: Struct of the options (premature_p_search, pr_range_ms,
%       premature_p_guard_ms, p_corr_lag_ms)
%
% Outputs:
%   bi: The per-beat inputs, pr_ms, p_corr and p_clear updated (Python: in
%       place)
%   out: 1 x k beats changed (1-based)
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project); MATLAB port
%   2026: The correlation lag is the parameter p_corr_lag_ms (was a module
%       constant)
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

out = zeros(1, 0);
if isempty(a) || ~isequal(a.activity, 'discrete_p') || ~p.premature_p_search
    return
end
c = detections_12lead_constants();
fs = v.fs;
for i = 1 : numel(cls)
    if ~strcmp(cls{i}, 'junctional_premature') || i == 1 || ~isfinite(bi.qrs_onset(i))
        continue
    end
    % Search window: the longest PR before the QRS onset, kept clear of the preceding QRS
    q = bi.qrs_onset(i);
    lo = q - p.pr_range_ms(2) * fs / c.ms_per_s;
    prev_off = bi.qrs_offset(i - 1);
    if isfinite(prev_off)
        lo = max(lo, prev_off + p.premature_p_guard_ms * fs / c.ms_per_s);
    end
    % A P wave closer to the QRS than the shortest PR cannot conduct it
    o = detections_12lead_local_p_search(a, lo, q, fs);
    if isnan(o) || (q - o) * c.ms_per_s / fs < p.pr_range_ms(1)
        continue
    end
    bi.pr_ms(i) = (q - o) * c.ms_per_s / fs;
    bi.p_corr(i) = detections_12lead_corr_at(a, o, fs, p.p_corr_lag_ms);
    bi.p_clear(i) = true;
    out(end + 1) = i; %#ok<AGROW>
end
end
