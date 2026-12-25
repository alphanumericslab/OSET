function best = detections_12lead_corr_at(a, onset, fs, lag_ms)
% detections_12lead_corr_at - Multilead correlation of the atrial residual at a P onset with the average-beat P template.
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.corr_at); not part of the public API.
%
%   Tells how much an atrial event of the QRST-cancelled residual looks like
%   the P wave of the average beat. The template is the average beat from its
%   P onset to its P offset in every atrial lead; the residual segment of the
%   same length starting at the event onset is compared with it. Both are
%   mean-removed per lead (the residual baseline differs between leads), and
%   one Pearson correlation is computed over all leads at once (the stacked
%   segments), so the leads with a large P wave weigh most and the polarity
%   pattern across leads counts. The correlation is maximised over the lags
%   within +-lag_ms of the onset, which absorbs the onset error of the event.
%
%   NaN without a template, or when the template window does not fit in the
%   record at any lag. A lag where either segment is flat (zero energy) has no
%   defined correlation and is skipped.
%
% Syntax:
%   r = detections_12lead_corr_at(a, onset, fs, lag_ms)
%
% Inputs:
%   a: The working atrial analysis (detections_12lead_atrial_state), a struct
%       with fields tpl (atrial leads x samples, the template; [] for none), tp
%       (the template's P onset, peak and offset, 1-based samples of tpl) and
%       residual (atrial leads x samples, the QRST-cancelled ECG)
%   onset: The P onset (1-based sample of the residual; rounded half away
%       from zero)
%   fs: Sampling frequency (Hz)
%   lag_ms: Lag range (ms; the caller's p_corr_lag_ms, 20 by default in
%       atrial_activity_12lead and beat_classify_12lead)
%
% Outputs:
%   r: The largest correlation over the lags (unitless, -1 .. 1), or NaN
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); the lag
%         range is an input (the caller's p_corr_lag_ms).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = detections_12lead_constants();
best = NaN;
if ~isfield(a, 'tpl') || isempty(a.tpl)
    return
end
% Template: the P wave of the average beat in every atrial lead, mean-removed per lead.
seg = a.tpl(:, a.tp(1) : a.tp(3));
seg = seg - mean(seg, 2);
r = a.residual;
% Slide the template over +-lag_ms around the event onset; a lag whose window leaves the record is skipped.
L = round(lag_ms * fs / c.ms_per_s);
best = -Inf;
for lag = -L : L
    s0 = round(onset) + lag;
    s1 = s0 + size(seg, 2) - 1;
    if s0 < 1 || s1 > size(r, 2)
        continue
    end
    % Pearson correlation over all leads at once (one correlation of the stacked, mean-removed segments).
    b = r(:, s0 : s1) - mean(r(:, s0 : s1), 2);
    den = sqrt(sum(seg .* seg, 'all') * sum(b .* b, 'all'));
    if den > 0 % a flat segment has no defined correlation
        best = max(best, sum(seg .* b, 'all') / den);
    end
end
% No lag fitted in the record (or all were flat).
if ~isfinite(best)
    best = NaN;
end
end
