function flags = morph12_qrs_beat_delta_flags(v, dp, pad_ms)
% morph12_qrs_beat_delta_flags - The delta-wave test applied to every beat, for the beat count and the per-lead confidence (port of _beat_delta_flags of ecg_morphology_qrs_12lead).
%
%   A delta wave seen on the average beat may come from a few pre-excited
%   beats only; testing each beat tells how consistently it is present. For
%   every beat with numeric QRS points, the segment of the filtered record
%   from the beat's own QRS onset to its QRS offset, padded by pad_ms on both
%   sides so that the test sees the baseline before the upstroke, is passed
%   to the delta-wave test of qrs_delta_wave in each lead. Beats without QRS
%   points, or with NaN in any lead, are not counted.
%
% Syntax:
%   flags = morph12_qrs_beat_delta_flags(v, dp, pad_ms)
%
% Inputs:
%   v: A view of the delineation (detections_12lead_view)
%   dp: Struct of overrides of the qrs_delta_wave defaults ([] for none)
%   pad_ms: Margin on both sides of the beat's QRS (ms; beat_delta_pad_ms of
%       ecg_morphology_qrs_12lead)
%
% Outputs:
%   flags: Counted beats x leads (of v.leads) logical, true where the beat's
%       QRS passes the delta test in the lead; [] without the filtered signal
%       or when no beat is counted
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: The margin is the argument pad_ms (beat_delta_pad_ms; was the
%         constant BEAT_DELTA_PAD_MS)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = detections_12lead_constants();
flags = [];
if isempty(v.signals) || isempty(v.beats)
    return
end
pad = round(pad_ms * v.fs / c.ms_per_s);   % margin in samples
n = size(v.signals, 2);
nl = numel(v.leads);
rows = false(0, nl);
% Each beat's own QRS points, on the record axis; a beat without an ordered QRS onset and offset is skipped.
for b = v.beats
    [on, on_ok] = detections_12lead_number(b.points, 'qrs_onset');
    [off, off_ok] = detections_12lead_number(b.points, 'qrs_offset');
    if ~(on_ok && off_ok && off > on)
        continue
    end
    % Padded segment, clipped to the record.
    lo = round(max(on - pad, 1));
    hi = round(min(off + pad, n));
    row = false(1, nl);
    counted = true;
    for i = 1 : nl
        % on - lo + 1, off - lo + 1: the QRS points on the 1-based axis of the segment
        r = detections_12lead_morph(@qrs_delta_wave, v.signals(i, lo : hi), v.fs, on - lo + 1, off - lo + 1, dp);
        if isempty(r)
            counted = false;            % a lead of the beat contains NaN: the beat is not counted
            break
        end
        row(i) = isequal(r.present, true);
    end
    if counted
        rows(end + 1, :) = row; %#ok<AGROW>
    end
end
if ~isempty(rows)
    flags = rows;
end
end
