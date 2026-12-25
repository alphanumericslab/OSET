function deg = morph12_qrs_terminal_axis(v, terminal_ms)
% morph12_qrs_terminal_axis - Frontal axis (deg) of the terminal QRS forces on the record's QRS window (port of _terminal_axis of ecg_morphology_qrs_12lead).
%
%   The terminal QRS forces (e.g. the late rightward forces of right bundle
%   branch block) are summarised by the frontal-plane direction of the last
%   terminal_ms of the QRS. In leads I and aVF, the mean level of the average
%   beat over the last terminal_ms before the global QRS offset, taken
%   against the level at the global QRS onset, is the projection of the
%   terminal QRS vector on the lead; the two projections give the frontal
%   axis (ecg_frontal_axis). A QRS shorter than terminal_ms is used whole.
%
% Syntax:
%   deg = morph12_qrs_terminal_axis(v, terminal_ms)
%
% Inputs:
%   v: A view of the delineation (detections_12lead_view)
%   terminal_ms: Length of the terminal QRS portion (ms)
%
% Outputs:
%   deg: The axis (deg); NaN without global QRS points, without leads I and
%       aVF, or with an undefined axis
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = detections_12lead_constants();
deg = NaN;
[on, on_ok] = detections_12lead_number(v.detection_points, 'qrs_onset');
[off, off_ok] = detections_12lead_number(v.detection_points, 'qrs_offset');
ki = find(strcmp(v.leads, 'I'), 1);
kf = find(strcmp(v.leads, 'aVF'), 1);
if ~(on_ok && off_ok && off > on) || isempty(v.avg) || isempty(ki) || isempty(kf)
    return
end
% Terminal window: the last k samples up to the global QRS offset.
k = round(terminal_ms * v.fs / c.ms_per_s);
on = round(on);
off = round(off);
lo = max(off - k, on);                  % a QRS shorter than terminal_ms: the whole QRS
vals = zeros(1, 2);
rows = [ki, kf];
% Projection on I and aVF: mean terminal level against the QRS-onset level.
for j = 1 : 2
    x = double(v.avg(rows(j), :));
    vals(j) = mean(x(lo : min(off, numel(x)))) - x(on);     % min: not past the end of the beat
end
a = ecg_frontal_axis(vals(1), vals(2));
if isfinite(a)
    deg = a;
end
end
