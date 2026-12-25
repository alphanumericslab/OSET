function a = detections_12lead_atrial_state(atrial)
% detections_12lead_atrial_state - Working form of an atrial_activity_12lead result for the beat and rhythm detectors.
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.atrial_state and events_list); not part of
%   the public API.
%
%   beat_classify_12lead and rhythm_analysis_12lead reuse the atrial analysis
%   of atrial_activity_12lead (the QRST-cancelled residual, the QRS mask, the
%   atrial envelope and its noise, the P-wave template) instead of repeating
%   it. This function rebuilds, from the fixed fields of the
%   atrial_activity_12lead output, the flat working struct their methods
%   read: the analysis fields, the parameters, the activity verdict and its
%   evidence, the atrial events as a numeric table and the P waves of the
%   beats as a numeric table. A record that was not examined gives [].
%
% Syntax:
%   a = detections_12lead_atrial_state(atrial)
%
% Inputs:
%   atrial: The output struct of atrial_activity_12lead, or []
%
% Outputs:
%   a: [] when atrial is [] or not examined; else a struct with fields rows,
%       residual, mask, info (from atrial.analysis), tpl (analysis.template),
%       tp (analysis.template_points), params, activity (atrial_activity),
%       evidence, march, merged (n x 3, the events as [onset (1-based sample),
%       corr, from_beat (0 or 1)]) and core_p (m x 3, the beats' P waves as
%       [beat (1-based), onset, peak (1-based samples, rounded half away from
%       zero)])
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A record not examined has no atrial analysis to reuse.
a = [];
if isempty(atrial) || ~isstruct(atrial) || ~isfield(atrial, 'examined') || ~isequal(atrial.examined, true)
    return
end
an = atrial.analysis;
bp = atrial.beat_p;
a = struct();
% The analysis: residual and QRS mask, envelope information, P template and its onset, peak and offset.
a.rows = an.rows;
a.residual = an.residual;
a.mask = an.mask;
a.info = an.info;
a.tpl = an.template;
a.tp = an.template_points;
% The parameters and the record-level verdict with its evidence.
a.params = atrial.params;
a.activity = atrial.atrial_activity;
a.evidence = atrial.evidence;
a.march = atrial.march;
% The events and the beats' P waves as numeric tables (one row each), sample indexes made integer.
a.merged = events_list(atrial.events);
a.core_p = [col(fix(double(bp.beat))), col(round(double(bp.onset))), col(round(double(bp.peak)))];
end

function m = events_list(ev)
% events_list - The [onset, corr, from_beat] rows (n x 3) of an events
% struct of atrial_activity_12lead: onset truncated to an integer sample,
% from_beat as 0 or 1.
m = [col(fix(double(ev.onset))), col(double(ev.corr)), col(double(logical(ev.from_beat)))];
end

function x = col(x)
% col - The values as a column.
x = reshape(x, [], 1);
end
