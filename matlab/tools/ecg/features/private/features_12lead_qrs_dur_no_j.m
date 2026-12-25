function d = features_12lead_qrs_dur_no_j(f, leads, lead_pts, fs)
% features_12lead_qrs_dur_no_j - QRS_dur_noJ_ms of ecg_features_12lead: the
%   longest lead QRS duration (ms) over the twelve standard leads whose
%   J_wave_kind is 'none' (MATLAB port of qrs_dur_no_j of the private Python
%   module oset.ecg.features._features_12lead_detections).
%
%   A lead whose QRS onset or end is absent is left out; NaN when a lead's QRS
%   onset or end was not delineated, or when no lead is left.
%
% Syntax:
%   d = features_12lead_qrs_dur_no_j(f, leads, lead_pts, fs)
%
% Inputs:
%   f: The feature struct (its J_wave_kind fields are read)
%   leads: Cell array of the delineation's leads
%   lead_pts: Cell array of the leads' point structs (Pon ... Uoff: a sample of
%       the average beat, [] absent, NaN not delineated)
%   fs: Sampling frequency (Hz)
%
% Outputs:
%   d: The duration (ms), NaN when it cannot be measured
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

K = features_12lead_constants();
durs = {};
for i = 1 : numel(K.STANDARD_LEADS)
    ld = K.STANDARD_LEADS{i};
    field = matlab.lang.makeValidName(sprintf('J_wave_kind[%s]', ld));
    k = find(strcmp(leads, ld), 1, 'last');
    if isempty(k) || ~isfield(f, field) || ~ischar(f.(field)) || ~strcmp(f.(field), 'none')
        continue
    end
    on = lead_pts{k}.QRSon;
    off = lead_pts{k}.QRSoff;
    if isempty(on) || isempty(off)
        durs{end + 1} = []; %#ok<AGROW>
    elseif isnan(on) || isnan(off)
        durs{end + 1} = NaN; %#ok<AGROW>
    else
        durs{end + 1} = (off - on) * K.MS_PER_S / fs; %#ok<AGROW>
    end
end
if isempty(durs)
    d = NaN;
    return
end
% the latest of the durations, absent leads left out, NaN when one is not measured (ecg_features_12lead's extreme)
used = [];
for i = 1 : numel(durs)
    v = durs{i};
    if ~isempty(v) && isnan(v)
        d = NaN;
        return
    end
    if ~isempty(v), used(end + 1) = v; end %#ok<AGROW>
end
if isempty(used), d = NaN; else, d = max(used); end
end
