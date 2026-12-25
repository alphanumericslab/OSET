function out = features_12lead_run_detectors(ecg, fs, lead_names, delineation, given, run)
% features_12lead_run_detectors - The 12-lead detector outputs of
%   ecg_features_12lead: those given, and the others run when run is true and
%   their inputs are at hand (MATLAB port of run_detectors of the private Python
%   module oset.ecg.features._features_12lead_detections).
%
%   The detectors are pacing_analysis_12lead, sqi_ecg_12lead,
%   atrial_activity_12lead, beat_classify_12lead, rhythm_analysis_12lead and
%   ecg_morphology_p_12lead, ecg_morphology_qrs_12lead,
%   ecg_morphology_st_t_12lead, run in that order (each takes the outputs of the
%   earlier ones). Pacing, quality and beats need the recorded ECG; every
%   detector needs a full delineation (the fields DETECTOR_KEYS of
%   features_12lead_constants): with a reduced one only the given outputs are
%   used.
%
% Syntax:
%   out = features_12lead_run_detectors(ecg, fs, lead_names, delineation, given, run)
%
% Inputs:
%   ecg: The ECG, leads x samples (uV), or [] (not given)
%   fs: Sampling frequency (Hz)
%   lead_names: Lead names of the rows of ecg
%   delineation: The output of ecg_delineate_12lead
%   given: Struct of detector outputs given by the caller (fields of DETECTORS),
%       or []
%   run: Run the detectors not given (logical)
%
% Outputs:
%   out: Struct {detector: output} over DETECTORS (only the fields given or run)
%
%   Errors: ecg_features_12lead:input (given holds a field that is not a
%   detector).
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
% Detector outputs given by the caller are used as they are; the others are run here when possible.
if isempty(given)
    out = struct();
elseif isstruct(given) && isscalar(given)
    out = given;
else
    error('ecg_features_12lead:input', 'detections: a struct of detector outputs is expected');
end
unknown = sort(setdiff(fieldnames(out), K.DETECTORS));
if ~isempty(unknown)
    error('ecg_features_12lead:input', 'detections: unknown keys {%s}; known: {%s}', strjoin(unknown, ', '), ...
        strjoin(K.DETECTORS, ', '));
end
if ~run || ~all(isfield(delineation, K.DETECTOR_KEYS))
    return                       % a reduced delineation cannot be examined: only the given outputs
end
d = delineation;
have_ecg = ~isempty(ecg);
% The chain of the detectors: pacing, quality, atrial activity, beat classes, rhythm; then the morphology.
if have_ecg && ~isfield(out, 'pacing')
    out.pacing = pacing_analysis_12lead(ecg, fs, d, lead_names);
end
if have_ecg && ~isfield(out, 'quality')
    out.quality = sqi_ecg_12lead(ecg, fs, d, lead_names, pacing=get_or(out, 'pacing'));
end
if ~isfield(out, 'atrial')
    out.atrial = atrial_activity_12lead(d, fs, pacing=get_or(out, 'pacing'));
end
if have_ecg && ~isfield(out, 'beats')
    out.beats = beat_classify_12lead(ecg, fs, d, lead_names, atrial=out.atrial, pacing=get_or(out, 'pacing'), ...
        quality=get_or(out, 'quality'));
end
if ~isfield(out, 'rhythm') && isfield(out, 'beats')
    out.rhythm = rhythm_analysis_12lead(d, fs, atrial=out.atrial, beats=out.beats);
end
if ~isfield(out, 'p_morphology')
    out.p_morphology = ecg_morphology_p_12lead(d, fs);
end
if ~isfield(out, 'qrs_morphology')
    out.qrs_morphology = ecg_morphology_qrs_12lead(d, fs);
end
if ~isfield(out, 'st_t_morphology')
    out.st_t_morphology = ecg_morphology_st_t_12lead(d, fs);
end
end

function v = get_or(s, name)
% Python dict.get: the field, or [] (None) when it is not there.
if isfield(s, name), v = s.(name); else, v = []; end
end
