function c = detections_12lead_constants()
% detections_12lead_constants - Constants shared by the 12-lead detectors (lead sets, unit factors, guards).
%
%   Internal helper of the 12-lead detectors (MATLAB port of the constants
%   INDEPENDENT, MS_PER_S, PACED_KINDS, MIN_SEGMENT_SAMPLES and
%   NOTCH_PAD_FACTOR of oset.ecg._detections_12lead and STANDARD_LEADS of
%   oset.ecg._lead_names); not part of the public API.
%
%   The constants are read by beat_classify_12lead, ecg_morphology_p_12lead
%   / _qrs / _st_t, pacing_analysis_12lead, atrial_activity_12lead,
%   rhythm_analysis_12lead and sqi_ecg_12lead. They are fixed facts (lead
%   names, unit conversions, filter conventions, guards against degenerate
%   input), not tuning parameters; the tuning parameters are inputs of the
%   detectors.
%
% Syntax:
%   c = detections_12lead_constants()
%
% Outputs:
%   c: Struct:
%       independent: 1 x 8 cell, the linearly independent leads of the 12-lead
%           ECG (I, II, V1-V6; the limb leads III, aVR, aVL, aVF are derived
%           from I and II)
%       ms_per_s: ms per s (1000)
%       paced_kinds: 1 x 4 cell, the paced kinds of a beat (pace_spike_classify):
%           atrial, ventricular, av, biventricular
%       min_segment_samples: Fewest samples of a segment (a wave, an envelope
%           window) for its extremes, area or onset (count; 3): an interior
%           extreme needs a neighbour on each side. A guard against
%           degenerate input, in samples (6 ms at 500 Hz), not a
%           physiological limit
%       notch_pad_factor: Pad length of the zero-phase mains notch over the
%           longer filter coefficient vector (count; 3, scipy filtfilt's
%           default)
%       standard_leads: 1 x 18 cell, the standard lead names: the 12 leads, the
%           right precordial leads (V3R-V5R) and the posterior leads (V7-V9)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); the
%         P-correlation lag is an input of the callers (p_corr_lag_ms), not a
%         constant.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

c = struct( ...
    'independent', {{'I', 'II', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'}}, ...
    'ms_per_s', 1000.0, ...
    'paced_kinds', {{'atrial', 'ventricular', 'av', 'biventricular'}}, ...
    'min_segment_samples', 3, ...
    'notch_pad_factor', 3, ...
    'standard_leads', {{'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', ...
        'V3R', 'V4R', 'V5R', 'V7', 'V8', 'V9'}});
end
