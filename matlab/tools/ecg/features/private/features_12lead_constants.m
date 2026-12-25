function K = features_12lead_constants()
% features_12lead_constants - The constants of the detector, beat and serial
%   features of ecg_features_12lead (MATLAB port of the module constants of the
%   private Python module oset.ecg.features._features_12lead_detections).
%
%   The interval tolerances and pattern lengths (the limits of
%   features_12lead_beat_features, options of ecg_features_12lead) default to
%   RR_CONSISTENT_MS, PP_CONSISTENT_MS, PR_CONSTANT_MS, PATTERN_MAX_PERIOD and
%   NOTCH_MIN_PEAKS: OSET defaults (choices, not published thresholds), whose
%   reasons are given at each constant and in the help of ecg_features_12lead.
%
% Syntax:
%   K = features_12lead_constants()
%
% Outputs:
%   K: Struct of the constants (lead sets and class sets as cell arrays of char;
%       units in the comments)
%
% References:
%   Barold SS, Herweg B. Mobitz type II second-degree atrioventricular block: a
%   commonly overdiagnosed and misinterpreted arrhythmia. Front Cardiovasc Med
%   2024;11:1450705. doi:10.3389/fcvm.2024.1450705 (related material for
%   PR_CONSTANT_MS: constant PR intervals are defined without a numeric
%   tolerance).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

persistent C
if ~isempty(C)
    K = C;
    return
end
K = struct();
K.MS_PER_S = 1000.0;            % ms per s
K.MS_PER_MIN = 60000.0;         % ms per minute: rate (bpm) = 60000 / interval (ms)
K.PCT = 100.0;                  % percent per unit fraction
K.STANDARD_LEADS = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
K.RIGHT_PRECORDIAL = {'V1', 'V2', 'V3'};
% V1-V3 and their high positions (one and two intercostal spaces up): the leads of ST_morphology
K.BRUGADA_LEADS = [K.RIGHT_PRECORDIAL, {'V1_ICS3', 'V2_ICS3', 'V3_ICS3', 'V1_ICS2', 'V2_ICS2', 'V3_ICS2'}];
% the detector outputs ecg_features_12lead reads, in the order they are run
K.DETECTORS = {'pacing', 'quality', 'atrial', 'beats', 'rhythm', 'p_morphology', 'qrs_morphology', ...
    'st_t_morphology'};
% the fields of a full ecg_delineate_12lead result that the detectors read (a reduced delineation cannot be examined)
K.DETECTOR_KEYS = {'ecg_filtered', 'dominant', 'beat_labels', 'beat_lags', 'cluster_corr'};
K.FIBRILLATORY = {'fibrillation', 'flutter'};
K.PREMATURE = {'atrial_premature', 'junctional_premature', 'ventricular_premature', 'ventricular_interpolated'};
K.VPC = {'ventricular_premature', 'ventricular_interpolated'};
K.ESCAPE = {'junctional_escape', 'ventricular_escape'};
K.PACED_V = {'ventricular_paced', 'av_paced', 'biventricular_paced'};
K.PACED_ANY = [{'atrial_paced'}, K.PACED_V];
K.NOT_OF_THE_RHYTHM = [K.PREMATURE, {'unclassified'}];
% a beat class that a PVC can follow with its R peak on the T wave (a conducted beat)
K.R_ON_T_BEFORE = {'dominant', 'aberrant', 'atrial_premature'};
K.PAIR = 2;                     % count: a couplet; an RR interval with one conducted and one blocked atrial event
K.TEN_S = 10.0;                 % s: the 10-s tracing of the "per 10 s" count
% OSET defaults of the rhythm tolerances and pattern lengths (options of ecg_features_12lead; no published source
% fixes these values for automated measurement; all are kept from the ecg-diagnosis code). R-R and P-P: teaching
% texts draw the line of sinus arrhythmia at a P-P variation of either 0.12 s or 0.16 s; the defaults use the two
% values, 120 ms for R-R and 160 ms for P-P.
K.RR_CONSISTENT_MS = 120.0;     % ms: R-R intervals agree within this (OSET default; three small squares at 25 mm/s)
K.PP_CONSISTENT_MS = 160.0;     % ms: P-P intervals agree within this (OSET default; four small squares at 25 mm/s)
K.PATTERN_MAX_PERIOD = 4;       % beats: longest repeating pattern, up to quadrigeminy (OSET default)
K.PATTERN_MIN_CYCLES = 2;       % cycles: a pattern is seen at least twice
% PR: the definitions of a constant PR interval give no numeric tolerance (Barold and Herweg 2024); 40 ms, one small
% square at 25 mm/s, absorbs the jitter of the per-beat P onsets and QRS onsets (OSET default).
K.PR_CONSTANT_MS = 40.0;        % ms: per-beat PR intervals within this are constant (OSET default)
K.EDGE_BEAT_MIN_BEATS = 3;      % count: the edge-beat P rule needs at least this many beats
K.NOTCH_MIN_PEAKS = 2;          % count: peaks of one wave that make it notched (a notch splits a wave in two peaks)
% the default limits of features_12lead_beat_features: R-R, P-P and PR tolerances (ms), longest pattern (beats),
% notch peaks
K.DEFAULT_LIMITS = struct('rr_ms', K.RR_CONSISTENT_MS, 'pp_ms', K.PP_CONSISTENT_MS, 'pr_ms', K.PR_CONSTANT_MS, ...
    'max_period', K.PATTERN_MAX_PERIOD, 'notch_peaks', K.NOTCH_MIN_PEAKS);
% (detector, key, type) of the global features passed through
K.GLOBAL_PASSTHROUGH = {
    'atrial', 'P_waves', 'label'; 'atrial', 'edge_beat_p_unobserved', 'flag';
    'pacing', 'RV_paced_rhythm', 'flag';
    'p_morphology', 'P_notch_interval_ms', 'number'; 'p_morphology', 'P_terminal_axis_deg', 'number';
    'qrs_morphology', 'QRS_equiphasic', 'flag'; 'qrs_morphology', 'tall_biphasic_RS_several_leads', 'flag';
    'qrs_morphology', 'QRS_bizarre', 'flag';
    'st_t_morphology', 'TU_fusion', 'flag'; 'st_t_morphology', 'U_prominent', 'flag';
    'st_t_morphology', 'secondary_STT_changes', 'flag';
    'rhythm', 'rhythm', 'label'; 'rhythm', 'sinus_origin', 'flag'; 'rhythm', 'av_conduction', 'label';
    'rhythm', 'AV_dissociation', 'flag'; 'rhythm', 'PVC_morphology', 'label';
    'rhythm', 'V_run_morphology', 'label'; 'rhythm', 'short_coupled_PVC', 'flag';
    'rhythm', 'chaotic_deflections', 'flag'; 'rhythm', 'chaotic_ventricular_activity', 'flag';
    'rhythm', 'paroxysmal_onset_or_termination', 'flag'; 'rhythm', 'T_wave_alternans', 'flag';
    'rhythm', 'blocked_APC_count', 'number'};
% (detector, key, type, leads: a cell array, or [] for every lead of the detector) of the per-lead features
S = K.STANDARD_LEADS;
K.LEAD_PASSTHROUGH = {
    'qrs_morphology', 'delta_wave', 'flag', S;
    'qrs_morphology', 'prominent_R', 'flag', S;
    'qrs_morphology', 'broad_S', 'flag', S; 'qrs_morphology', 'monophasic_R', 'flag', S;
    'qrs_morphology', 'R_broad_notched_slurred', 'flag', [];
    'qrs_morphology', 'epsilon_wave', 'flag', K.RIGHT_PRECORDIAL;
    'qrs_morphology', 'J_wave_kind', 'label', S;
    'qrs_morphology', 'Jp_amp_uV', 'number', S;
    'st_t_morphology', 'ST_shape', 'label', []; 'st_t_morphology', 'ST_morphology', 'label', K.BRUGADA_LEADS;
    'st_t_morphology', 'ST_after_J_shape', 'label', S;
    'st_t_morphology', 'ST_convex', 'flag', S; 'st_t_morphology', 'T_biphasic', 'flag', S;
    'st_t_morphology', 'T_notched', 'flag', S;
    'st_t_morphology', 'T_prominent', 'flag', S;
    'st_t_morphology', 'T_symmetrical', 'flag', S};
% the earlier-ECG features: lead sets and the threshold names
K.STJ_PRIOR_LEADS = {'V2', 'V3'};
K.PICKS = {'earliest', 'latest'};
C = K;
end
