function tests = test_ecg_features_12lead
% test_ecg_features_12lead - ecg_features_12lead (MATLAB port of the Python
%   function; the tests of python/tests/unit/test_ecg_features_12lead.py).
%
%   The features of a synthetic average beat with waves of known size (piecewise
%   linear between samples, so every amplitude, crossing and duration is exact),
%   the 12SL measurement-matrix keys, the states of absent and not-delineated
%   waves, the two readings of the global intervals, the atrial rate with missed
%   P waves, the beat features of given beat classes, QRS_notched and its limit,
%   the rhythm tolerances and pattern lengths as inputs, the serial features from
%   earlier ECGs, the P points in fibrillation, the detectors given, run or
%   absent, and the fused features on ecg_0006 with a small synthetic feature
%   calibration. The samples of the synthetic beat are those of the Python test
%   plus 1 (1-based). The features of real records are checked against the
%   Python reference cases by test_python_reference (test_ecg_features_12lead).
%
% Revision History:
%   2026: First version (MATLAB port of the Python tests)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));     % the repository root
tc.TestData.root = root;
end

% ------------------------------------------------------------------------------------------------- synthetic beat
function c = C()
% The constants of the synthetic beat: FS (Hz), N (samples), RR (samples between the R peaks), MS (ms per sample),
% TOL (relative tolerance of exact values), the leads, the knots (1-based sample, uV) and the points.
c.FS = 500.0;
c.N = 600;
c.RR = 500;
c.MS = 1000.0 / c.FS;
c.TOL = 1e-12;
c.LEADS = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
% P 100 uV, Q -50, R 1000, S -300 uV, T 300 uV, zero baseline
c.KNOTS = [0 0; 130 0; 150 100; 170 0; 235 0; 240 -50; 244 0; 250 1000; 256 0; 262 -300; 270 0; 340 0; ...
    400 300; 450 0; c.N - 1 0] + [1 0];
c.POINTS = struct('p_onset', 131, 'p_peak', 151, 'p_offset', 171, 'qrs_onset', 236, 'qrs_offset', 271, ...
    't_onset', 341, 't_peak', 401, 't_offset', 451, 'u_onset', [], 'u_peak', [], 'u_offset', []);
% A biphasic P wave (P +80 uV, P' -60 uV on a P baseline of +20 uV), an RSR'S' QRS, an ST segment rising from the
% J point and a biphasic T wave (T, then T' -100 uV)
c.KNOTS2 = [0 20; 130 20; 145 100; 160 20; 175 -40; 190 20; 235 0; 245 800; 252 0; 256 -300; 260 0; 264 400; ...
    268 0; 272 -200; 276 0; 336 100; 400 300; 450 0; 470 -100; 490 0; c.N - 1 0] + [1 0];
c.POINTS2 = struct('p_onset', 131, 'p_peak', 146, 'p_offset', 191, 'qrs_onset', 236, 'qrs_offset', 277, ...
    't_onset', 337, 't_peak', 401, 't_offset', 491, 'u_onset', [], 'u_peak', [], 'u_offset', []);
end

function x = beat(knots)
c = C();
if nargin < 1, knots = c.KNOTS; end
x = interp1(knots(:, 1), knots(:, 2), 1 : c.N);
end

function d = delineation(points, lead_points)
c = C();
if nargin < 1 || isempty(points), points = c.POINTS; end
if nargin < 2 || isempty(lead_points), lead_points = repmat({points}, 1, numel(c.LEADS)); end
beats = cell(1, 10);
for k = 0 : 9
    beats{k + 1} = struct('p_onset', 131 + k * c.RR);
end
d = struct('leads', {c.LEADS}, 'avg_beat', repmat(beat(), numel(c.LEADS), 1), ...
    'r_peaks', 251 + (0 : 9) * c.RR, ...
    'named_points', struct('global_points', points, 'leads', {lead_points}, 'beats', {beats}));
end

function d = delineation2(points)
c = C();
if nargin < 1, points = c.POINTS2; end
d = delineation(points);
d.avg_beat = repmat(beat(c.KNOTS2), numel(c.LEADS), 1);
end

function f = features(varargin)
% ecg_features_12lead of the synthetic delineation (the first argument, else the default one).
c = C();
if mod(numel(varargin), 2)
    d = varargin{1};
    varargin = varargin(2 : end);
else
    d = delineation();
end
f = ecg_features_12lead([], c.FS, c.LEADS, 'delineation', d, varargin{:});
end

function p = drop(p, prefix)
% The points without the fields starting with prefix (not delineated).
names = fieldnames(p);
p = rmfield(p, names(startsWith(names, prefix)));
end

function verifyAllNaN(tc, f, keys)
for i = 1 : numel(keys)
    tc.verifyTrue(isnan(f.(keys{i})), keys{i});
end
end

% ------------------------------------------------------------------------------------------------- waves
function test_waves_of_a_known_beat(tc)
c = C(); MS = c.MS;
f = features();
% QRS: Q, R, S at the knots; durations between the zero crossings; magnitudes for the negative waves.
tc.verifyEqual([f.Q_amp_uV_V2_, f.R_amp_uV_V2_, f.S_amp_uV_V2_], [50.0, 1000.0, 300.0]);
tc.verifyEqual([f.Rp_amp_uV_V2_, f.Sp_amp_uV_V2_, f.QS_amp_uV_V2_], [0.0, 0.0, 0.0]);
tc.verifyEqual([f.Q_dur_ms_I_, f.R_dur_ms_I_, f.S_dur_ms_I_], [9, 12, 14] * MS);
tc.verifyEqual([f.R_peak_time_ms_I_, f.R1_peak_time_ms_I_], [15, 15] * MS);
tc.verifyEqual(f.R_initial_peak_time_ms_I_, 0.0);            % the QRS starts with Q
tc.verifyEqual([f.QRS_net_uV_I_, f.QRS_pp_uV_I_], [700.0, 1300.0]);
tc.verifyEqual([f.QS_complex_I_, f.qR_pattern_I_, f.rS_pattern_I_, f.rsR_pattern_I_], zeros(1, 4));
% P wave, ST segment, T and U waves.
tc.verifyEqual([f.P_amp_uV_I_, f.P_initial_pos_uV_I_, f.P_lead_dur_ms_I_], [100.0, 100.0, 40 * MS]);
tc.verifyEqual([f.P_terminal_force_uVms, f.P_terminal_neg_amp_uV, f.P_terminal_neg_dur_ms], [0.0, 0.0, 0.0]);
tc.verifyEqual([f.STJ_uV_I_, f.STJ_depression_uV_I_, f.STJ_iso_uV_I_, f.PTa_shift_uV_I_], zeros(1, 4));
tc.verifyEqual([f.T_amp_uV_I_, f.T_depth_uV_I_, f.T_neg_depth_uV_I_, f.U_amp_uV_I_], [300.0, 0.0, 0.0, 0.0]);
% Global intervals, QTc and the frontal axes (I and aVF equal: atan2(2/sqrt(3), 1)).
tc.verifyEqual([f.PR_interval_ms, f.P_dur_ms, f.QRS_dur_ms, f.QT_interval_ms], [105, 40, 35, 215] * MS);
tc.verifyEqual(f.QTc_bazett_ms, qt_correction(f.QT_interval_ms, 1000.0, method='bazett'));
tc.verifyEqual(f.QRS_axis_deg, rad2deg(atan2(2.0 / sqrt(3.0), 1.0)), 'RelTol', c.TOL);
tc.verifyEqual(f.P_axis_deg, f.QRS_axis_deg, 'RelTol', c.TOL);
% Rhythm: 10 beats 1 s apart, the P onsets of the beats as atrial events.
tc.verifyEqual([f.ventricular_rate_bpm, f.RR_mean_ms, f.R_peaks_count], [60.0, 1000.0, 10.0]);
tc.verifyEqual([f.atrial_rate_bpm, f.atrial_events_count, f.atrial_per_RR_mode_count], [60.0, 10.0, 1.0]);
tc.verifyEqual([f.RR_sd_ms, f.RR_variation_pct], [0.0, 0.0]);
end

function test_measurement_matrix_keys(tc)
% The measurements of the GE 12SL measurement matrix (12SL Physician Guide v24, pp. 32-33 and 159-160), on a beat
% of known waves.
c = C(); MS = c.MS; TOL = c.TOL;
x = beat(c.KNOTS2);
f = features(delineation2());
% ST at J + RR/16 and J + RR/8 (RR 1000 ms: 31.25 and 62.5 samples after J), against the QRS-onset level.
tc.verifyEqual(f.ST_RR16_uV_V2_, x(308) + 0.25 * (x(309) - x(308)), 'RelTol', TOL);
tc.verifyEqual(f.ST_RR16_uV_V2_, 100.0 * 31.25 / 60.0, 'RelTol', TOL);
tc.verifyEqual(f.ST_RR8_uV_V2_, 100.0 + 200.0 * 2.5 / 64.0, 'RelTol', TOL);
% The lead's QRS duration, net area (R 13600, S -2400, R' 3200, S' -1600 uV ms) and S' duration.
tc.verifyEqual(f.QRS_lead_dur_ms_I_, 41 * MS);
tc.verifyEqual(f.QRS_area_uVms_I_, 12800.0, 'RelTol', TOL);
tc.verifyEqual([f.Sp_dur_ms_I_, f.Rp_dur_ms_I_], [8, 8] * MS, 'RelTol', TOL);
% P onset 20 uV above the QRS-onset level; P and P' against the line from P onset to P end, signed.
tc.verifyEqual(f.P_onset_amp_uV_I_, 20.0);
tc.verifyEqual([f.P_signed_amp_uV_I_, f.Pp_amp_uV_I_], [80.0, -60.0]);
tc.verifyEqual(f.Pp_dur_ms_I_, 30 * MS, 'RelTol', TOL);
tc.verifyEqual(f.P_area_uVms_I_, 0.5 * 30 * MS * 80.0, 'RelTol', TOL);
tc.verifyEqual(f.Pp_area_uVms_I_, -0.5 * 30 * MS * 60.0, 'RelTol', TOL);
tc.verifyEqual(f.P_amp_uV_I_, 80.0);                      % the largest upright component, unchanged
% T (from T onset) and T' against the QRS-onset level; the T axis of the net T deflections of I and aVF.
tc.verifyEqual(f.T_area_uVms_I_, (100.0 + 300.0) / 2 * 64 * MS + 300.0 / 2 * 50 * MS, 'RelTol', TOL);
tc.verifyEqual(f.Tp_amp_uV_I_, -100.0);
tc.verifyEqual(f.Tp_dur_ms_I_, 40 * MS, 'RelTol', TOL);
tc.verifyEqual(f.T_amp_uV_I_, 300.0);
tc.verifyEqual(f.T_axis_deg, rad2deg(atan2(2.0 / sqrt(3.0), 1.0)), 'RelTol', TOL);
% A beat with one P and one T component: P', T' and S' are sizes of absent waves (0).
g = features();
tc.verifyEqual([g.Pp_amp_uV_I_, g.Pp_dur_ms_I_, g.Tp_amp_uV_I_, g.Sp_dur_ms_I_], zeros(1, 4));
tc.verifyEqual(g.T_axis_deg, g.QRS_axis_deg, 'RelTol', TOL);
end

function test_measurement_matrix_keys_missing_values(tc)
c = C(); MS = c.MS; TOL = c.TOL;
% Absent P wave ([]): sizes 0, the level at an absent P onset NaN; P not delineated: NaN.
p = c.POINTS2; p.p_onset = []; p.p_peak = []; p.p_offset = [];
f = features(delineation2(p));
tc.verifyEqual([f.P_signed_amp_uV_I_, f.P_area_uVms_I_, f.Pp_amp_uV_I_, f.Pp_dur_ms_I_], zeros(1, 4));
tc.verifyTrue(isnan(f.P_onset_amp_uV_I_));
f = features(delineation2(drop(c.POINTS2, 'p_')));
verifyAllNaN(tc, f, {'P_signed_amp_uV_I_', 'P_area_uVms_I_', 'Pp_amp_uV_I_', 'Pp_dur_ms_I_', 'Pp_area_uVms_I_', ...
    'P_onset_amp_uV_I_'});
% T onset not delineated: the T wave runs from the J point; T end not delineated: the T waves are NaN.
f = features(delineation2(rmfield(c.POINTS2, 't_onset')));
tc.verifyEqual(f.T_area_uVms_I_, 100.0 / 2 * 60 * MS + 40600.0, 'RelTol', TOL);
tc.verifyEqual(f.Tp_amp_uV_I_, -100.0);
f = features(delineation2(rmfield(c.POINTS2, 't_offset')));
verifyAllNaN(tc, f, {'T_area_uVms_I_', 'Tp_dur_ms_I_', 'T_axis_deg'});
% QRS not delineated: its duration, area, S' duration and the ST levels are NaN; no mean RR: no ST at J + RR/k.
f = features(delineation2(rmfield(c.POINTS2, 'qrs_offset')));
verifyAllNaN(tc, f, {'QRS_lead_dur_ms_I_', 'QRS_area_uVms_I_', 'Sp_dur_ms_I_', 'ST_RR16_uV_I_', 'ST_RR8_uV_I_'});
d = delineation2();
d.r_peaks = d.r_peaks(1);
f = features(d);
verifyAllNaN(tc, f, {'ST_RR16_uV_I_', 'ST_RR8_uV_I_'});
tc.verifyEqual(f.STJ_uV_I_, 0.0);
% J + RR/8 beyond the average beat: not measured.
d = delineation2();
d.r_peaks = 251 + (0 : 9) * 6 * c.RR;            % RR 6 s: J + 750 ms > N
f = features(d);
tc.verifyTrue(isnan(f.ST_RR8_uV_I_));
tc.verifyTrue(isfinite(f.ST_RR16_uV_I_));
end

function test_vcg_of_identical_leads(tc)
% Every lead the same: the loop is a straight line through the origin along the Kors weights' column sums; its
% time is that of the R peak, and a straight line has no rotation.
c = C();
f = features();
tc.verifyEqual(f.VCG_QRS_max_time_ms, 15 * c.MS);
tc.verifyTrue(f.VCG_QRS_horizontal_rotation_pct == 0.0 || isnan(f.VCG_QRS_horizontal_rotation_pct));
dd = abs(f.VCG_QRS_max_frontal_deg - f.VCG_QRS_mean_frontal_deg);
tc.verifyTrue(dd <= 1e-9 || abs(dd - 180.0) < 1e-9);
tc.verifyGreaterThan(f.VCG_QRS_max_mag_uV, 0);
tc.verifyGreaterThan(f.VCG_QRS_spatial_velocity_mean_ratio, 0);
end

function test_absent_and_not_delineated_waves(tc)
c = C();
% An absent P wave ([]: looked for, not there): sizes 0, intervals NaN; not delineated (field left out): NaN.
p = c.POINTS; p.p_onset = []; p.p_peak = []; p.p_offset = [];
f = features(delineation(p));
tc.verifyEqual([f.P_amp_uV_I_, f.P_initial_pos_uV_I_], [0.0, 0.0]);
verifyAllNaN(tc, f, {'PR_interval_ms', 'P_lead_dur_ms_I_', 'P_axis_deg', 'STJ_iso_uV_I_'});
% The terminal P component of an absent P wave is a size: 0, not NaN.
tc.verifyEqual([f.P_terminal_force_uVms, f.P_terminal_neg_amp_uV, f.P_terminal_neg_dur_ms], [0.0, 0.0, 0.0]);
f = features(delineation(drop(c.POINTS, 'p_')));
verifyAllNaN(tc, f, {'P_amp_uV_I_', 'PR_interval_ms', 'P_terminal_force_uVms', 'P_terminal_neg_amp_uV', ...
    'P_terminal_neg_dur_ms'});
% A QRS not delineated in one lead: its waves are NaN; the lead extremes are not measured.
lead = repmat({c.POINTS}, 1, numel(c.LEADS));
lead{strcmp(c.LEADS, 'V3')} = rmfield(c.POINTS, 'qrs_offset');
f = features(delineation([], lead), 'global_intervals', 'lead_extremes');
verifyAllNaN(tc, f, {'R_amp_uV_V3_', 'QS_complex_V3_', 'QRS_dur_ms'});
tc.verifyEqual(f.R_amp_uV_V2_, 1000.0);
tc.verifyFalse(isnan(f.PR_interval_ms));
% An absent T wave ([] for its three points, e.g. a flat T below t_min_uv): sizes 0, as the P and U waves (v5.1.0,
% audit 02-02; they were NaN); the QT interval to the absent point is NaN.
p = c.POINTS; p.t_onset = []; p.t_peak = []; p.t_offset = [];
f = features(delineation(p));
tc.verifyEqual([f.T_amp_uV_I_, f.T_depth_uV_I_, f.T_neg_depth_uV_I_], [0.0, 0.0, 0.0]);
tc.verifyEqual([f.T_area_uVms_I_, f.Tp_amp_uV_I_, f.U_amp_uV_I_], [0.0, 0.0, 0.0]);
tc.verifyTrue(isnan(f.QT_interval_ms));
tc.verifyEqual(f.STJ_uV_I_, 0.0);
% A T wave not delineated (fields left out): not measured, NaN.
f = features(delineation(drop(c.POINTS, 't_')));
verifyAllNaN(tc, f, {'T_amp_uV_I_', 'T_depth_uV_I_', 'T_neg_depth_uV_I_'});
end

function test_p_terminal_force_of_an_entirely_negative_p_wave(tc)
% Convention stated in the help (ecg-diagnosis review F4): the terminal component of a monophasic inverted P wave
% in V1 is the whole wave, so the force is the P depth x the P duration (100 uV x 80 ms), not 0.
c = C();
knots = c.KNOTS;
inP = knots(:, 1) >= 131 & knots(:, 1) <= 171;
knots(inP, 2) = -knots(inP, 2);
d = delineation();
d.avg_beat = repmat(beat(knots), numel(c.LEADS), 1);
f = features(d);
tc.verifyEqual([f.P_terminal_neg_amp_uV, f.P_terminal_neg_dur_ms], [100.0, 40 * c.MS]);
tc.verifyEqual(f.P_terminal_force_uVms, 100.0 * 40 * c.MS);
tc.verifyEqual(f.P_amp_uV_V1_, 0.0); % no upright component
end

function test_global_intervals_from_points_or_lead_extremes(tc)
c = C(); MS = c.MS;
lead = repmat({c.POINTS}, 1, numel(c.LEADS));
lead{strcmp(c.LEADS, 'V1')}.qrs_onset = 231;     % an earlier QRS onset in V1
lead{strcmp(c.LEADS, 'V5')}.t_offset = 461;      % a later T end in V5
d = delineation([], lead);
g = features(d);
e = features(d, 'global_intervals', 'lead_extremes');
tc.verifyEqual([g.QRS_dur_ms, e.QRS_dur_ms], [35, 40] * MS);
tc.verifyEqual([g.QT_interval_ms, e.QT_interval_ms], [215, 230] * MS);
tc.verifyEqual(e.PR_interval_ms, 100 * MS);
% A T end not delineated in a lead is left out of the QT (a flat T wave), not of the QRS duration.
lead{strcmp(c.LEADS, 'V5')} = rmfield(lead{strcmp(c.LEADS, 'V5')}, 't_offset');
e = features(delineation([], lead), 'global_intervals', 'lead_extremes');
tc.verifyEqual(e.QT_interval_ms, 220 * MS);
end

function test_atrial_rate_counts_missed_p_waves(tc)
% P-P of 2000, 2000 and 4000 ms: the last spans two cycles, so 4 cycles in 8 s (30 bpm, not 22.5 bpm).
p = [0, 1000, 2000, 4000] + 1;
f = features('atrial_peaks', p);
tc.verifyEqual([f.atrial_rate_bpm, f.PP_mean_ms], [30.0, 8000.0 / 3]);
f = features('atrial_peaks', p, 'atrial_activity', 'fibrillation', 'atrial_cycle_ms', 150.0);
tc.verifyEqual(f.atrial_rate_bpm, 400.0);
end

function test_input_checks(tc)
c = C();
id = 'ecg_features_12lead:input';
tc.verifyError(@() features('global_intervals', 'median'), id);
tc.verifyError(@() features('reference', 'nurses'), id);
tc.verifyError(@() features('fuse_features', true), id);              % no ECG to run the methods on
tc.verifyError(@() ecg_features_12lead([], c.FS, c.LEADS), id);
tc.verifyError(@() ecg_features_12lead([], 0.0, c.LEADS, 'delineation', delineation()), id);
tc.verifyError(@() features('wavedet', 'no'), id);
end

% ------------------------------------------------------------------------------------------------- beat features
function cl = classes()
% The classes of the ten synthetic beats: a ventricular couplet (beats 4, 5) and an atrial premature beat (beat 8).
cl = [repmat({'dominant'}, 1, 3), repmat({'ventricular_premature'}, 1, 2), repmat({'dominant'}, 1, 2), ...
    {'atrial_premature'}, repmat({'dominant'}, 1, 2)];
end

function d = beats_delineation(notch_uv)
% The synthetic delineation with the beats' points (the couplet without P waves), the dominant beats, a 10-s
% filtered ECG (the record length), and an R wave notched by notch_uv (uV) at its peak.
c = C();
if nargin < 1, notch_uv = 0.0; end
d = delineation();
if notch_uv
    x = beat();
    x([249, 253]) = x(251);                  % one peak becomes two, 4 samples apart ...
    x(251) = x(251) - notch_uv;              % ... with a dip of notch_uv between them
    d.avg_beat = repmat(x, numel(c.LEADS), 1);
end
cl = classes();
names = fieldnames(c.POINTS);
beats = cell(1, numel(cl));
for k = 1 : numel(cl)
    b = c.POINTS;
    for i = 1 : numel(names)
        if ~isempty(b.(names{i})), b.(names{i}) = b.(names{i}) + (k - 1) * c.RR; end
    end
    if strcmp(cl{k}, 'ventricular_premature')
        b.p_onset = []; b.p_peak = []; b.p_offset = [];
    end
    beats{k} = b;
end
d.named_points.beats = beats;
d.dominant = strcmp(cl, 'dominant');
d.ecg_filtered = zeros(numel(c.LEADS), numel(cl) * c.RR);
end

function test_beat_features_of_given_classes(tc)
c = C();
f = features(beats_delineation(), 'detections', struct('beats', struct('beat_class', {classes()})));
tc.verifyEqual([f.VPC_count, f.APC_count, f.JPC_count, f.VPC_per_10s_count], [2.0, 1.0, 0.0, 2.0]);
tc.verifyEqual([f.VPC_pairs_count, f.VPC_longest_run_count], [1.0, 2.0]);
tc.verifyEqual([f.VPC_run_rate_bpm, f.VPC_run_duration_s], [60.0, 1.0]);
% The underlying rhythm: 7 beats that are not premature over 9 s (6 intervals of 1500 ms).
tc.verifyEqual(f.non_premature_QRS_rate_bpm, 40.0);
% The first premature beat is the first VPC: no P wave, the QRS of the beat, not of the dominant cluster.
tc.verifyEqual(f.premature_beat, 1.0);
tc.verifyEqual(f.premature_beat_P, 'none');
tc.verifyEqual(f.premature_beat_QRS_dur_ms, 35 * c.MS);
tc.verifyEqual([f.premature_beat_QRS_bizarre, f.escape_beat], [1.0, 0.0]);
% Patterns: the PR of the beats with a P wave is constant; the couplet has no P wave before its QRS.
tc.verifyEqual([f.PR_beats_median_ms, f.PR_beats_range_ms, f.PR_constant], [105 * c.MS, 0.0, 1.0]);
tc.verifyEqual(f.P_before_each_QRS, 0.0);
tc.verifyEqual(f.ventricular_rhythm, 'regular');
tc.verifyEqual(f.QRS_complexes_present, 1.0);
% The VPC's R peak lies after the T peak of the beat before it: no R on T, which a 10-s record cannot exclude.
tc.verifyTrue(isnan(f.short_coupled_PVC_R_on_T));
% Without classes, the class features cannot be measured (the first premature or escape beat is NaN, not an
% index: every feature of that beat is not measured).
g = features(beats_delineation());
verifyAllNaN(tc, g, {'VPC_count', 'premature_beat', 'premature_beat_QRS_bizarre'});
tc.verifyEqual(g.PR_constant, 1.0);
for kind = {'premature', 'escape'}
    tc.verifyTrue(isnan(g.([kind{1} '_beat'])));
    tc.verifyEmpty(g.([kind{1} '_beat_P']));
    tc.verifyTrue(isnan(g.([kind{1} '_beat_QRS_dur_ms'])));
end
end

function test_qrs_notched_needs_its_limit(tc)
plain = beats_delineation();
notched = beats_delineation(200.0);
f = features(plain);
tc.verifyEqual(f.QRS_notched, 0.0);                            % no wave changes direction
f = features(notched);
tc.verifyTrue(isnan(f.QRS_notched));                           % it does, and no limit is given
f = features(notched, 'qrs_notch_min_dip_uv', 100.0);
tc.verifyEqual(f.QRS_notched, 1.0);
f = features(notched, 'qrs_notch_min_dip_uv', 300.0);
tc.verifyEqual(f.QRS_notched, 0.0);
end

function test_rhythm_tolerances_are_inputs(tc)
c = C();
% The R-R, P-P and PR tolerances, the longest pattern and the notch peaks are inputs; their defaults give the same
% features as before.
d = beats_delineation();
base = features(d);
same = features(d, 'rr_regular_tol_ms', 120.0, 'pp_regular_tol_ms', 160.0, 'pr_constant_tol_ms', 40.0, ...
    'pattern_max_period', 4, 'qrs_notch_min_peaks', 2);
tc.verifyEqual(same, base);
% R peaks 1000 ms apart, one interval 1100 ms: regular within 120 ms, irregular within 50 ms.
d = delineation();
d.r_peaks(7 : end) = d.r_peaks(7 : end) + 50;    % 50 samples = 100 ms at 500 Hz
f = features(d);
tc.verifyEqual(f.ventricular_rhythm, 'regular');
f = features(d, 'rr_regular_tol_ms', 50.0);
tc.verifyEqual(f.ventricular_rhythm, 'irregular');
% Long-short alternation of the P-P intervals (800, 1200 ms): a pattern of period 2, irregular when the longest
% pattern looked for is 1 beat.
p = cumsum([100, repmat([400, 600], 1, 5)]) + 1;
f = features('atrial_peaks', p);
tc.verifyEqual(f.atrial_rhythm, 'regularly_irregular');
f = features('atrial_peaks', p, 'pattern_max_period', 1);
tc.verifyEqual(f.atrial_rhythm, 'irregular');
f = features('atrial_peaks', p, 'pp_regular_tol_ms', 400.0);
tc.verifyEqual(f.atrial_rhythm, 'regular');
% PR of 160 ms in one beat and 210 ms in the others: constant within 60 ms, not within the 40 ms default.
d = beats_delineation();
d.named_points.beats{3}.p_onset = d.named_points.beats{3}.p_onset + 25;    % 25 samples = 50 ms at 500 Hz
f = features(d);
tc.verifyEqual(f.PR_constant, 0.0);
f = features(d, 'pr_constant_tol_ms', 60.0);
tc.verifyEqual(f.PR_constant, 1.0);
% The notched R wave has two peaks: notched with two, not with three.
notched = beats_delineation(200.0);
f = features(notched, 'qrs_notch_min_dip_uv', 100.0);
tc.verifyEqual(f.QRS_notched, 1.0);
f = features(notched, 'qrs_notch_min_dip_uv', 100.0, 'qrs_notch_min_peaks', 3);
tc.verifyEqual(f.QRS_notched, 0.0);
bad = {{'rr_regular_tol_ms', -1.0}, {'pp_regular_tol_ms', NaN}, {'pr_constant_tol_ms', []}, ...
    {'pattern_max_period', 0}, {'pattern_max_period', 2.5}, {'qrs_notch_min_peaks', 1}};
for i = 1 : numel(bad)
    tc.verifyError(@() features(bad{i}{:}), 'ecg_features_12lead:input');
end
tc.verifyEqual(c.FS, 500.0);
end

function test_serial_features_from_earlier_ecgs(tc)
c = C();
% STJ_uV and PTa_shift_uV are 0 in every lead of the synthetic beat, P_amp_uV 100 uV, P_lead_dur_ms 80 ms.
old = struct('STJ_uV_V2_', 60.0);
for i = 1 : numel(c.LEADS)
    ld = c.LEADS{i};
    old.(['PTa_shift_uV_' ld '_']) = 10.0;
    old.(['P_amp_uV_' ld '_']) = 100.0;
    old.(['P_lead_dur_ms_' ld '_']) = 40 * c.MS;
end
older = old;
older.STJ_uV_V2_ = -40.0;                        % every ECG needs the value for its range
f = features('priors', {older, old}, 'jpoint_dynamic_change_uv', 50.0, 'pta_transient_change_uv', 20.0, ...
    'p_configuration_amp_change_uv', 20.0, 'p_configuration_dur_change_ms', 10.0);
tc.verifyEqual(f.STJ_prior_uV_V2_, 60.0);
tc.verifyTrue(isnan(f.STJ_prior_uV_V3_));
tc.verifyEqual([f.Jpoint_dynamic_V2_, f.PTa_transient, f.P_configuration_change], [1.0, 0.0, 0.0]);
% Three-valued "any": one lead's change decides it, though the other leads have no earlier value.
f = features('priors', {struct('P_amp_uV_II_', 150.0)}, 'p_configuration_amp_change_uv', 20.0, ...
    'p_configuration_dur_change_ms', 10.0, 'pta_transient_change_uv', 20.0);
tc.verifyEqual(f.P_configuration_change, 1.0);
tc.verifyTrue(isnan(f.PTa_transient));
f = features('priors', {older, old}, 'prior_pick', 'earliest');
tc.verifyEqual(f.STJ_prior_uV_V2_, -40.0);
% The range over the ECGs is 100 uV in V2; without a limit, or without earlier ECGs, the flags are not measured.
f = features('priors', {older, old}, 'jpoint_dynamic_change_uv', 150.0);
tc.verifyEqual(f.Jpoint_dynamic_V2_, 0.0);
f = features('priors', {older, old});
tc.verifyTrue(isnan(f.Jpoint_dynamic_V2_));
f = features('jpoint_dynamic_change_uv', 50.0);
verifyAllNaN(tc, f, {'Jpoint_dynamic_V2_', 'STJ_prior_uV_V2_', 'PTa_transient'});
tc.verifyError(@() features('priors', {old}, 'prior_pick', 'median'), 'ecg_features_12lead:input');
end

function test_p_points_absent_in_fibrillation(tc)
c = C();
kw = {'atrial_peaks', (100 : 80 : 4999) + 1, 'atrial_activity', 'fibrillation', 'atrial_cycle_ms', 160.0};
f = features(kw{:});
tc.verifyEqual(f.P_amp_uV_I_, 0.0);
tc.verifyTrue(isnan(f.PR_interval_ms));
tc.verifyEqual(f.atrial_activity, 'fibrillation');
tc.verifyEqual(f.atrial_cycle_ms, 160.0);
tc.verifyTrue(isnan(f.P_QRS_ratio));
tc.verifyEmpty(f.atrial_rhythm);
tc.verifyEqual([f.P_terminal_force_uVms, f.P_terminal_neg_amp_uV, f.P_terminal_neg_dur_ms], [0.0, 0.0, 0.0]);
f = features('p_absent_in_af_flutter', false, kw{:});
tc.verifyEqual([f.P_amp_uV_I_, f.PR_interval_ms], [100.0, 105 * c.MS]);
end

function test_reduced_delineation_runs_no_detector(tc)
% The synthetic delineation lacks the fields the detectors read: only given detections are used.
f = features();
tc.verifyEmpty(f.rhythm);
verifyAllNaN(tc, f, {'sinus_origin', 'VPC_count'});
tc.verifyEqual(f.ventricular_rhythm, 'regular');
tc.verifyEqual(f.P_before_each_QRS, 1.0);
end

% ------------------------------------------------------------------------------------------------- ecg_0006
function [x, fs, leads] = ecg_0006(tc)
d = load(fullfile(tc.TestData.root, 'datasets', 'sample-data', 'ecg_0006.mat'), 'data');
x = double(d.data);                              % uV (1000 per mV)
fs = 500.0;
leads = C().LEADS;
end

function cal = synthetic_calibration()
% A feature calibration fitted with fusion_blue_fit on seeded synthetic errors (ms) of two methods (bias 2 and -3
% ms, SD 4 and 6 ms, 60 training units).
s = RandStream('mt19937ar', 'Seed', 7);
quantities = struct();
for q = {'PR_interval_ms', 'P_dur_ms', 'QRS_dur_ms', 'QT_interval_ms'}
    e = [2.0, -3.0] + [4.0, 6.0] .* randn(s, 60, 2);
    quantities.(q{1}) = fusion_blue_fit(e, {'ours', 'wavedet'}, quantity=q{1}, units='ms', reference='12sl');
end
methods = struct('ours', struct('fiducial_source', 'per_beat_median'), ...
    'wavedet', struct('fiducial_source', 'wavedet'));
cal = struct('schema_version', 1, 'reference', '12sl', 'methods', methods, 'quantities', quantities);
end

function test_fused_features_and_detectors(tc)
tc.assumeTrue(wavedet_available(), 'wavedet (third_party/wavedet, the default fusion) is not on the path');
[x, fs, leads] = ecg_0006(tc);
w = warning('off', 'all');
tc.addTeardown(@() warning(w));
[f, info] = ecg_features_12lead(x, fs, leads, 'fuse_features', true, 'feature_calibration', synthetic_calibration());
% The default features read the fused points.
g = info.delineation.global_points;
tc.verifyEqual(info.fusion.unfused.QRS_dur_ms, (g.QRSoff - g.QRSon) * 1000.0 / fs);
tc.verifyEqual(info.fusion.unfused.QT_interval_ms, (g.Toff - g.QRSon) * 1000.0 / fs);
% The fused intervals: weights summing to 1, the fusion_blue of the methods' intervals.
fu = info.fusion;
tc.verifyEqual(fu.reference, '12sl');
tc.verifyEmpty(fieldnames(fu.failed));
fused = {'PR_interval_ms', 'P_dur_ms', 'QRS_dur_ms', 'QT_interval_ms'};
cal = synthetic_calibration();
for i = 1 : numel(fused)
    q = fused{i};
    wq = cellfun(@(n) fu.weights.(q).(n), fieldnames(fu.weights.(q)));
    tc.verifyEqual(sum(wq), 1.0, 'AbsTol', 1e-9);
    tc.verifyGreaterThanOrEqual(min(wq), 0.0);
    row = [fu.values.ours.(q), fu.values.wavedet.(q)];
    tc.verifyEqual(f.(q), fusion_blue(row, fusion_blue_load(cal.quantities.(q)), gate=40.0));
end
tc.verifyEqual(f.QTc_bazett_ms, qt_correction(f.QT_interval_ms, f.RR_mean_ms, method='bazett'));
% The detectors were run: their features, the same from the delineation and the detections given.
tc.verifyEqual(sort(fieldnames(info.detections))', sort({'pacing', 'quality', 'atrial', 'beats', 'rhythm', ...
    'p_morphology', 'qrs_morphology', 'st_t_morphology'}));
tc.verifyEqual({f.rhythm, f.P_waves, f.J_wave_kind_V2_}, {'sinus', 'normal', 'none'});
tc.verifyEqual([f.sinus_origin, f.P_before_each_QRS, f.VPC_count], [1.0, 1.0, 0.0]);
d = info.delineation;
keep = setdiff(fieldnames(f), [fused, {'QTc_bazett_ms', 'QTc_fridericia_ms', 'QTc_framingham_ms', 'QTc_hodges_ms'}]);
keep = keep(~startsWith(keep, 'QTc'));
h = ecg_features_12lead([], fs, leads, 'delineation', d, 'detections', info.detections, 'run_detectors', false);
for i = 1 : numel(keep)
    tc.verifyEqual(h.(keep{i}), f.(keep{i}), keep{i});
end
% Not given and not run: the detector features are not measured; the others are unchanged.
h = ecg_features_12lead([], fs, leads, 'delineation', d, 'run_detectors', false);
tc.verifyEmpty(h.rhythm);
tc.verifyEmpty(h.J_wave_kind_V2_);
tc.verifyTrue(isnan(h.VPC_count));
tc.verifyEqual(h.R_amp_uV_V2_, f.R_amp_uV_V2_);
tc.verifyError(@() ecg_features_12lead([], fs, leads, 'delineation', d, 'detections', struct('holter', struct())), ...
    'ecg_features_12lead:input');
end

function test_features_without_wavedet(tc)
% wavedet='exclude' leaves the wavedet-based methods out of the delineation and of the feature fusion, with a
% warning; their weights are 0.
[x, fs, leads] = ecg_0006(tc);
w = warning('off', 'all');
tc.addTeardown(@() warning(w));
warning('on', 'OSET:wavedetExcluded');
lastwarn('');
[f, info] = ecg_features_12lead(x, fs, leads, 'fuse_features', true, 'wavedet', 'exclude');
[~, id] = lastwarn();
tc.verifyEqual(id, 'OSET:wavedetExcluded');
fu = info.fusion;
tc.verifyEqual(fu.excluded, {'wavedet'});
tc.verifyEmpty(fieldnames(fu.failed));
for q = {'PR_interval_ms', 'P_dur_ms', 'QRS_dur_ms', 'QT_interval_ms'}
    tc.verifyTrue(isfinite(f.(q{1})));
    tc.verifyEqual(fu.weights.(q{1}).wavedet, 0.0);
    wq = cellfun(@(n) fu.weights.(q{1}).(n), fieldnames(fu.weights.(q{1})));
    tc.verifyEqual(sum(wq), 1.0, 'AbsTol', 1e-9);
end
end

function test_custom_feature_calibration_is_checked(tc)
[x, fs, leads] = ecg_0006(tc);
w = warning('off', 'all');
tc.addTeardown(@() warning(w));
cal = synthetic_calibration();
id = 'ecg_features_12lead:calibration';
bad = cal;
bad.quantities = rmfield(bad.quantities, 'QT_interval_ms');
run = @(c) ecg_features_12lead(x, fs, leads, 'fuse_features', true, 'feature_calibration', c, 'wavedet', 'exclude');
tc.verifyError(@() run(bad), id);
bad = cal;
bad.methods = rmfield(bad.methods, 'wavedet');
tc.verifyError(@() run(bad), id);
bad = cal;
bad.methods.wavedet.unknown = 1;
tc.verifyError(@() run(bad), id);
end
