function tests = test_ecg_detections_12lead_morphology
% The 12-lead morphology detectors (ecg_morphology_p_12lead, ecg_morphology_qrs_12lead, ecg_morphology_st_t_12lead)
% on the delineation of synthetic 12-lead records (ecg_delineate_12lead): normal at 257.3 Hz and 500 Hz, absent P
% waves at 1000 Hz, missing V leads at 1000 Hz, an edited delineation (NaN samples, absent and missing points, a U
% wave), a failed delineation; options and errors. The expected values are the Python reference's
% (oset.ecg.morphology, run on the Python delineation of the same records; floats within 1e-10 of their magnitude).
% Skipped when wavedet (third_party/wavedet, used by the default fusion) is not on the path.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.assumeTrue(wavedet_available(), 'wavedet (third_party/wavedet, the default fusion) is not on the path');
L = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
tc.TestData.L = L;
w = warning('off', 'ecg_delineate_12lead:calibration_fs');
c = onCleanup(@() warning(w));
recs = {'normal_257p3', 257.3, 'normal', 1 : 12; 'normal_500', 500, 'normal', 1 : 12; ...
    'no_p_1000', 1000, 'no_p', 1 : 12; 'missing_v_1000', 1000, 'normal', 1 : 8; 'normal_1000', 1000, 'normal', 1 : 12; ...
    'no_v5_1000', 1000, 'normal', [1 : 10, 12]};
for k = 1 : size(recs, 1)
    x = synth12(recs{k, 2}, recs{k, 3});
    sel = recs{k, 4};
    tc.TestData.(recs{k, 1}) = struct('fs', recs{k, 2}, 'd', ecg_delineate_12lead(x(sel, :), recs{k, 2}, L(sel)));
end
end

function verifyClose(tc, a, e)
% floats within 1e-10 of the largest magnitude of the expected values (NaN where NaN)
tc.verifySize(a, size(e));
scale = max([reshape(abs(e(isfinite(e))), 1, []), 0]);
tc.verifyTrue(all(abs(a - e) <= 1e-10 * scale | (isnan(a) & isnan(e)), 'all'), ...
    sprintf('max difference %g (scale %g)', max(abs(a - e), [], 'all'), scale));
end

function verifyLeads(tc, a, e)
% a per-lead cell array against a logical row (every lead has a flag) or a cell array
if islogical(e), e = num2cell(e); end
tc.verifyEqual(a, e);
end

function test_p_normal_and_key_set(tc)
r = tc.TestData.normal_257p3;
p = ecg_morphology_p_12lead(r.d, r.fs);
tc.verifyEqual(fieldnames(p)', {'leads', 'p_notch', 'P_notch', 'P_notch_interval_ms', 'P_terminal_axis_deg', ...
    'P_low_amplitude'});
tc.verifyEqual(p.leads, tc.TestData.L);
verifyLeads(tc, p.p_notch, false(1, 12));
verifyLeads(tc, p.P_notch, false(1, 12));
tc.verifyEqual(p.P_notch_interval_ms, 0);
verifyClose(tc, p.P_terminal_axis_deg, 41.90503362433247);
tc.verifyEqual(p.P_low_amplitude, false);
% the terminal 25 ms, the paper's lead I for the amplitude, the notch interval over II and V1 (500 Hz)
r = tc.TestData.normal_500;
q = ecg_morphology_p_12lead(r.d, r.fs, terminal_ms=25, p_low_leads={'I'}, notch_interval_leads={'II', 'V1'});
verifyClose(tc, q.P_terminal_axis_deg, 41.67136113133834);
tc.verifyEqual(q.P_low_amplitude, false);
tc.verifyEqual(q.P_notch_interval_ms, 0);
% no p_low_uv with P waves present: not decided
q = ecg_morphology_p_12lead(r.d, r.fs, p_low_uv=[]);
tc.verifyEmpty(q.P_low_amplitude);
end

function test_p_absent(tc)
% no P wave in any lead: undetected P waves (also without p_low_uv), no terminal axis, no notch
r = tc.TestData.no_p_1000;
p = ecg_morphology_p_12lead(r.d, r.fs);
verifyLeads(tc, p.p_notch, false(1, 12));
verifyLeads(tc, p.P_notch, false(1, 12));
tc.verifyEqual(p.P_notch_interval_ms, 0);
tc.verifyTrue(isnan(p.P_terminal_axis_deg));
tc.verifyEqual(p.P_low_amplitude, true);
tc.verifyEqual(ecg_morphology_p_12lead(r.d, r.fs, p_low_uv=[]).P_low_amplitude, true);
end

function test_qrs_normal(tc)
r = tc.TestData.normal_257p3;
q = ecg_morphology_qrs_12lead(r.d, r.fs);
keys = {'leads', 'delta_wave', 'broad_r', 'broad_S', 'monophasic_R', 'prominent_R', 'qrs_m_or_w_shape', ...
    'qrs_notched', 'QRS_notch_after_R_peak', 'R_notch', 'R_notched_or_slurred', 'R_broad_notched_slurred', ...
    'end_qrs_notch_or_slur', 'epsilon_wave', 'qrs_notch', 'J_wave_kind', 'delta_wave_amp_uV', ...
    'delta_wave_polarity', 'delta_wave_confidence_pct', 'r_notch_count', 'Jp_amp_uV', 'end_qrs_notch_amp_uV', ...
    'delta_wave_frontal_axis_deg', 'delta_wave_beats_count', 'QRS_equiphasic', 'qrs_transition', ...
    'tall_biphasic_RS_several_leads', 'QRS_bizarre', 'QRS_terminal_axis_deg', 'waves'};
tc.verifyEqual(fieldnames(q)', keys);
F = false(1, 12);
for k = {'delta_wave', 'broad_r', 'qrs_notched', 'QRS_notch_after_R_peak', 'R_notch', 'R_notched_or_slurred', ...
        'R_broad_notched_slurred'}
    verifyLeads(tc, q.(k{1}), F);
end
verifyLeads(tc, q.broad_S, logical([0 0 0 1 0 0 1 1 0 0 0 0]));
verifyLeads(tc, q.monophasic_R, logical([1 1 1 0 1 1 0 0 0 0 0 1]));
verifyLeads(tc, q.prominent_R, logical([1 1 1 0 1 1 0 0 1 1 1 1]));
verifyLeads(tc, q.qrs_m_or_w_shape, logical([1 1 0 0 0 1 0 0 1 1 1 0]));
verifyLeads(tc, q.end_qrs_notch_or_slur, {false, false, false, false, false, false, [], false, false, false, ...
    false, false});
verifyLeads(tc, q.epsilon_wave, {[], [], [], [], [], [], false, false, false, [], [], []});
tc.verifyEqual(q.qrs_notch, repmat({'none'}, 1, 12));
tc.verifyEqual(q.J_wave_kind, {'none', 'none', 'none', 'none', 'none', 'none', [], 'none', 'none', 'none', ...
    'none', 'none'});
tc.verifyEqual(q.delta_wave_amp_uV, [NaN, 0, NaN(1, 10)]);
tc.verifyEqual(q.delta_wave_polarity, [NaN, 0, 0, NaN, NaN, 0, NaN(1, 6)]);
tc.verifyEqual(q.delta_wave_confidence_pct, zeros(1, 12));
tc.verifyEqual(q.r_notch_count, zeros(1, 12));
tc.verifyEqual(q.Jp_amp_uV, [zeros(1, 6), NaN, zeros(1, 5)]);
tc.verifyEqual(q.end_qrs_notch_amp_uV, [zeros(1, 6), NaN, zeros(1, 5)]);
verifyClose(tc, q.delta_wave_frontal_axis_deg, 45.671380167033554);
tc.verifyEqual(q.delta_wave_beats_count, 0);
tc.verifyEqual(q.QRS_equiphasic, false);
tc.verifyEqual(q.qrs_transition, 'V2-V3');
tc.verifyEqual(q.tall_biphasic_RS_several_leads, false);
tc.verifyEqual(q.QRS_bizarre, false);
verifyClose(tc, q.QRS_terminal_axis_deg, 42.63884077005549);
% the QRS waves of every lead, with their notches and slurs (V1: a QS complex)
tc.verifySize(q.waves, [1, 12]);
tc.verifyEqual({q.waves{7}.waves.name}, {'QS'});
tc.verifyTrue(all(isfield(q.waves{7}.waves, {'start', 'end', 'peak', 'amp_uV', 'dur_ms', 'shape'})));
tc.verifyTrue(all(isfield(q.waves{7}.waves(1).shape, {'peak', 'notches', 'slurs', 'plateau'})));
end

function test_qrs_options_and_errors(tc)
r = tc.TestData.normal_500;
% no Katz-Wachtel voltage, no Brugada reading: not supplied
q = ecg_morphology_qrs_12lead(r.d, r.fs, qrs_window='lead', delta_onset='lead', tall_rs_uv=[], ...
    bizarre_reading=[], plateau_is_slur=false, broad_r_ms=20, equiphasic_tol=0.6, tall_rs_min_leads=1);
tc.verifyEmpty(q.tall_biphasic_RS_several_leads);
tc.verifyEmpty(q.QRS_bizarre);
tc.verifyEqual(q.qrs_transition, 'V2-V3');
verifyClose(tc, q.delta_wave_frontal_axis_deg, 41.5846108287536);
verifyClose(tc, q.QRS_terminal_axis_deg, 42.75492678122277);
tc.verifyError(@() ecg_morphology_qrs_12lead(r.d, r.fs, delta_onset='first'), 'ecg_morphology_qrs_12lead:delta_onset');
tc.verifyError(@() ecg_morphology_qrs_12lead(r.d, r.fs, qrs_window='own'), 'detections_12lead_qrs_leads:qrs_window');
tc.verifyError(@() ecg_morphology_st_t_12lead(r.d, r.fs, qrs_window='own'), 'detections_12lead_qrs_leads:qrs_window');
tc.verifyError(@() ecg_morphology_qrs_12lead(r.d, r.fs, bizarre_reading='other'), ...
    'ecg_morphology_qrs_12lead:bizarre_reading');
end

function test_st_t_normal(tc)
r = tc.TestData.normal_257p3;
s = ecg_morphology_st_t_12lead(r.d, r.fs);
tc.verifyEqual(fieldnames(s)', {'leads', 'st_shape', 'ST_shape', 'ST_after_J_shape', 'ST_convex', ...
    'ST_morphology', 'flat_t', 'symmetric_t', 'T_symmetrical', 'T_biphasic', 't_notch', 'T_notched', ...
    'T_upward_inflected', 'tall_T', 'T_prominent', 'TU_fusion', 'U_prominent', 'secondary_STT_changes'});
tc.verifyEqual(s.st_shape, [repmat({'straight'}, 1, 9), {'concave_up', 'concave_up', 'straight'}]);
tc.verifyEqual(s.ST_shape, [repmat({'horizontal'}, 1, 7), repmat({'upsloping'}, 1, 3), {'horizontal', 'horizontal'}]);
tc.verifyEqual(s.ST_after_J_shape, repmat({'horizontal'}, 1, 12));
verifyLeads(tc, s.ST_convex, false(1, 12));
tc.verifyEqual(s.ST_morphology, {[], [], [], [], [], [], 'other', 'other', 'other', [], [], []});
verifyLeads(tc, s.flat_t, logical([0 0 1 0 0 0 1 0 0 0 0 0]));
verifyLeads(tc, s.symmetric_t, true(1, 12));
verifyLeads(tc, s.T_symmetrical, true(1, 12));
for k = {'T_biphasic', 't_notch', 'T_notched', 'tall_T', 'T_prominent'}
    verifyLeads(tc, s.(k{1}), false(1, 12));
end
verifyLeads(tc, s.T_upward_inflected, logical([1 1 0 0 1 1 0 1 1 1 1 1]));
tc.verifyEqual([s.TU_fusion, s.U_prominent, s.secondary_STT_changes], [false, false, false]);
% the alternative limits (500 Hz): secondary ST-T changes in at least one qualifying lead, no tall-T limit
r = tc.TestData.normal_500;
s = ecg_morphology_st_t_12lead(r.d, r.fs, qrs_window='lead', tall_t_uv=[], prominent_t_uv=200, ...
    secondary_qrs_min_uv=100, secondary_min_leads=1, secondary_min_frac=0.1);
tc.verifyEqual(s.tall_T, cell(1, 12));
tc.verifyEqual(s.secondary_STT_changes, true);
end

function test_missing_v_leads(tc)
% I-aVF, V1, V2 (V3-V6 missing): no precordial transition, no Brugada reading, epsilon only in V1 and V2
r = tc.TestData.missing_v_1000;
L8 = tc.TestData.L(1 : 8);
p = ecg_morphology_p_12lead(r.d, r.fs);
tc.verifyEqual(p.leads, L8);
verifyClose(tc, p.P_terminal_axis_deg, 42.24408874532453);
tc.verifyEqual(p.P_low_amplitude, false);
q = ecg_morphology_qrs_12lead(r.d, r.fs);
tc.verifyEmpty(q.qrs_transition);
tc.verifyEmpty(q.QRS_bizarre);
tc.verifyEqual(q.QRS_equiphasic, false);
tc.verifyEqual(q.tall_biphasic_RS_several_leads, false);
verifyLeads(tc, q.epsilon_wave, {[], [], [], [], [], [], false, false});
tc.verifyEqual(q.qrs_notch, {'none', 'none', 'none', 'none', 'none', 'none', '-', 'none'});
verifyClose(tc, q.QRS_terminal_axis_deg, 41.39293816785958);
verifyClose(tc, q.delta_wave_frontal_axis_deg, 45.817416602949585);
s = ecg_morphology_st_t_12lead(r.d, r.fs);
tc.verifyEqual(s.ST_morphology, {[], [], [], [], [], [], 'other', 'other'});
verifyLeads(tc, s.T_upward_inflected, logical([1 1 0 0 1 1 0 1]));
end

function test_edited_delineation(tc)
% aVR's average beat with a NaN sample (not judged), a NaN sample in one beat of aVF (that beat not counted),
% I with an inconsistent P, V4 without P wave, aVL without QRS onset, V1 without T onset, V2 without T peak
% (height at the global T peak), V3 with its T wave absent, a U peak in II 120 ms after its T peak
r = tc.TestData.normal_1000;
d = r.d;
d.avg_beat(4, 11) = NaN;
d.ecg_filtered(6, 1201) = NaN;
lp = d.named_points.leads;
if isstruct(lp), lp = num2cell(lp); end
lp{8} = rmfield(lp{8}, 't_peak');
lp{9}.t_peak = [];
lp{1}.p_onset = [];
lp{2}.u_peak = lp{2}.t_peak + round(0.12 * r.fs);
lp{5} = rmfield(lp{5}, 'qrs_onset');
lp{10}.p_onset = []; lp{10}.p_offset = [];
lp{7} = rmfield(lp{7}, 't_onset');
d.named_points.leads = lp;
p = ecg_morphology_p_12lead(d, r.fs);
verifyLeads(tc, p.p_notch, {[], false, false, [], false, false, false, false, false, false, false, false});
tc.verifyEqual(p.P_low_amplitude, false);
verifyClose(tc, p.P_terminal_axis_deg, 42.21444443927787);
q = ecg_morphology_qrs_12lead(d, r.fs);
verifyLeads(tc, q.broad_S, {false, false, false, [], [], false, true, true, false, false, false, false});
tc.verifyEqual(q.qrs_notch, {'none', 'none', 'none', [], [], 'none', '-', 'none', 'none', 'none', 'none', 'none'});
tc.verifyEqual(q.r_notch_count, [0, 0, 0, NaN, NaN, zeros(1, 7)]);
tc.verifyEqual(q.Jp_amp_uV, [0, 0, 0, NaN, NaN, 0, NaN, zeros(1, 5)]);
tc.verifyEqual(q.delta_wave_confidence_pct, zeros(1, 12));
tc.verifyEmpty(q.QRS_equiphasic);
tc.verifyEqual(q.qrs_transition, 'V2-V3');
tc.verifyEqual(q.QRS_bizarre, false);
tc.verifyEmpty(q.waves{4});
tc.verifyEmpty(q.waves{5});
s = ecg_morphology_st_t_12lead(d, r.fs);
verifyLeads(tc, s.flat_t, {false, false, true, [], [], false, true, [], true, false, false, false});
verifyLeads(tc, s.symmetric_t, {true, true, true, [], [], true, true, [], [], true, true, true});
verifyLeads(tc, s.T_upward_inflected, {true, true, false, [], [], true, false, [], false, true, true, true});
verifyLeads(tc, s.tall_T, {false, false, false, [], [], false, false, false, false, false, false, false});
tc.verifyEqual(s.ST_morphology, {[], [], [], [], [], [], 'other', [], [], [], [], []});
tc.verifyEqual(s.ST_shape, {'horizontal', 'horizontal', 'horizontal', [], [], 'horizontal', 'horizontal', ...
    'upsloping', 'horizontal', 'horizontal', 'horizontal', 'horizontal'});
tc.verifyEqual([s.TU_fusion, s.U_prominent, s.secondary_STT_changes], [true, false, false]);
end

function test_failed_delineation(tc)
% a failed delineation (no R peak): nothing examined, every name missing
r = tc.TestData.normal_500;
d = r.d;
d.r_peaks = zeros(1, 0); d.beat_labels = zeros(1, 0); d.dominant = false(1, 0); d.beat_lags = zeros(1, 0);
d.cluster_corr = zeros(1, 0); d.named_points = struct(); d.avg_beat = zeros(12, 0);
d.info = struct('failure', 'no R peak found', 'p_sync', NaN);
E = cell(1, 12);
p = ecg_morphology_p_12lead(d, r.fs);
tc.verifyEqual(p.p_notch, E);
tc.verifyTrue(isnan(p.P_notch_interval_ms) && isnan(p.P_terminal_axis_deg));
tc.verifyEmpty(p.P_low_amplitude);
q = ecg_morphology_qrs_12lead(d, r.fs);
tc.verifyEqual(q.broad_r, E);
tc.verifyEqual(q.waves, E);
tc.verifyEqual(q.Jp_amp_uV, NaN(1, 12));
tc.verifyTrue(isnan(q.delta_wave_beats_count) && isnan(q.QRS_terminal_axis_deg));
tc.verifyEmpty(q.qrs_transition); tc.verifyEmpty(q.QRS_bizarre); tc.verifyEmpty(q.QRS_equiphasic);
s = ecg_morphology_st_t_12lead(d, r.fs);
tc.verifyEqual(s.flat_t, E);
tc.verifyEmpty(s.TU_fusion); tc.verifyEmpty(s.U_prominent); tc.verifyEmpty(s.secondary_STT_changes);
end

function x = synth12(fs, variant)
% Synthetic 12-lead ECG (uV, 10 s, a beat every 0.8 s from 0.5 s): Gaussian P, Q, R, S, T waves per beat and
% low-level sinusoids; variant 'no_p' without P waves. The generator of the Python reference values above (same
% formulas)
GAIN = [1.0, 1.0, 0.2, 1.0; 1.2, 1.3, 0.3, 1.1; 0.3, 0.4, 0.2, 0.2; -1.0, -1.1, -0.1, -0.9; ...
    0.5, 0.4, 0.1, 0.4; 0.8, 0.9, 0.3, 0.7; 0.6, -0.5, 1.5, -0.3; 0.7, 0.3, 2.0, 0.8; ...
    0.8, 0.8, 1.5, 1.0; 0.9, 1.4, 0.8, 1.2; 0.9, 1.5, 0.4, 1.1; 0.8, 1.3, 0.2, 0.9];
dur_s = 10; rr_s = 0.8; first_s = 0.5;
n = floor(dur_s * fs + 1e-9);
t = (0 : n - 1) / fs;
x = zeros(12, n);
stop = dur_s - 0.5;
beats = first_s + (0 : ceil((stop - first_s) / rr_s) - 1) * rr_s;   % numpy arange
pg = double(~strcmp(variant, 'no_p'));
for tb = beats
    p = pg * 150 * exp(-0.5 * ((t - tb + 0.16) / 0.02) .^ 2);
    q = -100 * exp(-0.5 * ((t - tb + 0.02) / 0.007) .^ 2);
    r = 1200 * exp(-0.5 * ((t - tb) / 0.010) .^ 2);
    s = -300 * exp(-0.5 * ((t - tb - 0.022) / 0.009) .^ 2);
    tw = 300 * exp(-0.5 * ((t - tb - 0.26) / 0.05) .^ 2);
    x = x + (GAIN(:, 1) * p + GAIN(:, 2) * (q + r) + GAIN(:, 3) * s + GAIN(:, 4) * tw);
end
x = x + (3.0 * sin(2 * pi * 7.31 * t + (0 : 11).') + 2.0 * sin(2 * pi * 31.7 * t));
end

function test_transition_leads_by_position(tc)
% 162: precordial_transition reads its inputs as V1, V2, ... by position: with V5 missing it gets V1-V4 (the
% leading run), never V6 in the place of V5
r = tc.TestData.no_v5_1000;
q = ecg_morphology_qrs_12lead(r.d, r.fs);
tc.verifyNotEmpty(q.qrs_transition);
tc.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture( ...
    fullfile(fileparts(which('ecg_morphology_qrs_12lead')), 'private')));
L11 = tc.TestData.L([1 : 10, 12]);
rs = zeros(4, 2);
for k = 1 : 4
    [rs(k, 1), rs(k, 2)] = morph12_qrs_r_s(q.waves{strcmp(L11, sprintf('V%d', k))}.waves);
end
tc.verifyEqual(q.qrs_transition, precordial_transition(rs(:, 1).', rs(:, 2).', struct('equiphasic_tol', 0.1)));
end

function test_st_t_global_t_peak_at_window_end(tc)
% 163: a global T peak in the last half sample of the average beat rounds to one past its end: it is not used for
% the height of a lead without its own T peak (it raised an index error); 0.6 samples before the end it is the
% last sample, and used
GLOBAL_T_PEAK_BEFORE_END = 0.3;     % samples: rounds past the end
GLOBAL_T_PEAK_INSIDE = 0.6;         % samples: rounds to the last sample
r = tc.TestData.normal_1000;
n = size(r.d.avg_beat, 2);
tc.verifyEqual(round(n - GLOBAL_T_PEAK_BEFORE_END), n);       % 0-based: rounds to n, past the end
tc.verifyEqual(round(n - GLOBAL_T_PEAK_INSIDE), n - 1);       % 0-based: the last sample
edge = st_t_global_t_peak(r, n - GLOBAL_T_PEAK_BEFORE_END + 1);   % 1-based
inside = st_t_global_t_peak(r, n - GLOBAL_T_PEAK_INSIDE + 1);
measured = find(~cellfun(@isempty, inside.tall_T));
tc.verifyNotEmpty(measured);
tc.verifyTrue(all(cellfun(@isempty, edge.tall_T(measured))));
end

function s = st_t_global_t_peak(r, t_peak)
% the delineation with the global T peak at t_peak (1-based) and no lead's own T peak (not delineated)
d = r.d;
named = d.named_points;
for key = {'own', 'global_points'}
    if isfield(named, key{1}) && isstruct(named.(key{1})) && ~isempty(fieldnames(named.(key{1})))
        named.(key{1}).t_peak = t_peak;
    end
end
lp = named.leads;
if isstruct(lp), lp = num2cell(lp); end
for k = 1 : numel(lp)
    if isfield(lp{k}, 't_peak')
        lp{k} = rmfield(lp{k}, 't_peak');
    end
end
named.leads = lp;
d.named_points = named;
s = ecg_morphology_st_t_12lead(d, r.fs, tall_t_uv=0.0);
end

function test_beat_delta_pad_ms(tc)
% ecg-diagnosis RQ-949: beat_delta_pad_ms (the former constant BEAT_DELTA_PAD_MS), the margin around a beat's own
% QRS for its delta test. A NaN sample 30 ms before every QRS onset of lead I lies inside the default 50 ms margin,
% so no beat is counted (delta_wave_beats_count NaN); a 10 ms margin leaves it out and every beat is counted
NAN_BEFORE_MS = 30.0;         % ms before each QRS onset
r = tc.TestData.normal_500;
q = ecg_morphology_qrs_12lead(r.d, r.fs);
tc.verifyEqual(ecg_morphology_qrs_12lead(r.d, r.fs, beat_delta_pad_ms=50), q);
d = r.d;
on = d.beat_points.QRSon;
on = on(isfinite(on));
d.ecg_filtered(1, round(on - NAN_BEFORE_MS * r.fs / 1000)) = NaN;
q = ecg_morphology_qrs_12lead(d, r.fs);
tc.verifyTrue(isnan(q.delta_wave_beats_count));
q = ecg_morphology_qrs_12lead(d, r.fs, beat_delta_pad_ms=10);
tc.verifyEqual(q.delta_wave_beats_count, 0);
tc.verifyError(@() ecg_morphology_qrs_12lead(r.d, r.fs, beat_delta_pad_ms=[10, 20]), ...
    'MATLAB:validation:IncompatibleSize');
end
