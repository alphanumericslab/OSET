function tests = test_v510_ecg_morphology_beats
% Regression tests of the v5.1.0 fixes in tools/ecg/morphology, tools/ecg/beats and the shared helpers of the
% 12-lead detectors: a lead with a P or T wave too short to measure (ecg_morphology_p_12lead,
% ecg_morphology_st_t_12lead); a samples x leads recording (detections_12lead_raw_rows); best_beat with equally
% close beats and infinite samples (avg_beat_multilead, avg_beat_trimmed_multilead); broad_S without an R wave and
% the isoelectric delta polarity (ecg_morphology_qrs_12lead); levels on a threshold (the moving average and the
% sign split of the morphology functions, through qrs_wave_segments); the 5.0.0 qRS convention of rs_interval, kept as
% its rs_definition 'any_r_then_s' (the default is tested in test_v510_rs_interval.m), and the
% coved_min_elev_uV option of st_segment_shape (its default is decided in test_v510_ecg_decisions.m). Mirrors
% python/tests/unit/test_v510_ecg_morphology_beats.py (samples 1-based here).
tests = functiontests(localfunctions);
end

function y = g(n, amp, mu, sd)
% Gaussian wave (amp uV) centered on the 0-based sample mu, sd samples wide
y = amp * exp(-0.5 * (((0 : n - 1) - mu) / sd) .^ 2);
end

function d = delineation(leads, avg, points)
% A delineation built by hand: average beats (leads x samples, uV) and the points of each lead (1-based)
nl = numel(leads);
d = struct('leads', {leads}, 'ecg_filtered', zeros(nl, 2000), 'r_peaks', [501 1001 1501], ...
    'dominant', true(1, 3), 'avg_beat', avg, 'beat_labels', ones(1, 3), 'beat_lags', zeros(1, 3), ...
    'cluster_corr', ones(1, 3), 'info', struct('p_sync', NaN), ...
    'named_points', struct('beats', {{struct(), struct(), struct()}}, 'leads', {points}, ...
    'global_points', struct(), 'own', struct()));
end

function p = good()
p = struct('p_onset', 81, 'p_offset', 121, 'qrs_onset', 156, 'qrs_offset', 186, ...
    't_onset', 261, 't_peak', 301, 't_offset', 341);
end

function b = pqrst()
n = 400;
b = g(n, 100, 100, 8) + g(n, 1000, 170, 5) + g(n, 300, 300, 20);
end

% ---- ecg_morphology_p_12lead, ecg_morphology_st_t_12lead (06-01)

function test_short_p_wave_in_one_lead_leaves_the_other_leads_measured(tc)
b = pqrst(); leads = {'I', 'II', 'aVF'};
ref = ecg_morphology_p_12lead(delineation(leads, [b; b; b], {good(), good(), good()}), 500);
tc.verifyEqual(ref.p_notch, {false, false, false});
short = good(); short.p_onset = 101; short.p_offset = 104; % a P wave of 3 samples (p_min_samples is 4)
out = ecg_morphology_p_12lead(delineation(leads, [b; b; b], {good(), short, good()}), 500);
tc.verifyEqual(out.p_notch, {false, [], false});
tc.verifyEqual(out.P_notch, {false, [], false});
tc.verifyEqual(out.P_notch_interval_ms, ref.P_notch_interval_ms);
tc.verifyEqual(out.P_terminal_axis_deg, ref.P_terminal_axis_deg);
tc.verifyEqual(out.P_low_amplitude, ref.P_low_amplitude);
end

function test_short_t_wave_in_one_lead_leaves_the_other_leads_measured(tc)
b = pqrst(); leads = {'I', 'II', 'aVF'};
ref = ecg_morphology_st_t_12lead(delineation(leads, [b; b; b], {good(), good(), good()}), 500);
short = good(); short.t_onset = 299; short.t_offset = 302; % a T window of 3 samples (t_min_samples is 4)
out = ecg_morphology_st_t_12lead(delineation(leads, [b; b; b], {good(), short, good()}), 500);
names = {'flat_t', 'T_biphasic', 't_notch', 'T_notched', 'T_upward_inflected', 'tall_T', 'T_prominent'};
for k = 1 : numel(names)
    a = out.(names{k}); e = ref.(names{k});
    tc.verifyNotEmpty(e{2}, names{k});
    tc.verifyEmpty(a{2}, names{k});
    tc.verifyEqual(a([1 3]), e([1 3]), names{k});
end
end

function test_window_error_is_read_as_not_measured(tc)
b = pqrst();
tc.verifyError(@() p_wave_notches(b, 500, 101, 104), 'p_wave_notches:window');
tc.verifyError(@() t_wave_morphology(b, 500, 299, 301, 302), 't_wave_morphology:window');
tc.verifyError(@() qrs_wave_segments(b, 500, 171, 171), 'qrs_wave_segments:window');
tc.verifyEmpty(detections_12lead_morph(@p_wave_notches, b, 500, 101, 104));
tc.verifyEmpty(detections_12lead_morph(@t_wave_morphology, b, 500, 299, 301, 302));
tc.verifyEmpty(detections_12lead_morph(@qrs_wave_segments, b, 500, 171, 171));
tc.verifyNotEmpty(detections_12lead_morph(@p_wave_notches, b, 500, 81, 121));
x = b; x(6) = NaN;
tc.verifyEmpty(detections_12lead_morph(@p_wave_notches, x, 500, 81, 121)); % a NaN beat, as before
tc.verifyError(@() detections_12lead_morph(@st_segment_shape, b, 500, []), 'st_segment_shape:j'); % others raised
end

% ---- detections_12lead_raw_rows (06-02; unchanged in MATLAB, the rule now shared with Python)

function test_raw_rows_accepts_samples_by_leads(tc)
k = 0 : 599;
x = zeros(12, 600);
for i = 0 : 11, x(i + 1, :) = sin(k / (5 + i)); end
names = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
tc.verifyEqual(detections_12lead_raw_rows(x.', names), x);
tc.verifyEqual(detections_12lead_raw_rows(x.', names, names), x);
tc.verifyEqual(detections_12lead_raw_rows(x, names, names), x);
tc.verifyEqual(detections_12lead_raw_rows(x.', {'II', 'V1'}, names), x([2 7], :));
sq = x(:, 1 : 12); % 12 x 12: read as leads x samples
tc.verifyEqual(detections_12lead_raw_rows(sq, names), sq);
tc.verifyEqual(detections_12lead_raw_rows(sq, names, names), sq);
tc.verifyEqual(detections_12lead_raw_rows(x(1, :), {'I'}), x(1, :));
tc.verifyEqual(detections_12lead_raw_rows(x(1, :).', {'I'}), x(1, :));
tc.verifyError(@() detections_12lead_raw_rows(x(1 : 5, :), names), 'detections_12lead_raw_rows:input');
end

% ---- avg_beat_multilead (06-03, 06-06, 06-08), avg_beat_trimmed_multilead (06-06)

function x = two_lead_record(n)
k = 0 : n - 1;
x = [sin(k / 7) + 0.3 * cos(1.3 * k); cos(k / 5) + 0.2 * sin(2.9 * k + 1)];
end

function test_best_beat_of_two_whole_beats_is_the_earliest(tc)
x = two_lead_record(300);
pairs = [100 200; 37 93; 51 107; 44 144; 30 218; 58 180; 65 154]; % 0-based, as in the Python twin
for i = 1 : size(pairs, 1)
    pk = pairs(i, :) + 1;
    [a, n] = avg_beat_multilead(x, pk, 20, 20, method='best_beat');
    tc.verifyEqual(a, x(:, pk(1) - 20 : pk(1) + 20), sprintf('pair %d', i));
    tc.verifyEqual(n, 2 * ones(1, 41));
end
% a copy of the first beat later in the record: equally close, the earliest is returned
y = x; y(:, 181 : 221) = y(:, 81 : 121);
a = avg_beat_multilead(y, [101 151 201], 20, 20, method='best_beat');
tc.verifyEqual(a, y(:, 81 : 121));
% a beat that is clearly the closest is still chosen
z = zeros(2, 300); z(:, 101) = 5; z(:, 151) = 1; z(:, 201) = 1.2; z(:, 251) = -3;
a = avg_beat_multilead(z, [101 151 201 251], 10, 10, method='best_beat');
tc.verifyTrue(isequal(a, z(:, 191 : 211)) || isequal(a, z(:, 141 : 161)));
end

function test_infinite_samples_are_left_out(tc)
x = zeros(1, 100); pk = [11 31 51 71];
x(pk) = [-Inf 5 7 9];
[a, n] = avg_beat_trimmed_multilead(x, pk, 0, 0, trim=0);
tc.verifyEqual(a, 7); tc.verifyEqual(n, 3);
x(11) = Inf;
[a, n] = avg_beat_trimmed_multilead(x, pk, 0, 0, trim=0);
tc.verifyEqual(a, 7); tc.verifyEqual(n, 3);
methods = {'mean', 'median'};
for m = 1 : 2
    for bad = [Inf -Inf]
        x(11) = bad;
        [a, n] = avg_beat_multilead(x, pk, 0, 0, method=methods{m});
        tc.verifyEqual(a, 7, methods{m}); tc.verifyEqual(n, 3);
    end
end
end

function test_robust_methods_use_the_beats_without_a_missing_sample(tc)
% 06-08: one NaN sample in one lead leaves that beat out of all leads; n_beats is the coverage of all beats
x = two_lead_record(500);
pk = [101 201 301 401];
y = x; y(1, 206) = NaN;
[a, n] = avg_beat_multilead(y, pk, 20, 20, method='best_beat');
b = avg_beat_multilead(x, [101 301 401], 20, 20, method='best_beat');
tc.verifyEqual(a, b);
tc.verifyEqual(n(26), 3); tc.verifyEqual(n(1), 4);
a = avg_beat_multilead(y, pk, 20, 20, method='robust_median');
b = avg_beat_multilead(x, [101 301 401], 20, 20, method='robust_median');
tc.verifyEqual(a, b);
end

% ---- ecg_morphology_qrs_12lead (06-04, 06-09)

function test_broad_s_without_an_r_wave_needs_broad_s_ms(tc)
n = 400; t = g(n, 200, 300, 20);
narrow_qs = g(n, -800, 170, 2.5) + t;                     % QS of 26 ms
wide_qs = g(n, -800, 170, 7) + t;                         % QS of more than 40 ms
r_s = g(n, 300, 165, 3) + g(n, -800, 178, 4) + t;         % rS: S longer than R
pts = struct('qrs_onset', 151, 'qrs_offset', 196, 't_onset', 261, 't_peak', 301, 't_offset', 341);
o = ecg_morphology_qrs_12lead(delineation({'V1', 'V2', 'V3'}, [narrow_qs; wide_qs; r_s], {pts, pts, pts}), 500);
tc.verifyEqual(o.broad_S, {false, true, true});
w = qrs_wave_segments(narrow_qs, 500, 151, 196).waves;
tc.verifyEqual({w.name}, {'QS'}); tc.verifyLessThan(w.dur_ms, 40);
w = qrs_wave_segments(wide_qs, 500, 151, 196).waves;
tc.verifyEqual({w.name}, {'QS'}); tc.verifyGreaterThan(w.dur_ms, 40);
end

function test_delta_wave_polarity_can_be_zero(tc)
% 06-09 (help only): the documented third value, isoelectric initial forces
b = pqrst(); pts = good(); pts.qrs_onset = 141;
o = ecg_morphology_qrs_12lead(delineation({'I', 'II', 'aVF'}, [b; b; b], {pts, pts, pts}), 500);
tc.verifyTrue(isnan(o.delta_wave_polarity(1)));
tc.verifyEqual(o.delta_wave_polarity(2 : 3), [0 0]);
end

% ---- moving average and sign split (06-05), through qrs_wave_segments

function test_wave_duration_with_levels_exactly_on_the_threshold(tc)
% integer uV; the 3-sample means at the 0-based samples 100 and 106 are exactly 20 uV, the wave threshold
x = zeros(1, 200); x(101 : 107) = [25 35 300 600 300 35 25];
r = qrs_wave_segments(x, 500, 81, 131, struct('smooth_ms', 6));
tc.verifyEqual({r.waves.name}, {'R'});
tc.verifyEqual(r.waves(1).dur_ms, 14); % samples 100 to 106: the two samples at exactly 20 uV count
end

function test_sample_on_the_level_has_no_sign(tc)
% the samples beside the level differ from it by round-off only
x = 100 * ones(1, 200);
x(82 : 86) = [100 + 1e-13, 150, 130, 100 - 1e-13, 60];
tc.assertTrue(x(82) > 100 && x(85) < 100);
r = qrs_wave_segments(x, 500, 81, 121);
tc.verifyEqual({r.waves.name}, {'R', 'S'});
tc.verifyEqual([r.waves.start], [83 86]);
tc.verifyEqual([r.waves.end], [84 86]);
end

% ---- conventions pinned (ecg-diagnosis review F6, F1); rs_interval: the 5.0.0 convention is now the option
% rs_definition 'any_r_then_s', the default follows Brugada et al. 1991 (test_v510_rs_interval.m)

function test_rs_interval_any_r_then_s_counts_qrs_and_measures_from_the_qrs_onset(tc)
n = 300;
x = g(n, -150, 110, 3) + g(n, 900, 122, 4) + g(n, -500, 136, 4); % q, R, S
waves = qrs_wave_segments(x, 500, 101, 151).waves;
tc.verifyEqual({waves.name}, {'Q', 'R', 'S'});
res = rs_interval(waves, 101, 500, 'any_r_then_s');
tc.verifyTrue(res.rs);
tc.verifyEqual(res.interval_ms, 1000 * (waves(3).peak - 101) / 500); % from the QRS onset: the Q wave is included
tc.verifyGreaterThan(res.interval_ms, 1000 * (waves(3).peak - waves(2).start) / 500);
default = rs_interval(waves, 101, 500);         % Brugada et al. 1991: a qRS complex is not an RS complex
tc.verifyFalse(default.rs); tc.verifyTrue(isnan(default.interval_ms));
end

function x = coved(j_uv)
% J point (0-based sample 100) at j_uv, a convex descending ST into a negative T peak (-200 uV) at sample 180
n = 300; j = 100; tp = 180;
x = j_uv * ones(1, n);
u = (0 : tp - j) / (tp - j);
x(j + 1 : tp + 1) = j_uv - (j_uv + 200) * u .^ 2;
x(tp + 2 : n) = -200 * exp(-(0 : n - tp - 2) / 20);
end

function test_coved_needs_coved_min_elev_uv(tc)
% Item 160 as decided for 5.1.0 (test_v510_ecg_decisions.m): the 200 uV floor is the option coved_min_elev_uV =
% 200 (the 5.0.0 default); by default a coved shape needs the 50 uV of brugada_min_elev_uV
type1 = struct('coved_min_elev_uV', 200);
r = st_segment_shape(coved(260), 500, 101, type1, t_peak=181); tc.verifyEqual(r.brugada, 'coved');
r = st_segment_shape(coved(150), 500, 101, type1, t_peak=181); tc.verifyEqual(r.brugada, 'other');
r = st_segment_shape(coved(150), 500, 101, [], t_peak=181); tc.verifyEqual(r.brugada, 'coved');
end
