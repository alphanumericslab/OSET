function tests = test_v510_ecg_features_rhythm
% Regression tests of the v5.1.0 fixes in tools/ecg/features and tools/ecg/rhythm: the beat covariance of a
% single beat (ecg_features_phase_domain, ecg_features_time_domain); a single lead or channel given as a column
% (ecg_polarity, t_wave_alternans_index, atrial_peak_detect) and one vector in any orientation (vcg_magnitude);
% unusable shifts of vcg_loop_alignment; the NaN points and the points outside the beat of st_level_model; the
% naming of a notched QS (ecg_qrs_wave_labels); the unit of ecg_svd_features; the Nyquist check of the feature
% preprocessing; the mask of an uncanceled beat (qrst_cancel_template); the march with a tolerance at or above
% the cycle (atrial_rhythm_march). The absent T wave and the P terminal force convention of ecg_features_12lead
% are tested in test_ecg_features_12lead.m, the candidates and reasons of atrial_activity_12lead in
% test_ecg_detections_12lead_atrial.m. Mirrors python/tests/unit/test_v510_ecg_features_rhythm.py.
tests = functiontests(localfunctions);
end

function x = sig(n, phase)
% Deterministic broadband test signal (the same in the Python twin)
if nargin < 2, phase = 0; end
k = 0 : n - 1;
x = sin(k / 7 + phase) + 0.3 * cos(1.3 * k + 2 * phase) + 0.2 * sin(2.9 * k + 1 + phase);
end

function x = beats(n, positions, amp)
% Hann-shaped QRS complexes of 20 samples (uV) centered on the 1-based positions
if nargin < 3, amp = 1000; end
x = zeros(1, n);
h = 0.5 - 0.5 * cos(2 * pi * (0 : 19) / 19);
for p = positions
    x(p - 10 : p + 9) = x(p - 10 : p + 9) + amp * h;
end
end

% ---- ecg_features_phase_domain, ecg_features_time_domain (02-01)

function test_single_beat_covariance_is_nan(tc)
x = 100 * sig(400);
peaks = zeros(1, 400); peaks([101 301]) = 1; % two R-peaks: one full beat
[m, ~, C, ~, ~, st] = ecg_features_phase_domain(x, peaks, struct('BEAT_AVG_METHOD', 'MEAN'));
tc.verifySize(C, [200 200]);
tc.verifyTrue(all(isnan(C), 'all'));
tc.verifyTrue(all(isfinite(m)));
tc.verifySize(st, [1 200]);
peaks = zeros(1, 400); peaks(201) = 1; % one R-peak with a given width: one beat
[m, ~, C] = ecg_features_time_domain(x, peaks, struct('BEAT_AVG_METHOD', 'MEAN', 'width', 101));
tc.verifySize(C, [101 101]);
tc.verifyTrue(all(isnan(C), 'all'));
tc.verifyTrue(all(isfinite(m)));
% two beats and more: the covariance over the beats, as before
peaks([101 301]) = 1;
[~, ~, C] = ecg_features_time_domain(x, peaks, struct('BEAT_AVG_METHOD', 'MEAN', 'width', 101));
tc.verifyTrue(all(isfinite(C), 'all'));
tc.verifyGreaterThan(C(51, 51), 0);
end

% ---- ecg_polarity (02-03)

function test_polarity_of_a_column_lead(tc)
x = beats(5000, 401 : 400 : 4601) + 5 * sig(5000);
tc.verifyEqual(ecg_polarity(x, 500), true);
tc.verifyEqual(ecg_polarity(x(:), 500), true);
tc.verifyEqual(ecg_polarity(-x(:), 500), false);
end

% ---- vcg_loop_alignment (02-51)

function test_loop_alignment_skips_unusable_shifts(tc)
v = [sig(600); sig(600, 1.0); sig(600, 2.0)];
ref = v(:, 71 : 130); % 3 x (seg_len 40 + 2 x max_shift 10), the window of center 101
[~, tau, alpha, ~, residual] = vcg_loop_alignment(v, [101 301], 40, 10, ref);
tc.verifyEqual(tau(1), 0);
tc.verifyEqual(alpha(1), 1, 'AbsTol', 1e-12);
tc.verifyLessThan(residual(1), 1e-9);
% the reference samples of the shift -10 only are all zero: that shift is skipped, the others are searched
ref0 = ref; ref0(:, 1 : 40) = 0;
[aligned, tau, alpha, ~, residual] = vcg_loop_alignment(v, [101 301], 40, 10, ref0);
tc.verifyTrue(all(isfinite(alpha)) && all(isfinite(residual)) && all(isfinite(aligned), 'all'));
tc.verifyTrue(all(tau > -10));
% no usable shift at all (an all-zero reference): NaN in every output, no error
out = cell(1, 7);
[out{:}] = vcg_loop_alignment(v, [101 301], 40, 10, zeros(3, 60));
tc.verifyTrue(all(cellfun(@(o) all(isnan(o), 'all'), out)));
% the default reference of an all-zero record is the same case
[out{:}] = vcg_loop_alignment(zeros(3, 600), [101 301], 40, 10);
tc.verifyTrue(all(cellfun(@(o) all(isnan(o), 'all'), out)));
tc.verifySize(out{1}, [3 40 2]);
tc.verifySize(out{4}, [3 3 2]);
tc.verifySize(out{7}, [3 2]);
end

% ---- st_level_model (02-52, 02-53, 02-54)

function test_st_level_orientation_nan_and_outside_points(tc)
x = sin(linspace(0, 6, 300));
ref = st_level_model(x, 500, 101, 151);
tc.verifyEqual(ref, x(191) - mean(x(96 : 101)), 'AbsTol', 1e-12);
% 02-52: a lead given as a row or a column
tc.verifyEqual(st_level_model(x(:), 500, 101, 151), ref);
% 02-53: NaN (or []) is a missing point
tc.verifyTrue(isnan(st_level_model(x, 500, NaN, 151)));
tc.verifyTrue(isnan(st_level_model(x, 500, 101, NaN)));
line = st_level_model(x, 500, 101, 151, model='line');
tc.verifyEqual(st_level_model(x, 500, 101, 151, t_onset=NaN, model='line'), line);
tc.verifyEqual(st_level_model(x, 500, 101, 151, p_offset=NaN, reference='pr_line'), ref);
% 02-54: a QRS onset outside the beat has no reference level
tc.verifyTrue(isnan(st_level_model(x, 500, -4, 151)));
tc.verifyTrue(isnan(st_level_model(x, 500, 301, 151)));
% a P end before the beat: the mean reference stands; a J point before the beat: the sample stands
tc.verifyEqual(st_level_model(x, 500, 101, 151, p_offset=-2, reference='pr_line'), ref);
tc.verifyEqual(st_level_model(x, 500, 101, -9, t_onset=61, model='line'), x(31) - mean(x(96 : 101)), 'AbsTol', 1e-12);
end

% ---- t_wave_alternans_index (02-55)

function test_twa_of_a_column_channel(tc)
s = sig(5000);
qo = 201 : 400 : 4201;
[a, sh, n] = t_wave_alternans_index(s, 500, qo, qo + 100, qo + 200);
[a2, sh2, n2] = t_wave_alternans_index(s(:), 500, qo, qo + 100, qo + 200);
tc.verifySize(a, [1 1]);
tc.verifyTrue(isfinite(a));
tc.verifyEqual({a2, sh2, n2}, {a, sh, n});
tc.verifyEqual(n, 11);
end

% ---- vcg_magnitude (02-56)

function test_magnitude_of_one_vector_in_any_orientation(tc)
for v = {[3 4 0], [3; 4; 0]}
    tc.verifyEqual(vcg_magnitude(v{1}), 5);
    tc.verifyEqual(vcg_magnitude(v{1}, plane='frontal'), 5);
    tc.verifyEqual(vcg_magnitude(v{1}, plane='sagittal'), 4);
end
tc.verifyEqual(vcg_magnitude([3 0; 4 0; 0 2]), [5 2]);
end

% ---- ecg_qrs_wave_labels (02-04)

function test_notched_qs_is_one_wave(tc)
% two negative lobes around a notch that is no positive wave (below min_amp): one wave, named qs_as
for notch = [-50 0 10]
    x = interp1([0 10 20 30 40 50 59], [0 0 -500 notch -400 0 0], 0 : 59);
    for join = [true false]
        w = ecg_qrs_wave_labels(x, 500, 11, 51, min_amp=20, min_dur_ms=6, qs_as='QS', join=join);
        tc.verifyEqual(w.names, {'QS'});
    end
end
end

% ---- ecg_svd_features (02-05)

function test_svd_features_unit_is_percent(tc)
x = beats(5000, 401 : 400 : 4601) + 5 * sig(5000);
[vec, info] = ecg_svd_features(x, 401 : 400 : 4601, 3);
tc.verifyEqual([info.units{:}], ["%", "%", "%"]);
tc.verifyEqual([info.description{:}], ["Normalized SVD value 1 (%)", "Normalized SVD value 2 (%)", ...
    "Normalized SVD value 3 (%)"]);
tc.verifyGreaterThan(vec(1), 50);
tc.verifyTrue(all(vec <= 100)); % percent
end

% ---- preprocess_ecg_leads_for_leadwise_features, preprocess_for_ecg_angle_features (02-57)

function test_preprocessing_checks_the_nyquist_frequency(tc)
x = [sig(1000); sig(1000, 1.0)];
% the defaults of extract_ecg_features on a 100 Hz and a 150 Hz record
tc.verifyError(@() preprocess_ecg_leads_for_leadwise_features(x, 100, 60, 40, 0.1, 100, 0.3, 0.15), ...
    'preprocess_ecg_leads_for_leadwise_features:nyquist');
tc.verifyError(@() preprocess_ecg_leads_for_leadwise_features(x, 150, 60, 40, 0.1, 100, 0.3, 0.15), ...
    'preprocess_ecg_leads_for_leadwise_features:nyquist');
tc.verifyError(@() preprocess_for_ecg_angle_features(x, 100, 0.5, 60, 0.3, 0.15), ...
    'preprocess_for_ecg_angle_features:nyquist');
try
    preprocess_ecg_leads_for_leadwise_features(x, 150, 60, 40, 0.1, 100, 0.3, 0.15);
catch err
    tc.verifySubstring(err.message, 'high_pass_fre = 100 Hz must be below the Nyquist frequency fs/2 = 75 Hz');
end
% settings below fs/2 run, without a warning
lastwarn('');
y = preprocess_ecg_leads_for_leadwise_features(x, 150, 60, 40, 0.1, 40, 0.3, 0.15);
z = preprocess_for_ecg_angle_features(x, 100, 0.5, 40, 0.3, 0.15);
tc.verifyEmpty(lastwarn);
tc.verifySize(y, size(x));
tc.verifyTrue(all(isfinite(y), 'all') && all(isfinite(z), 'all'));
end

% ---- qrst_cancel_template (03-01)

function test_uncancelled_beat_is_masked(tc)
n = 5000;
pos = 401 : 500 : 4901; % the last R peak 100 samples before the record end
x = [beats(n, pos); beats(n, pos)];
lab = zeros(1, 10); lab(end) = 1; % alone in its cluster: no member window inside the record
[res, mask, win] = qrst_cancel_template(x, 500, pos, labels=lab);
tc.verifyEqual(win(end, :), [4901 4900]); % not canceled
tc.verifyGreaterThan(max(abs(res(:, 4881 : 4920)), [], 'all'), 900); % its QRS is still in the residual
% default QRS interval 50 ms before - 10 ms guard to 60 ms after + 20 ms
tc.verifyTrue(all(mask(4871 : 4940)) && ~mask(4870) && ~mask(4941));
tc.verifyTrue(all(mask(4391 : 4410))); % a canceled beat, as before
% a beat at the record start, alone in its cluster: masked from the first sample
pos2 = [6, 401 : 500 : 4401];
x2 = [beats(n, pos2(2 : end)); beats(n, pos2(2 : end))];
h = 0.5 - 0.5 * cos(2 * pi * (0 : 19) / 19);
x2(:, 1 : 15) = x2(:, 1 : 15) + 1000 * h(6 : 20);
lab2 = zeros(1, numel(pos2)); lab2(1) = 1;
[~, mask2, win2] = qrst_cancel_template(x2, 500, pos2, labels=lab2);
tc.verifyEqual(win2(1, :), [6 5]);
tc.verifyTrue(all(mask2(1 : 45)) && ~mask2(46));
% a beat whose own window is shorter than 4 samples (the next beat's P onset 2 samples after its start)
pos3 = 401 : 500 : 3901;
x3 = [beats(n, pos3); beats(n, pos3)];
nxp = nan(1, numel(pos3)); nxp(3) = pos3(3) - 30 + 3;
[res3, mask3, win3] = qrst_cancel_template(x3, 500, pos3, next_p_onsets=nxp);
tc.verifyEqual(win3(3, :), [1401 1400]);
tc.verifyTrue(all(mask3(1371 : 1440)));
tc.verifyGreaterThan(max(abs(res3(:, 1381 : 1420)), [], 'all'), 900);
end

% ---- atrial_rhythm_march (03-02)

function test_march_ends_with_a_tolerance_at_or_above_the_cycle(tc)
% (each of these calls never returned in v5.0.0)
calls = {101 : 400 : 3701, {'tol_pct', 100}; [101 251 401 551 701 851 1001], {'tol_min_ms', 320}; ...
    101 : 15 : 386, {'pp_range_ms', [30 2000]}};
for i = 1 : size(calls, 1)
    out = atrial_rhythm_march(calls{i, 1}, 500, 5000, calls{i, 2}{:});
    tc.verifyClass(out.accepted, 'logical');
    tc.verifyGreaterThanOrEqual(numel(out.grid), 2);
    tc.verifyTrue(all(diff(out.grid) > 0)); % every step advanced
end
% a tolerance below the cycle: the result of v5.0.0 (the help example)
p = 201 : 400 : 4601;
hidden = false(1, 5000); hidden(p(6) - 50 : p(6) + 49) = true;
out = atrial_rhythm_march(p([1 : 5, 7 : end]), 500, 5000, hidden=hidden);
tc.verifyTrue(out.accepted);
tc.verifyEqual([out.cycle_ms, out.excused, out.hits], [800 1 11]);
end

% ---- atrial_peak_detect (03-03)

function test_atrial_peaks_of_a_column_residual(tc)
% P-like waves (60 uV, 80 ms) every 0.8 s on a small broadband background (uV)
k = 0 : 4999;
r1 = sig(5000);
for c = 300 : 400 : 4700
    r1 = r1 + 60 * exp(-0.5 * ((k - c) / 10) .^ 2);
end
[peaks, info] = atrial_peak_detect(r1, 500);
[peaks_c, info_c] = atrial_peak_detect(r1(:), 500);
tc.verifyEqual(numel(peaks), 12);
tc.verifyEqual(peaks_c, peaks);
tc.verifyEqual(info_c.onset, info.onset);
tc.verifySize(info_c.filtered, [1 5000]);
% a one-channel P template given as a column
tpl = r1(271 : 331);
[~, it] = atrial_peak_detect(r1, 500, p_template=tpl, template_points=[6 31 56]);
[~, ic] = atrial_peak_detect(r1(:), 500, p_template=tpl(:), template_points=[6 31 56]);
tc.verifyEqual(ic.corr, it.corr);
tc.verifyTrue(all(it.corr > 0.9));
end
