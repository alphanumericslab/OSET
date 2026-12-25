function tests = test_ecg_vcg_features
% VCG window measures, plane angles, frontal axis, T-wave alternans and the
% matrix methods of vcg_construction (ecg-diagnosis MATLAB ports); the lead-vector
% method of vcg_construction (item 68, mirrored in python/tests/unit/test_vcg_measures.py)
tests = functiontests(localfunctions);
end

function L = square_loop()
% counterclockwise square in the X-Y plane, Z = 0.5, closed
L = [1 -1 -1 1 1; 1 1 -1 -1 1; 0.5 0.5 0.5 0.5 0.5];
end

function test_frontal_axis(tc)
tc.verifyEqual(ecg_frontal_axis(1, 0), 0);
tc.verifyEqual(ecg_frontal_axis(0, 1), 90, 'AbsTol', 1e-12);
tc.verifyEqual(ecg_frontal_axis(-1, 0), 180); % range (-180, 180]
tc.verifyEqual(ecg_frontal_axis(-1, -0), 180); % atan2(-0, -1) = -180 maps to 180
tc.verifyEqual(ecg_frontal_axis(-1, -0, augmented_gain=1), ecg_angles_ref(-1, -0));
tc.verifyEqual(ecg_frontal_axis(1, sqrt(3)/2), 45, 'AbsTol', 1e-12); % gain 2/sqrt(3)
tc.verifyEqual(ecg_frontal_axis(1, 1, augmented_gain=1), 45, 'AbsTol', 1e-12);
tc.verifyTrue(isnan(ecg_frontal_axis(0, 0)));
tc.verifyTrue(isnan(ecg_frontal_axis(NaN, 1)));
end

function test_plane_angle_and_magnitude(tc)
v = [1; 1; -1];
tc.verifyEqual(vcg_plane_angle(v), 45, 'AbsTol', 1e-12);
tc.verifyEqual(vcg_plane_angle(v.', plane='horizontal'), -45, 'AbsTol', 1e-12); % any orientation
tc.verifyEqual(vcg_plane_angle(v, plane='horizontal', flip_second=true), 45, 'AbsTol', 1e-12);
tc.verifyEqual(vcg_plane_angle(v, plane='sagittal'), 135, 'AbsTol', 1e-12);
tc.verifyEqual(vcg_plane_angle([-1 0 0], plane='frontal'), 180); % range (-180, 180]
L = [1 0 NaN; 0 0 1; 0 0 0];
a = vcg_plane_angle(L);
tc.verifySize(a, [1 3]);
tc.verifyEqual(a(1), 0); tc.verifyTrue(all(isnan(a(2 : 3))));
tc.verifyError(@() vcg_plane_angle(v, plane='coronal'), 'vcg_plane_components:plane');
% convention 'anterior' (Sur et al. 2013): +90 deg at the anterior end of Z (Z posterior +)
tc.verifyEqual(vcg_plane_angle([0 0 1], plane='horizontal', convention='anterior'), -90, 'AbsTol', 1e-12);
tc.verifyEqual(vcg_plane_angle([0 0 -1], plane='horizontal', convention='anterior'), 90, 'AbsTol', 1e-12);
tc.verifyEqual(vcg_plane_angle([-1 0 0], plane='horizontal', convention='anterior'), 180);
tc.verifyEqual(vcg_plane_angle([0 0 -1], plane='sagittal', convention='anterior'), 0, 'AbsTol', 1e-12);
tc.verifyEqual(vcg_plane_angle([0 0 1], plane='sagittal', convention='anterior'), 180, 'AbsTol', 1e-12);
tc.verifyEqual(vcg_plane_angle([0 1 -1], plane='sagittal', convention='anterior'), 45, 'AbsTol', 1e-12);
tc.verifyEqual(vcg_plane_angle([1 1 1], plane='frontal', convention='anterior'), 45, 'AbsTol', 1e-12);
rng(156); Lr = randn(3, 50);
planes = {'frontal', 'horizontal', 'sagittal'};
for k = 1 : numel(planes)
    % The default is the posterior convention, bitwise; anterior = posterior of the vector with Z reversed.
    tc.verifyEqual(vcg_plane_angle(Lr, plane=planes{k}), vcg_plane_angle(Lr, plane=planes{k}, convention='posterior'));
    tc.verifyEqual(vcg_plane_angle(Lr, plane=planes{k}, convention='anterior'), vcg_plane_angle(Lr .* [1; 1; -1], plane=planes{k}));
end
tc.verifyError(@() vcg_plane_angle(v, plane='horizontal', convention='frank'), 'vcg_plane_angle:convention');
tc.verifyEqual(vcg_magnitude([3 4 12]), 13, 'AbsTol', 1e-12);
m = vcg_magnitude([3 0; 4 0; 12 2]);
tc.verifySize(m, [1 2]); tc.verifyEqual(m, [13 2], 'AbsTol', 1e-12);
tc.verifyEqual(vcg_magnitude([3; 4; 12], plane='frontal'), 5, 'AbsTol', 1e-12);
end

function test_max_vector(tc)
L = [0 1 3 3 1; 0 0 0 4 0; 0 0 0 0 0];
[k, v] = vcg_max_vector(L, 1, 5);
tc.verifyEqual(k, 4); tc.verifyEqual(v, [3; 4; 0]);
[k, ~] = vcg_max_vector(L, 1, 5, plane='horizontal'); % X-Z: first of the tie (3, 3)
tc.verifyEqual(k, 3);
[k, ~] = vcg_max_vector(L, 1.5, 3.5); % samples 2..3 only
tc.verifyEqual(k, 3);
tc.verifyError(@() vcg_max_vector(L, 2.2, 2.8), 'vcg_max_vector:empty');
% NaN samples are skipped; an all-NaN window gives a NaN index and vector
Ln = L; Ln(:, 2) = NaN;
[k, v] = vcg_max_vector(Ln, 1, 5);
mag = vecnorm(L); mag(2) = NaN; [~, k0] = max(mag);
tc.verifyEqual(k, k0); tc.verifyEqual(v, L(:, k0));
Ln(:, 1 : 3) = NaN;
[k, v] = vcg_max_vector(Ln, 1.5, 3);
tc.verifyTrue(isnan(k)); tc.verifyEqual(size(v), [3 1]); tc.verifyTrue(all(isnan(v)));
tc.verifyError(@() vcg_max_vector(L, 0.5, 3), 'vcg_window:window');
tc.verifyError(@() vcg_max_vector(L, 1, 6), 'vcg_window:window');
end

function test_mean_vector(tc)
L = [0 2 2; 0 0 4; 1 1 1];
tc.verifyEqual(vcg_mean_vector(L, 1, 3), [1.5; 1; 1], 'AbsTol', 1e-12);
tc.verifyEqual(vcg_mean_vector(L, 1.5, 1.5), [1; 0; 1], 'AbsTol', 1e-12); % zero length: the vector
tc.verifyEqual(vcg_mean_vector(L, 1.5, 2.5), [1.75; 0.5; 1], 'AbsTol', 1e-12);
tc.verifyEqual(vcg_mean_vector(0 : 4, 1, 5), 2, 'AbsTol', 1e-12); % a vector is one lead
% piecewise linear: independent of the sampling rate
t1 = linspace(0, 1, 11); t2 = linspace(0, 1, 101);
f = @(t) [t; 2*t + 1; -t];
tc.verifyEqual(vcg_mean_vector(f(t1), 2.5, 9), vcg_mean_vector(f(t2), 16, 81), 'AbsTol', 1e-12);
end

function test_vcg_at(tc)
% the loop at a fractional 1-based sample index (linear interpolation)
L = [0 2 4 6; 1 1 3 3; 0 -1 -2 -3];
tc.verifyEqual(vcg_at(L, 3), L(:, 3));                           % a whole sample: that sample, exactly
tc.verifyEqual(vcg_at(L, 2.5), [3; 2; -1.5], 'AbsTol', 1e-12);   % midpoint of samples 2 and 3
tc.verifyEqual(vcg_at(L, 2.25), [2.5; 1.5; -1.25], 'AbsTol', 1e-12);
tc.verifyEqual(vcg_at(L, 4), L(:, 4));                           % the last sample: no right neighbour
tc.verifyEqual(vcg_at(L, 1), L(:, 1));
M = reshape(1 : 20, 5, 4);                                       % k = 5 leads
v = vcg_at(M, 1.5);
tc.verifySize(v, [5 1]); tc.verifyEqual(v, (M(:, 1) + M(:, 2)) / 2, 'AbsTol', 1e-12);
tc.verifyEqual(vcg_at([0 10 20], 2.5), 15, 'AbsTol', 1e-12);    % a vector is one lead
tc.verifyEqual(vcg_at([0; 10; 20], 2.5), 15, 'AbsTol', 1e-12);  % in either orientation
tc.verifyError(@() vcg_at(L, 0.5), 'vcg_at:range');
tc.verifyError(@() vcg_at(L, 4.01), 'vcg_at:range');
tc.verifyError(@() vcg_at(L, NaN), 'vcg_at:range');
end

function test_spatial_velocity(tc)
fs = 250.5; n = 20;
L = [1; 2; 2] * (0 : n - 1); % straight line, step |(1, 2, 2)| = 3
sv = vcg_spatial_velocity(L, fs);
tc.verifySize(sv, [1 n]);
tc.verifyEqual(sv, 3*fs*ones(1, n), 'RelTol', 1e-12);
tc.verifyEqual(vcg_spatial_velocity(L, fs, norm='sum_abs'), 5*fs*ones(1, n), 'RelTol', 1e-12);
tc.verifyEqual(vcg_spatial_velocity([0 1 4], 1), [1 2 3]); % central inside, one-sided at the ends
tc.verifyEqual(vcg_spatial_velocity([0; 1; 4], 1), [1 2 3]); % a vector (any orientation) is one lead
tc.verifyError(@() vcg_spatial_velocity(5, fs), 'vcg_spatial_velocity:short'); % one sample
tc.verifyError(@() vcg_spatial_velocity(L, fs, norm='max'), 'vcg_spatial_velocity:norm');
tc.verifyEqual(vcg_mean_spatial_velocity(L, fs, 2.3, 17.9), 3*fs, 'RelTol', 1e-12);
tc.verifyEqual(vcg_mean_spatial_velocity(L, fs, 2.3, 17.9, norm='sum_abs'), 5*fs, 'RelTol', 1e-12);
tc.verifyError(@() vcg_mean_spatial_velocity(L, fs, 3, 3), 'vcg_mean_spatial_velocity:window');
end

function test_rotation_index(tc)
L = square_loop();
tc.verifyEqual(vcg_rotation_index(L, 1, 5, plane='frontal'), 100, 'AbsTol', 1e-12);
tc.verifyEqual(vcg_rotation_index(L, 1, 5, plane='frontal', clockwise_positive=true), -100, 'AbsTol', 1e-12);
tc.verifyEqual(vcg_rotation_index(fliplr(L), 1, 5, plane='frontal'), -100, 'AbsTol', 1e-12);
% a straight line through the origin has no direction
tc.verifyTrue(isnan(vcg_rotation_index([-1 0 1; -1 0 1; 0 0 0], 1, 3, plane='frontal')));
tc.verifyError(@() vcg_rotation_index(L, 2, 2), 'vcg_rotation_index:window');
tc.verifyError(@() vcg_rotation_index(L, 1, 5, plane='coronal'), 'vcg_plane_components:plane');
end

function test_t_wave_alternans(tc)
fs = 200.5; nb = 12; rr = 160; n = nb*rr + 100;
x = zeros(2, n); qo = zeros(1, nb); to = qo; tf = qo;
for i = 1 : nb
    q = 20 + (i - 1)*rr; qo(i) = q; to(i) = q + 50; tf(i) = q + 70;
    x(:, to(i) : tf(i)) = repmat([1; -2] * (1 + 0.1*(-1)^i), 1, tf(i) - to(i) + 1);
end
[amp, share, nbt] = t_wave_alternans_index(x, fs, qo, to, tf);
tc.verifySize(amp, [2 1]); tc.verifySize(share, [2 1]);
tc.verifyEqual(nbt, nb);
tc.verifyEqual(amp, [0.1; 0.2], 'AbsTol', 1e-12);
tc.verifyEqual(share, [1; 1]);
% the longest stretch of usable, delineated beats
to2 = to; to2(4) = NaN; usable = true(1, nb); usable(10) = false;
[~, ~, nbt] = t_wave_alternans_index(x, fs, qo, to2, tf, usable=usable);
tc.verifyEqual(nbt, 5); % beats 5..9
[amp, share, nbt] = t_wave_alternans_index(x, fs, qo, to2, tf, usable=usable, min_beats=6);
tc.verifyEqual(nbt, 5); tc.verifyTrue(all(isnan([amp; share])));
% two beats: an amplitude, but no alternation share
[amp, share] = t_wave_alternans_index(x, fs, qo(1 : 2), to(1 : 2), tf(1 : 2), ref_ms=20, min_beats=2);
tc.verifyEqual(amp, [0.1; 0.2], 'AbsTol', 1e-12); tc.verifyTrue(all(isnan(share)));
end

function test_t_wave_alternans_edges(tc)
fs = 200; nb = 8; rr = 40; n = nb * rr;
rng(3); x = randn(2, n);
qo = 5 + (0 : nb - 1) * rr; to = qo + 15; tf = qo + 25;
% a T onset before the record is clipped at sample 1
to1 = to; to1(1) = -3;
[a1, s1, n1] = t_wave_alternans_index(x, fs, qo, to1, tf, min_beats=3);
to2 = to; to2(1) = 1;
[a2, s2] = t_wave_alternans_index(x, fs, qo, to2, tf, min_beats=3);
tc.verifyEqual(n1, nb); tc.verifyEqual(a1, a2); tc.verifyEqual(s1, s2);
% a T window wholly outside the record: NaN amplitude for that beat (amplitude NaN), no error
to3 = to; tf3 = tf; to3(end) = n + 10; tf3(end) = n + 20;
[a3, s3, n3] = t_wave_alternans_index(x, fs, qo, to3, tf3, min_beats=3);
tc.verifyEqual(n3, nb); tc.verifyTrue(all(isnan(a3))); tc.verifyFalse(any(isnan(s3)));
% NaN in usable is read as false (a cell element [] too, Python None)
u = ones(1, nb); u(3) = NaN;
[~, ~, n4] = t_wave_alternans_index(x, fs, qo, to, tf, usable=u, min_beats=3);
tc.verifyEqual(n4, nb - 3); % beats 4..8
uc = num2cell(true(1, nb)); uc{6} = [];
[~, ~, n5] = t_wave_alternans_index(x, fs, qo, to, tf, usable=uc, min_beats=3);
tc.verifyEqual(n5, 5); % beats 1..5
end

function d = ecg_angles_ref(i, avf)
% atan2(aVF, I) in degrees, (-180, 180] (the ecg_angles convention)
d = atan2(avf, i) * 180 / pi;
if d <= -180, d = d + 360; end
end

function test_vcg_construction_matrix_methods(tc)
names = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
rng(5); e = randn(12, 40);
kors = [0.38, -0.07, -0.13, 0.05, -0.01, 0.14, 0.06, 0.54; ...
    -0.07, 0.93, 0.06, -0.02, -0.05, 0.06, -0.17, 0.13; ...
    0.11, -0.23, -0.43, -0.06, -0.14, -0.20, -0.11, 0.31];
v = vcg_construction(e, names, method='kors');
tc.verifySize(v, [3 40]);
tc.verifyEqual(v, kors * e([1 2 7 : 12], :), 'AbsTol', 1e-12);
% the leads are found by name, whatever their row
p = randperm(12);
tc.verifyEqual(vcg_construction(e(p, :), names(p), method='kors'), v, 'AbsTol', 1e-12);
vd = vcg_construction(e, names, method='inverse_dower');
tc.verifyEqual(vd(2, :), [-0.227, 0.887, 0.057, -0.019, -0.106, -0.022, 0.041, 0.048] * e([1 2 7 : 12], :), 'AbsTol', 1e-12);
M = [1 0; 0 1; 1 1];
tc.verifyEqual(vcg_construction(e, names, method='matrix', matrix=M, matrix_leads={'aVF', 'V3'}), M * e([6 9], :), 'AbsTol', 1e-12);
% the default is unchanged
tc.verifyEqual(vcg_construction(e, names, method='lead_vectors'), vcg_construction(e, names));
tc.verifyEqual(vcg_construction(e, names, [], false, method='kors'), v);          % legacy positionals, then name-value
tc.verifyEqual(vcg_construction(e, names, method='kors', legacy=true), v);           % legacy: no effect on a matrix
tc.verifyError(@() vcg_construction(e, names, method='dower'), 'vcg_construction:method');
tc.verifyError(@() vcg_construction(e, names, method='matrix'), 'vcg_construction:matrix');
tc.verifyError(@() vcg_construction(e, names, method='matrix', matrix=M, matrix_leads={'I'}), 'vcg_construction:matrix');
tc.verifyError(@() vcg_construction(e(1 : 6, :), names(1 : 6), method='kors'), 'vcg_construction:missing');
% the matrix methods ignore case and '_' in the lead names, as 'lead_vectors' does
odd = lower(names); odd(2 : 2 : end) = upper(names(2 : 2 : end)); odd{12} = 'V_6';
for m = {'kors', 'inverse_dower', 'quasi_orthogonal'}
    tc.verifyEqual(vcg_construction(e, odd, method=m{1}), vcg_construction(e, names, method=m{1}), 'AbsTol', 1e-12);
end
tc.verifyEqual(vcg_construction(e, odd, method='matrix', matrix=M, matrix_leads={'avf', 'v3'}), M * e([6 9], :), 'AbsTol', 1e-12);
tc.verifyError(@() vcg_construction(e, names(1 : 11), method='kors'), 'vcg_construction:names');
end

function test_window_knots_inner_samples(tc)
% the knots: the window ends and the whole samples strictly between them (private helper)
tc.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture( ...
    fullfile(fileparts(which('vcg_rotation_index')), 'private')));
tc.verifyEqual(vcg_window_knots(1.5, 4.0), [1.5 2 3 4]);
tc.verifyEqual(vcg_window_knots(2.0, 3.0), [2 3]);
end

% ------------------------------------------------------------------ the 'lead_vectors' method (item 68)
function [leads, lv] = dower_table()
% Dower et al. 1980, Table I (12 leads), and the unit Frank lead vectors (rows [X Y Z], Frank frame)
leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'Vx', 'Vy', 'Vz'};
lv = [0.632, -0.235, 0.059; 0.235, 1.066, -0.132; -0.397, 1.301, -0.191; -0.434, -0.415, 0.037; ...
    0.515, -0.768, 0.125; -0.081, 1.184, -0.162; -0.515, 0.157, -0.917; 0.044, 0.164, -1.387; ...
    0.882, 0.098, -1.277; 1.213, 0.127, -0.601; 1.125, 0.127, -0.086; 0.831, 0.076, 0.230; eye(3)];
end

function L = dower(names)
[leads, lv] = dower_table();
[~, k] = ismember(names, leads);
L = lv(k, :);
end

function test_vcg_default_lead_vectors_are_dower_table(tc)
% through the function: each lead with Vx, Vy, Vz recovers a dipole only if its default vector is the table's
[leads, lv] = dower_table();
rng(2); h = randn(3, 50);
for k = 1 : 12
    names = {'Vx', 'Vy', 'Vz', leads{k}};
    tc.verifyEqual(vcg_construction(dower(names) * h, names), h, 'AbsTol', 1e-12);
end
% III, aVR, aVL, aVF of Table I follow from I and II (Einthoven, Goldberger) to the table's rounding
i = lv(1, :); ii = lv(2, :);
derived = [ii - i; -(i + ii) / 2; i - ii / 2; ii - i / 2];
tc.verifyLessThanOrEqual(max(max(abs(lv(3 : 6, :) - derived))), 5e-4 + 1e-12);
end

function test_vcg_lead_vectors_recover_dipole(tc)
rng(3); h = randn(3, 50);
eight = {'I', 'II', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
twelve = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
for leads = {eight, twelve, {'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'II', 'aVF'}, {'Vx', 'Vy', 'Vz'}, ...
        {'III', 'aVL', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'}, {'aVL', 'aVR', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'}}
    names = leads{1};
    tc.verifyEqual(vcg_construction(dower(names) * h, names), h, 'AbsTol', 1e-12);
    % case and '_' ignored
    tc.verifyEqual(vcg_construction(dower(names) * h, strrep(upper(names), 'V', 'V_')), h, 'AbsTol', 1e-12);
end
end

function test_vcg_lead_vectors_equal_inverse_dower(tc)
eight = {'I', 'II', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
M = [0.156, -0.010, -0.172, -0.074, 0.122, 0.231, 0.239, 0.194; ...
    -0.227, 0.887, 0.057, -0.019, -0.106, -0.022, 0.041, 0.048; ...
    0.022, 0.102, -0.229, -0.310, -0.246, -0.063, 0.055, 0.108];
W = vcg_construction(eye(8), eight); % the transform, column by column
tc.verifyLessThan(max(abs(W(:) - M(:))), 5e-4); % half the last printed decimal of the inverse Dower matrix
twelve = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
rng(4); e = randn(12, 50);
tc.verifyEqual(vcg_construction(e, twelve), W * e([1 2 7 : 12], :), 'AbsTol', 1e-12);
end

function test_vcg_lead_vectors_12_leads_equal_8(tc)
twelve = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
rng(5); e = randn(12, 50);
tc.verifyEqual(vcg_construction(e, twelve), vcg_construction(e([1 2 7 : 12], :), twelve([1 2 7 : 12])));
% without I and II: the first two limb leads in the order I, II, III, aVF, aVL, aVR (here III and aVF)
names = {'aVR', 'aVF', 'III', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
x = randn(numel(names), 50);
tc.verifyEqual(vcg_construction(x, names), pinv(dower(names(2 : end))) * x(2 : end, :), 'AbsTol', 1e-12);
end

function test_vcg_lead_vectors_custom_used_as_given(tc)
rng(7); h = randn(3, 50);
leads = {'I', 'II', 'V2'};
L = dower(leads);
lv = struct('I', 2 * L(1, :), 'II', 2 * L(2, :), 'V2', 2 * L(3, :)); % not normalized
tc.verifyEqual(vcg_construction(L * h, leads, lv), h / 2, 'AbsTol', 1e-12);
% a custom I or II: III, aVR, aVL, aVF follow by Einthoven's and Goldberger's equations
i = [1 0 0]; ii = [0.5 1 0];
e = [-(i + ii) / 2; i - ii / 2; dower({'V1', 'V6'})] * h;
tc.verifyEqual(vcg_construction(e, {'aVR', 'aVL', 'V1', 'V6'}, struct('I', i, 'II', ii)), h, 'AbsTol', 1e-12);
end

function test_vcg_lead_vectors_legacy(tc)
% legacy=true: the 2023 method (unit vectors, division by their sum); bitwise checked against the stored
% pre-change outputs in tests/reference/python_data/vcg_construction/*_legacy.mat (test_python_reference)
rng(8); e = randn(3, 50);
tc.verifyEqual(vcg_construction(e, {'Vx', 'Vy', 'Vz'}, legacy=true), e, 'AbsTol', 1e-12);
old_i = [0; 1; 0]; old_vx = [1; 0; 0]; % 2023 frame: y left, x anterior
out = vcg_construction(e(1 : 2, :), {'I', 'Vx'}, legacy=true);
tc.verifyEqual(out(1 : 2, :), (old_i(1 : 2) * e(1, :) + old_vx(1 : 2) * e(2, :)) ./ (old_i(1 : 2) + old_vx(1 : 2)), 'AbsTol', 1e-12);
tc.verifyTrue(all(isnan(out(3, :)))); % no lead vector on z
end

function test_vcg_lead_vectors_errors(tc)
e = ones(3, 50);
tc.verifyError(@() vcg_construction(e, {'I', 'i', 'V1'}), 'vcg_construction:duplicate');
tc.verifyError(@() vcg_construction(e, {'I', 'II', 'aVF'}), 'vcg_construction:rank'); % aVF not used: rank 2
tc.verifyError(@() vcg_construction(e, {'Vx', 'Vy', 'Q'}), 'vcg_construction:lead');
tc.verifyError(@() vcg_construction(e, {'Vx', 'Vy', 'Vz'}, struct('v1', [1 0 0])), 'vcg_construction:lead_vectors');
tc.verifyError(@() vcg_construction(e, {'Vx', 'Vy', 'Vz'}, struct('Vx', [1 0])), 'vcg_construction:lead_vectors');
tc.verifyError(@() vcg_construction(e, {'Vx', 'Vy'}), 'vcg_construction:names');
try
    vcg_construction(e, {'I', 'II', 'aVF'});
catch err
    tc.verifyEqual(err.message, 'the lead vectors of the leads used (I, II) span 2 dimension(s); three independent lead vectors are needed');
end
end

function test_vcg_quasi_orthogonal(tc)
twelve = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
rng(9); e = randn(12, 50);
tc.verifyEqual(vcg_construction(e, twelve, method='quasi_orthogonal'), [e(12, :); e(2, :); -0.5 * e(8, :)], 'AbsTol', 1e-12);
end

function test_vcg_vector_input_is_one_lead(tc)
% a row, and a column with one lead name, are one lead; a column with k names is k leads of one sample
x = 1 : 7;
m = [1; 2; 3];
want = m * x;
tc.verifyEqual(vcg_construction(x, {'I'}, method='matrix', matrix=m, matrix_leads={'I'}), want);
tc.verifyEqual(vcg_construction(x.', {'I'}, method='matrix', matrix=m, matrix_leads={'I'}), want);
tc.verifyEqual(vcg_construction(x.', 'I', method='matrix', matrix=m, matrix_leads={'I'}), want);
tc.verifyEqual(vcg_construction(x, {'I'}, method='matrix', matrix=m, matrix_leads='I'), want); % one name
twelve = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
rng(10); e = randn(12, 50);
v = vcg_construction(e, twelve);
tc.verifyEqual(vcg_construction(e(:, 5), twelve), v(:, 5), 'AbsTol', 1e-12);
end
