function tests = test_review_fixes_ecg_a
% Regression tests of the trivial fixes of the review round in tools/ecg (2026, batch ecg-a): the guard
% clipping of ecg_den_seg_wise_smoother and the sample count of ecg_den_wavelet with more channels than samples,
% single-lead orientation in ecg_polarity, unknown dist in findknots,
% 3 x K parameter matrices in gaus_fit and gaus_grad, column kernel parameters in the stochastic ECG/VCG
% generators, missing points in the morphology level_at, a flat extent in pace_spike_remove and short records in
% find_in_phase_samples and synchronous_phase_samples. The MATLAB semantics test documents the behaviour that
% the Python LSIM helpers reproduce. The export_name fix of ecg_beat_fitter_gmm_gui needs the interactive Export
% button and is not tested here. Mirrors python/tests/unit/test_review_fixes_ecg_a.py.
tests = functiontests(localfunctions);
end

function [alpha, b, theta] = kernels()
% Kernel parameters of the generator tests (P, Q, R, S, T), as rows
alpha = [1.2 -5 30 -7.5 0.75];
b = [0.25 0.1 0.1 0.1 0.4];
theta = [-pi/3 -pi/12 0 pi/12 pi/2];
end

function test_matlab_semantics_empty_operands(tc)
% The empty results that the Python helpers rng and mx/mn reproduce
tc.verifyEmpty([]:5);
tc.verifyEmpty(1:[]);
tc.verifyTrue(isnan(NaN:5));
tc.verifyEmpty(max([], 3));
tc.verifyEmpty(min(3, []));
tc.verifyEqual(max(max(2, NaN), 5), 5);
end

function test_seg_wise_smoother_more_channels_than_samples(tc)
x = randn(40, 30);
[y, y1] = ecg_den_seg_wise_smoother(x, 2, 10, 1.0);
tc.verifySize(y, [40 30]);
tc.verifySize(y1, [40 30]);
% each channel is smoothed independently: the first channel alone gives the same result
y_one = ecg_den_seg_wise_smoother(x(1, :), 2, 10, 1.0);
tc.verifyEqual(y(1, :), y_one, 'AbsTol', 1e-10);
end

function test_wavelet_more_channels_than_samples(tc)
x = randn(40, 30);
params = struct('WLEVELS', 2, 'WNAME', {{'db2'}});
[y_med, y_mean] = ecg_den_wavelet(x, params);
tc.verifySize(y_med, [40 30]);
tc.verifySize(y_mean, [40 30]);
end

function x = spiky(fs, sgn)
n = 5000;
k = 0 : n - 1;
x = double(mod(k, 400) == 100);
x = filter(ones(1, 10) / 10, 1, x);
x = sgn * x + 0.01 * cos(2*pi*0.3*k/fs);
end

function test_polarity_single_lead_one_value(tc)
fs = 500;
for sgn = [1, -1]
    x = spiky(fs, sgn);
    p_row = ecg_polarity(x, fs);
    p_col = ecg_polarity(x', fs);
    tc.verifySize(p_col, [1 1]);
    tc.verifyEqual(p_col, p_row);
    tc.verifyEqual(p_row, sgn > 0);
end
end

function test_findknots_unknown_dist_raises(tc)
x = sin(linspace(0, 6, 100));
tc.verifyError(@() findknots(x, 5, 'euclidean'), ?MException);
tc.verifyEqual(findknots(x, 5), findknots(x, 5, 'Value'));
tc.verifyEqual(findknots(x, 5, []), findknots(x, 5));
findknots(x, 5, 'Euclidean');
end

function test_findknots_default_is_unit_independent(tc)
% the default value distance gives the same knots in mV, V and uV (and with an added line); on a
% beat in mV it equals the Euclidean distance, which in uV picks other knots
t = (0 : 399)' / 500;
x = gaus_val(t, [0.1 0.02 0.2 1 0.01 0.35 0.3 0.04 0.6]);
x = x(:);
for n = [5 7 9]
    k = findknots(x, n);
    tc.verifyEqual(findknots(1e-3 * x, n), k);
    tc.verifyEqual(findknots(1e3 * x, n), k);
    tc.verifyEqual(findknots(x + 0.5 + 2 * t, n), k);
    tc.verifyEqual(findknots(x, n, 'Euclidean'), k);
end
tc.verifyEqual(findknots(x, 9)', [1 161 167 176 186 192 256 301 400]);
tc.verifyNotEqual(findknots(1e3 * x, 9, 'Euclidean'), findknots(x, 9, 'Euclidean'));
end

function test_gaus_grad_matrix_parameters_column_wise(tc)
t = (0 : 399) / 500;
P = [0.1 1.0; 0.02 0.01; 0.2 0.35];
tc.verifyEqual(gaus_grad(t, P), gaus_grad(t, P(:)'), 'AbsTol', 1e-12);
end

function test_gaus_fit_matrix_prior_mean_column_wise(tc)
t = (0 : 399) / 500;
P = [0.1 1.0; 0.02 0.01; 0.2 0.35];
x = gaus_val(t, P);
cov = eye(6) * 1e-4;
p_mat = gaus_fit(t, x, P * 1.1, [], [], P, cov, 0.01);
p_vec = gaus_fit(t, x, P * 1.1, [], [], P(:)', cov, 0.01);
tc.verifyEqual(p_mat(:), p_vec(:), 'AbsTol', 1e-10);
end

function test_ecg_generators_column_parameters(tc)
[alpha, b, theta] = kernels();
rng(1);
e_row = ecg_gen_stochastic(2000, 500, 1.2, 0.1, alpha, 0.1, b, 0.1, theta, 0.1, -pi);
rng(1);
e_col = ecg_gen_stochastic(2000, 500, 1.2, 0.1, alpha', 0.1, b', 0.1, theta', 0.1, -pi);
tc.verifyEqual(e_col, e_row, 'AbsTol', 1e-12);
q = struct('f', 1.2, 'f_deviations', 0.1, 'alpha', alpha, 'delta_alpha', 0.1, 'b', b, 'delta_b', 0.1, ...
    'theta', theta, 'delta_theta', 0.1, 'randomize_start', false, 'T_onset', 0.1, 'T_offset', 0.4, ...
    'STM', [0.1 0.9; 0.9 0.1], 'TWA_fluct_factor', 0.2, 'state0', 1);
qc = q;
qc.alpha = alpha';
qc.b = b';
qc.theta = theta';
gens = {@(p) ecg_gen_warping(2000, 500, p, 200, 2), @(p) ecg_gen_inv_t_wave(2000, 500, p, 200, 2, 1), ...
    @(p) ecg_gen_twa(2000, 500, p, 200, 2, 1)};
for k = 1 : numel(gens)
    rng(1);
    e_row = gens{k}(q);
    rng(1);
    e_col = gens{k}(qc);
    tc.verifyEqual(e_col, e_row, 'AbsTol', 1e-12);
end
end

function test_vcg_stochastic_column_parameters(tc)
[alpha, b, theta] = kernels();
for c = 'xyz'
    A.(c) = alpha; B.(c) = b; T.(c) = theta;
    Ac.(c) = alpha'; Bc.(c) = b'; Tc.(c) = theta';
end
rng(1);
v_row = vcg_gen_stochastic(2000, 500, 1.2, 0.1, A, 0.1, B, 0.1, T, 0.1, -pi);
rng(1);
v_col = vcg_gen_stochastic(2000, 500, 1.2, 0.1, Ac, 0.1, Bc, 0.1, Tc, 0.1, -pi);
for c = 'xyz'
    tc.verifyEqual(v_col.(c), v_row.(c), 'AbsTol', 1e-12);
end
end

function test_level_at_missing_point_is_nan(tc)
% level_at is private to tools/ecg/morphology: call it from its folder
old = cd(fullfile(fileparts(which('qrs_wave_segments')), 'private'));
tc.addTeardown(@() cd(old));
x = 0 : 9;
tc.verifyTrue(isnan(level_at(x, NaN, 500, 10)));
tc.verifyTrue(isnan(level_at(x, [], 500, 10)));
tc.verifyEqual(level_at(x, 5, 500, 2), 4, 'AbsTol', 1e-12);
end

function test_pace_spike_remove_flat_extent(tc)
x = (0 : 49).^2;
tc.verifyEqual(pace_spike_remove(x, 21, 500, extent=[21 22]), ...
    pace_spike_remove(x, 21, 500, extent=[21; 22]));
tc.verifyEqual(pace_spike_remove(x, [], 500, extent=[11 12 31 33]), ...
    pace_spike_remove(x, [], 500, extent=[11 31; 12 33]));
end

function test_phase_samples_short_record_empty(tc)
peaks = zeros(1, 120);
peaks([6 96 101]) = 1;
phase = phase_calculator(peaks);
[T0, T1] = find_in_phase_samples(peaks, phase);
tc.verifyEmpty(T0);
tc.verifyEmpty(T1);
[T0, T1] = synchronous_phase_samples(peaks, phase);
tc.verifyEmpty(T0);
tc.verifyEmpty(T1);
end
