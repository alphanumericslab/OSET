function tests = test_review_fixes_generic
% Regression tests of the trivial fixes of the review round in tools/generic, tools/bss and tools/eeg (2026): the
% first a priori covariance of the Kalman notch filters with a scalar P0, the NaN handling and the parameter size
% check of saturation_tanh, the NaN-free default variances of arma_filter_kalman, the output size of bp_filter_dft and
% bp_filter_dft_varlen for an empty band, one-sample records in outlier_filter, vectors of any orientation in
% spatio_temp_innovs_flt_designer, fusion_blue_fit and masked_lag_correlation, one-element Q and P0 in
% tvar_identify_kalman_adaptive, the single-channel check of plv_raw_sig, the plots of more than 9 steps in
% pw_coherence and pw_plv, the NaN angles of column_subspace_angle and the aliased cut-off warning of
% lp_filter_zero_phase (the sca_bp fix is a Python message). Mirrors
% python/tests/unit/test_review_fixes_generic.py.
tests = functiontests(localfunctions);
end

function [x, fs] = notch_signal()
fs = 500;
t = (0 : 399) / fs;
x = sin(2*pi*1.3*t) + 0.5*sin(2*pi*50*t);
end

function check_notch(tc, run)
% a scalar P0 means P0*eye(2): the first a priori covariance was P0*ones(2) (singular)
out_s = cell(1, 6); out_m = cell(1, 6);
[out_s{:}] = run(5);
[out_m{:}] = run(5*eye(2));
tc.verifyEqual(out_s{3}(:, :, 1), 5*eye(2));
for k = 1 : 6
    tc.verifyEqual(out_s{k}, out_m{k}, 'AbsTol', 1e-12, 'RelTol', 1e-12);
end
end

function test_notch_kalman_scalar_p0_first_pbar_identity(tc)
[x, fs] = notch_signal();
check_notch(tc, @(P0) notch_filter_kalman(x, 50, fs, 0.1, 1e-3, 1, 1, [], P0));
end

function test_notch_kalman_ar_scalar_p0_first_pbar_identity(tc)
[x, fs] = notch_signal();
check_notch(tc, @(P0) notch_filter_kalman_ar(x, 50, fs, 0.1, 1e-3, 1, 1, [], P0));
end

function test_notch_adaptive_scalar_p0_first_pbar_identity(tc)
[x, fs] = notch_signal();
check_notch(tc, @(P0) notch_filter_kalman_adaptive(x, 50, fs, 0.1, 1e-3, [], P0));
end

function test_saturation_tanh_nan_stays_in_its_sample(tc)
x = randn(RandStream('mt19937ar', 'Seed', 0), 3, 6);
x(1, 2) = NaN;
expected = false(3, 6);
expected(1, 2) = true;
tc.verifyEqual(isnan(saturation_tanh(x, 2, 'absolute')), expected);
expected = false(3, 6);
expected(1, :) = true; % the NaN channel has a NaN standard deviation
tc.verifyEqual(isnan(saturation_tanh(x, 2)), expected);
% finite channels are unchanged by the NaN of another channel
y = saturation_tanh(x, 2);
tc.verifyEqual(y(2 : 3, :), saturation_tanh(x(2 : 3, :), 2), 'AbsTol', 1e-15);
end

function test_saturation_tanh_absolute_param_size_error(tc)
x = randn(RandStream('mt19937ar', 'Seed', 1), 2, 10);
tc.verifyError(@() saturation_tanh(x, ones(3, 3), 'absolute'), ?MException);
try
    saturation_tanh(x, ones(3, 3), 'absolute');
catch e
    tc.verifySubstring(e.message, 'same number of elements');
end
y = saturation_tanh([x; x], ones(2, 2), 'absolute'); % 4 values for 4 channels
tc.verifyEqual(y, tanh([x; x]), 'AbsTol', 1e-15);
end

function test_arma_filter_kalman_default_q_r_omit_nan(tc)
n = 0 : 499;
y = sin(2*pi*n/50) + 0.1*cos(n*0.37);
y(101 : 111) = NaN;
ws = warning('off', 'all');
cleanup = onCleanup(@() warning(ws));
out = cell(1, 3); ref = cell(1, 3);
[out{:}] = arma_filter_kalman(y, 1, [1 -1.5 0.7], [], [], [], 50);
v = var(y(~isnan(y)));
[ref{:}] = arma_filter_kalman(y, 1, [1 -1.5 0.7], v, v, [], 50);
for k = 1 : 3
    tc.verifyFalse(any(isnan(out{k}(:))));
    tc.verifyEqual(out{k}, ref{k}, 'AbsTol', 1e-12, 'RelTol', 1e-12);
end
end

function test_bp_filter_dft_empty_band_keeps_size(tc)
x = randn(RandStream('mt19937ar', 'Seed', 2), 3, 100);
tc.verifyEqual(bp_filter_dft(x, 0, 0), zeros(3, 100));
tc.verifyEqual(bp_filter_dft_varlen(x, 0, 0, 128), zeros(3, 100));
tc.verifySize(bp_filter_dft(x(1, :), 0, 0), [1 100]);
tc.verifySize(bp_filter_dft_varlen(x(1, :), 0, 0, 128), [1 100]);
end

function test_outlier_filter_one_sample_record_unchanged(tc)
x = (0 : 4)'; % a column: one channel of five samples since v5.1.0
tc.verifySize(outlier_filter(x, 'MEDIAN', 2, 90), [5 1]);
x = 3; % a one-sample record
tc.verifyEqual(outlier_filter(x, 'MEDIAN', 2, 90), x);
tc.verifyError(@() outlier_filter(x, 'MODE', 2, 90), ?MException);
end

function test_spatio_temp_designer_column_is_one_channel(tc)
x = randn(RandStream('mt19937ar', 'Seed', 3), 1, 4000);
params = struct('plot_results', false, 'spatial_filter_type', 'BY_PASS', 'normalize_records', true, ...
    'keep_mean', true, 'spectral_len', 128, 'filter_len', 65, 'smooth_spectrum', true, 'lambda', 100, ...
    'spectral_averaging_method', 'MEDIAN', 'innovation_filter_type', 'LINEAR_PHASE', 'fs', 1);
h_row = spatio_temp_innovs_flt_designer(x, params);
h_col = spatio_temp_innovs_flt_designer(x', params);
tc.verifyEqual(h_col, h_row);
end

function test_tvar_adaptive_one_element_q_p0_are_scalars(tc)
n = 0 : 499;
y = sin(0.3*n) + 0.1*cos(n*1.7);
ref = cell(1, 3); out = cell(1, 3);
[ref{:}] = tvar_identify_kalman_adaptive(y, 2, 1e-4, [], [], 50, [], [], [], 10);
[out{:}] = tvar_identify_kalman_adaptive(y, 2, 1e-4*eye(2), [], [], 50, [], [], [], 10*eye(2));
for k = 1 : 3
    tc.verifyEqual(out{k}, ref{k});
end
end

function test_fusion_blue_fit_vector_one_method(tc)
e = randn(RandStream('mt19937ar', 'Seed', 4), 50, 1);
ref = fusion_blue_fit(e, {'a'});
tc.verifyEqual(fusion_blue_fit(e', {'a'}), ref);
end

function test_masked_lag_correlation_column_is_one_channel(tc)
fs = 250;
x = sin(2*pi*6*(0 : 1999)/fs) + 0.3*randn(RandStream('mt19937ar', 'Seed', 5), 1, 2000);
[c_row, l_row] = masked_lag_correlation(x, fs, 100);
[c_col, l_col] = masked_lag_correlation(x', fs, 100);
tc.verifyEqual(c_col, c_row);
tc.verifyEqual(l_col, l_row);
tc.verifyTrue(all(isfinite(c_col)));
end

function test_plv_raw_sig_single_channel_error(tc)
x = randn(RandStream('mt19937ar', 'Seed', 6), 1, 1000);
tc.verifyError(@() plv_raw_sig('Trad', x, 250, 10), ?MException);
tc.verifyError(@() plv_raw_sig('Trad', x, 250, 10, [], [], []), ?MException);
end

function check_maps_plot(tc, run)
s = RandStream('mt19937ar', 'Seed', 7);
eeg = {randn(s, 3, 3000), randn(s, 3, 3000)};
vis = get(0, 'DefaultFigureVisible');
set(0, 'DefaultFigureVisible', 'off');
ws = warning('off', 'all');
cleanup = onCleanup(@() restore_plot_state(vis, ws));
maps = run(eeg);
tc.verifyLength(maps, 10);
tc.verifyGreaterThanOrEqual(numel(findobj(gcf, 'Type', 'axes')), 10); % 10 contour maps on a 3 x 4 grid
end

function restore_plot_state(vis, ws)
close all
set(0, 'DefaultFigureVisible', vis);
warning(ws);
end

function test_pw_coherence_plot_more_than_nine_steps(tc)
check_maps_plot(tc, @(eeg) pw_coherence(eeg, 100, 15, [12 32], [-5 5], 'plot'));
end

function test_pw_plv_plot_more_than_nine_steps(tc)
check_maps_plot(tc, @(eeg) pw_plv(eeg, 100, 15, [12 32], [-5 5], 2, 'plot'));
end

function test_column_subspace_angle_zero_column_is_nan(tc)
[ang, tmin, tmax, tmean, tmed] = column_subspace_angle([1 0; 0 0], [1; 1]);
tc.verifyEqual(ang(1, 1), 45, 'RelTol', 1e-12);
tc.verifyTrue(isnan(ang(2, 1)));
tc.verifyTrue(all(isnan([tmin tmax tmean tmed])));
% (anti)parallel columns stay real 0 / 180 degrees
a = randn(RandStream('mt19937ar', 'Seed', 8), 5, 1);
tc.verifyEqual(column_subspace_angle(a, [3*a, -2*a]), [0 180], 'AbsTol', 1e-6);
end

function test_lp_filter_zero_phase_alias_warning(tc)
% fc > 0.5 aliases to 1 - fc; warned unless 'free-alias' is true
x = randn(RandStream('mt19937ar', 'Seed', 3), 2, 300);
y_ok = tc.verifyWarningFree(@() lp_filter_zero_phase(x, 0.4));
y_free = tc.verifyWarningFree(@() lp_filter_zero_phase(x, 0.6, 'free-alias', true));
tc.verifyWarningFree(@() lp_filter_zero_phase(x, 0.5));
y_alias = tc.verifyWarning(@() lp_filter_zero_phase(x, 0.6), 'lp_filter_zero_phase:alias');
tc.verifyEqual(y_alias, y_ok, 'AbsTol', 1e-12);
tc.verifyEqual(y_free, y_ok, 'AbsTol', 1e-12);
tc.verifyError(@() lp_filter_zero_phase(x, 0.4, 'bogus', 1), 'lp_filter_zero_phase:options');
end

function test_event_stacker_event_outside_signal(tc)
% an event whose window lies outside the signal: zero row, num_non_zeros 0 (it was negative; Python raised)
[s, nz] = event_stacker(1 : 10, [3 30], [2 2]);
tc.verifyEqual(s, [1 2 3 4 5; 0 0 0 0 0]);
tc.verifyEqual(nz, [5 0]);
[s, nz] = event_stacker(1 : 10, [3 30], 5);
tc.verifyEqual(s(2, :), zeros(1, 5));
tc.verifyEqual(nz(2), 0);
end
