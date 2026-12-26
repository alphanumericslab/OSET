function tests = test_misc
% Small utilities
tests = functiontests(localfunctions);
end

function test_amp_seq_to_stm(tc)
tc.verifyEqual(amp_seq_to_stm(mod(0 : 9, 2)), [0 4; 4 0]);
tc.verifyError(@() amp_seq_to_stm([1 2]), ?MException);
tc.verifyError(@() amp_seq_to_stm(ones(3)), ?MException);
end

function test_markov_chain_frequencies(tc)
rng(0);
stm = [0.9 0.1; 0.5 0.5];
s = 1; visits = zeros(1, 2);
for k = 1 : 20000
    s = markov_model_next_state_gen(stm, s);
    visits(s) = visits(s) + 1;
end
tc.verifyEqual(visits / sum(visits), [5/6 1/6], 'AbsTol', 0.02);
% 2026: rows that sum to 1 only up to rounding (cumsum(0.1*ones(1, 10)) ends below 1) always give a state
s = 1;
for k = 1 : 2000
    s = markov_model_next_state_gen(0.1 * ones(10), s);
end
tc.verifyTrue(s >= 1 && s <= 10);
% rows that do not sum to 1: clear error (the output was unassigned)
try
    markov_model_next_state_gen(zeros(2), 1); msg = '';
catch err
    msg = err.message;
end
tc.verifyEqual(msg, 'STM rows must sum to 1');
end

function test_quantizer_and_binary(tc)
[q, g, b] = approximate_quantizer([1 3 5], 'max', 'mean');
tc.verifyEqual(q, [-1 0 1]); tc.verifyEqual([g b], [2 3]);
[s, e, m] = double_to_binary([-6; 0.75], 'double');
tc.verifyEqual(s(:)', [-1 1]); tc.verifyEqual(e(:)', [2 -1]); tc.verifyEqual(m(:)', [0.5 0.5]);
[s, e, m] = double_to_binary(single(-6), 'single');
tc.verifyEqual([s e m], [-1 2 0.5]);
tc.verifyError(@() double_to_binary(1, 'half'), ?MException);
% 2026: x is converted to the class given by dtype (help example 2: a double x with 'single')
[s, e, m] = double_to_binary(2.71828, 'single');
[s1, e1, m1] = double_to_binary(single(2.71828), 'single');
tc.verifyEqual([s e m], [s1 e1 m1]); tc.verifyEqual([s e], [1 1]); tc.verifyEqual(m, 0.35914, 'AbsTol', 1e-6);
[s, e, m] = double_to_binary(single([-6 0.75]), 'double'); % errored (single x with 'double')
tc.verifyEqual([s e m], [-1 2 0.5; 1 -1 0.5]);
[s, e, m] = double_to_binary([-6 0.75], 'single'); % row vector, double class
tc.verifyEqual([s e m], [-1 2 0.5; 1 -1 0.5]);
end

function test_mround(tc)
% halves away from zero, as round (the Python mround's reference)
x = [-2.5 -1.5 -0.5 0.5 1.5 2.5 0.49999999999999994 2^52+1 -0.4 NaN Inf -Inf];
y = mround(x);
tc.verifyEqual(y, round(x));
tc.verifyEqual(y(1 : 8), [-3 -2 -1 1 2 3 0 2^52+1]);
tc.verifyTrue(y(9) == 0 && 1 / y(9) < 0); % -0.4 -> -0
tc.verifyEqual(mround(0.05 * 250), 13); % 50 ms at 250 Hz
tc.verifySize(mround([0.5; 1.5]), [2 1]); % orientation kept
end

function test_warping(tc)
tc.verifyEqual(warping_transform(20, 20, 3), eye(20), 'AbsTol', 1e-9);
M = warping_transform([1 5 10], [1 7 14], 1);
x = ((0 : 9).^2)';
y = M * x;
tc.verifyEqual(y([1 7 14]), x([1 5 10]), 'AbsTol', 1e-12);
tc.verifyEqual(sum(M, 2), ones(14, 1), 'AbsTol', 1e-12);
tc.verifyError(@() warping_transform([1 5], [1 7 14], 1), ?MException);
tc.verifyEqual(linear_warp(0 : 3, 7), linspace(0, 3, 7), 'AbsTol', 1e-14);
tc.verifySize(linear_warp(ones(4, 5), [8 3]), [8 3]);
tc.verifySize(linear_warp((0 : 3)', 7), [1 7]); % documented: a row for row and column vectors
tc.verifyTrue(all(isnan(linear_warp(0 : 3, 1)))); tc.verifyError(@() linear_warp(5, 3), ?MException); % item 113
end

function test_warping_transform_local_coordinates(tc)
% the weights are computed in local coordinates; with absolute indexes
% the rows summed to 1 only within 1.4e-7 (order 4), 1.6e-6 (order 6), 1.3e-5 (order 8). The
% last row is excluded (accumulated round-off of t, documented)
orders = [2 4 6 8]; tols = [1e-14 1e-13 1e-12 1e-11];
for k = 1 : numel(orders)
    M = warping_transform(1000, 1371, orders(k));
    s = sum(M, 2);
    tc.verifyLessThan(max(abs(s(1 : end - 1) - 1)), tols(k));
end
% the weights still interpolate a polynomial of degree order exactly (away from the borders,
% where linear interpolation is used)
M = warping_transform(200, 333, 4);
x = ((1 : 200)'/200).^3;
t = 1 + (0 : 332)' * (199/332);
y = M * x;
tc.verifyEqual(y(6 : end - 5), (t(6 : end - 5)/200).^3, 'AbsTol', 1e-12);
end

function test_spectral_tools(tc)
fs = 500; t = (0 : 1999) / fs;
x = sin(2*pi*50*t) + 0.01 * randn(1, 2000);
r = relative_spectral_power(x, fs, [50 120], 30);
tc.verifyGreaterThan(r(1), 0.9); tc.verifyLessThan(r(2), 0.05);
% all eight square-law terms; mean and range over the interior (no 2|f - f0| bias)
n = 0 : 19999;
f_true = [50.3 51 55]; mean_ref = [-0.2981 -0.9981 -4.9970];
for k = 1 : 3
    d = ifm_correlator(sin(2*pi*f_true(k)/1000*n), 50/1000, 5/1000, 3);
    d = d(2001 : end-2000) * 1000; % deviation f0 - f in Hz
    tc.verifyLessThan(abs(mean(d) - mean_ref(k)), 1e-3);
    tc.verifyLessThan(max(abs(d - mean_ref(k))), 0.005); % range about mean_ref +- 0.004
end
[A, f0] = instantaneous_signal_params(x, fs, 101, ones(1, 101), 0);
tc.verifyLessThan(abs(median(f0(201 : end)) - 50), 10); tc.verifySize(A, size(x));
% real cube root of the frequency skewness in both modes (negative third moment)
x2 = sin(2*pi*200*t) + 0.3*sin(2*pi*25*t);
[~, ~, ~, c] = instantaneous_signal_params(x2, fs, 101, ones(1, 101), 0, 0);
[~, ~, ~, nc] = instantaneous_signal_params(x2, fs, 101, ones(1, 101), 0, 1);
tc.verifyTrue(isreal(nc)); tc.verifyTrue(all(nc(51 : end-50) < 0));
tc.verifyEqual(nc(51 : end-50), c(101 : end), 'RelTol', 1e-12); % same windows, shifted by floor(wlen/2)
end

function test_instantaneous_signal_params_odd_window_and_flag(tc)
% DFT bin frequencies k*fs/wlen, right for odd window lengths too: a sine on bin 10
% gives f0 = 10*fs/wlen (for wlen = 101 it gave 10*(fs/2)/51 = 98.04 Hz instead of 99.01 Hz)
fs = 1000.5; t = (0 : 999) / fs;
for wlen = [100 101]
    f_bin = 10 * fs / wlen;
    x = sin(2*pi*f_bin*t);
    for flag = [0 1]
        [~, f0] = instantaneous_signal_params(x, fs, wlen, ones(1, wlen), 0, flag);
        tc.verifyEqual(f0(f0 > 0), f_bin + 0 * f0(f0 > 0), 'RelTol', 1e-9);
    end
end
x = sin(2*pi*100*t);
% a flag other than 0 or 1 is an error (it returned zeros)
tc.verifyError(@() instantaneous_signal_params(x, fs, 101, ones(1, 101), 0, 2), ...
    'instantaneous_signal_params:flag');
end

function test_misc_numeric(tc)
tc.verifyEqual(mean_percentile((1 : 100)', 0, 100), 50.5, 'AbsTol', 1e-12);
tc.verifyEqual(mean_percentile([3 1 2 100], 10, 90), [3 1 2 100]); % a row: one dataset per sample, unchanged
tc.verifyError(@() mean_percentile(ones(3, 1), 50, 10), ?MException);
[e, n] = adaptive_filter_lms_multi_lag(0.1 * randn(1, 200), 2, 4, 5, 0.01);
tc.verifySize(e, [200 3]); tc.verifySize(n, [200 3]);
end

function test_spatio_temp_innovs_flt_designer_shapes_white_noise(tc)
rng(3);
x = filter(1, [1 -0.9], randn(2, 8000), [], 2);
params = struct('spatial_filter_type', 'BY_PASS', 'normalize_records', true, ...
    'keep_mean', true, 'spectral_len', 128, 'filter_len', 128, 'smooth_spectrum', false, ...
    'spectral_averaging_method', 'MEDIAN', 'innovation_filter_type', 'LINEAR_PHASE', ...
    'plot_results', false, 'fs', 1);
[h, A, S_mean, S_median, S_max, S_min] = spatio_temp_innovs_flt_designer( ...
    {x(:, 1:4000), x(:, 4001:end)}, params);
tc.verifyEqual(numel(h), 2);
tc.verifyEqual(numel(h{1}), 128);
tc.verifyEqual(A, eye(2));
tc.verifyTrue(all(S_min(:) <= S_median(:)) && all(S_median(:) <= S_max(:)));
tc.verifyGreaterThan(S_mean(1, 1), 10 * S_mean(1, 65));
tc.verifyError(@() spatio_temp_innovs_flt_designer({x, x(1, :)}, params), ?MException);
end

function test_spatio_temp_innovs_flt_designer_central_taps(tc)
% the central filter_len taps of the spectral_len-point impulse response,
% symmetric; for an even filter_len the unpaired first tap is zero (no cos(w/2) factor)
rng(4);
x = filter(1, [1 -0.5], randn(1, 6000));
params = struct('spatial_filter_type', 'BY_PASS', 'normalize_records', true, ...
    'keep_mean', true, 'spectral_len', 129, 'smooth_spectrum', false, ...
    'spectral_averaging_method', 'MEDIAN', 'innovation_filter_type', 'LINEAR_PHASE', ...
    'plot_results', false, 'fs', 1);
for filter_len = [129 65 64 200 201]
    params.filter_len = filter_len;
    [h, ~, ~, S_median] = spatio_temp_innovs_flt_designer(x, params);
    h_full = fftshift(real(ifft(sqrt(2 * pi * S_median))));  % lags -64..64
    h_full = (h_full + h_full(end:-1:1)) / 2;
    K = floor((filter_len - 1) / 2);
    expected = [zeros(1, max(K - 64, 0)), h_full(65 - min(K, 64) : 65 + min(K, 64)), zeros(1, max(K - 64, 0))];
    if mod(filter_len, 2) == 0
        expected = [0, expected]; %#ok<AGROW>
    end
    tc.verifySize(h{1}, [1 filter_len]);
    tc.verifyEqual(h{1}, expected, 'AbsTol', 1e-14);
end
% even filter_len: no null at fs/2 (the flip-average of lags l and -l - 1 gave cos(w/2))
params.filter_len = 64;
h = spatio_temp_innovs_flt_designer(x, params);
tc.verifyGreaterThan(abs(sum(h{1} .* (-1).^(0 : 63))), 0.1);
end

function test_spatio_temp_innovs_flt_designer_no_plot_by_default(tc)
% plot_results defaults to false (no figure unless requested)
rng(5);
x = filter(1, [1 -0.5], randn(1, 4000));
params = struct('spatial_filter_type', 'BY_PASS', 'normalize_records', true, ...
    'keep_mean', true, 'spectral_len', 64, 'filter_len', 65, 'smooth_spectrum', false, ...
    'spectral_averaging_method', 'MEDIAN', 'innovation_filter_type', 'LINEAR_PHASE', 'fs', 1);
figs_before = numel(findall(groot, 'Type', 'figure'));
h = spatio_temp_innovs_flt_designer(x, params);
tc.verifyEqual(numel(findall(groot, 'Type', 'figure')), figs_before);
params.plot_results = false;
tc.verifyEqual(spatio_temp_innovs_flt_designer(x, params), h);
% fs has no default: required with plot_results (the plots are its only use)
params.plot_results = true;
tc.verifyError(@() spatio_temp_innovs_flt_designer(x, rmfield(params, 'fs')), 'spatio_temp_innovs_flt_designer:fs');
tc.verifyEqual(spatio_temp_innovs_flt_designer(x, rmfield(setfield(params, 'plot_results', false), 'fs')), h); %#ok<SFLD>
end

function test_relative_spectral_power_reads_a_vector_in_any_orientation(tc)
% v5.1.0: a column vector is one channel, as a row; it was read as N channels of one sample
fs = 500; t = (0 : 1999) / fs;
x = sin(2*pi*50*t) + 0.1 * sin(2*pi*7*t);
ref = relative_spectral_power(x, fs, [50 120], 30);
tc.verifySize(ref, [1 2]);
tc.verifyEqual(relative_spectral_power(x.', fs, [50 120], 30), ref);
two = relative_spectral_power([x; 2 * x], fs, [50 120], 30); % channels x samples is unchanged
tc.verifySize(two, [2 2]);
tc.verifyEqual(two(2, :), ref, 'RelTol', 1e-12);
end
