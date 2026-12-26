function tests = test_filters
% Bandpass, lowpass, baseline, median and outlier filters
tests = functiontests(localfunctions);
end

function g = gain(y, ref)
g = std(y(101 : end-100)) / std(ref(101 : end-100));
end

function test_bandpass_passes_in_band_rejects_out_of_band(tc)
n = 0 : 999;
inb = sin(2*pi*0.1*n); outb = sin(2*pi*0.35*n);
filters = {@(x) bp_filter_dft(x, 0.05, 0.15), @(x) bp_filter_dft_varlen(x, 0.05, 0.15, 2048), ...
    @(x) bp_filter_dft_windowed(x, 0.1, 0.1, @rectwin), @(x) bp_filter_complex_ma(x, 0.1, 0.05, 2), ...
    @(x) bp_filter_complex_ma_alt(x, 0.1, 0.05, 2), @(x) 2*real(bp_filter_complex_ma_fixed_tap(x, 0.1, 20)), ...
    @(x) bp_filter_complex_equiripple(x, 0.1, 0.06, 0.8)};
for k = 1 : numel(filters)
    f = filters{k};
    tc.verifyGreaterThan(gain(f(inb), inb), 0.7);
    tc.verifyLessThan(gain(f(outb), outb), 0.1);
end
end

function test_bandpass_shapes_and_validation(tc)
x = randn(3, 256);
tc.verifySize(bp_filter_dft(x, 0.1, 0.2), size(x));
tc.verifyFalse(isreal(bp_filter_complex_ma_fixed_tap(x, 0.1, 5)));
tc.verifyError(@() bp_filter_dft(x, 0.6, 0.6), ?MException);
tc.verifyError(@() bp_filter_dft(x, 0.2, 0.1), ?MException);
end

function test_lowpass_filters(tc)
n = 0 : 999;
inb = sin(2*pi*0.1*n); outb = sin(2*pi*0.35*n);
tc.verifyGreaterThan(gain(lp_filter_zero_phase_2nd(inb, 0.2), inb), 0.95);
tc.verifyLessThan(gain(lp_filter_zero_phase_2nd(outb, 0.05), outb), 0.01);
tc.verifyError(@() lp_filter_zero_phase_2nd(inb, 0), ?MException);
tc.verifyError(@() lp_filter_zero_phase_2nd(inb, 0.5), ?MException);
% zero-phase gain 1/sqrt(2) (-3 dB) at fc, as lp_filter_zero_phase
imp = zeros(1, 4001); imp(2001) = 1;
for fc = [0.02 0.1 0.3]
    g2 = abs(sum(lp_filter_zero_phase_2nd(imp, fc) .* exp(-2i*pi*fc*(0 : 4000))));
    g1 = abs(sum(lp_filter_zero_phase(imp, fc) .* exp(-2i*pi*fc*(0 : 4000))));
    tc.verifyEqual(g2, 1/sqrt(2), 'AbsTol', 1e-6); tc.verifyEqual(g1, 1/sqrt(2), 'AbsTol', 1e-6);
end
[y, a, yh, yb] = lp_filter_kalman(inb + 0.3, 0.2, 100, 100); % no sampling rate: windows of 1/10 of the signal
tc.verifySize(y, size(inb)); tc.verifySize(a, size(inb)); tc.verifySize(yh, size(inb)); tc.verifySize(yb, size(inb));
tc.verifyLessThan(abs(mean(y) - 0.3), 0.05);
end

function test_baseline_estimators(tc)
x = 4 * ones(2, 300);
[b, b1] = baseline_sliding_window_twice(x, 21, 31, 'md');
tc.verifyEqual(b, x, 'AbsTol', 1e-12); tc.verifyEqual(b1, x, 'AbsTol', 1e-12);
tc.verifyEqual(baseline_filter(x, 'BYPASS', struct()), 0 * x);
tc.verifyEqual(baseline_filter(x, 'LP', struct('fc', 1, 'fs', 100)), x, 'AbsTol', 1e-8);
tc.verifyEqual(baseline_filter(x, 'MNMN', struct('wlen1', 5, 'wlen2', 7)), x, 'AbsTol', 1e-8);
tc.verifyEqual(baseline_filter(x, 'TIKHONOV', struct('DiffOrder', 2, 'lambda', 10)), x, 'AbsTol', 1e-8);
tc.verifyError(@() baseline_filter(x, 'BOGUS', struct()), ?MException);
end

function test_conditional_median_and_outlier_filters(tc)
x = sin(linspace(0, 6, 200));
spiky = x; spiky([21 121]) = [10 -10]; spiky(61) = NaN;
[out, smooth] = outlier_filter_median(spiky, 5, 0.5, 0.2);
tc.verifyFalse(isnan(out(61))); tc.verifyLessThan(abs(out([21 121])), 1.5);
tc.verifySize(smooth, size(x));
tc.verifyTrue(issues_warning(@() outlier_filter_median(x, 4, 0.5, 0.2)));
s0 = spiky; s0(61) = 0;
y = outlier_filter(s0, 'MEDIAN', 3, 95);
tc.verifyLessThan(abs(y(21)), 1.5);
tc.verifyError(@() outlier_filter(x, 'MODE', 3, 95), ?MException);
try, outlier_filter(x, 'MODE', 3, 95); tc.verifyFail('no error'); catch err, tc.verifySubstring(err.message, 'Undefined method'); end
end

function test_freq_domain_equalizer_preserves_smooth_spectra(tc)
x = randn(2, 256);
p = struct('half_wlen', 3, 'filtering_perctile', 5, 'outlier_rel_deviation', 1e6);
tc.verifyEqual(freq_domain_equalizer(x, 'MED_MSE', p), x, 'AbsTol', 1e-10);
tc.verifyError(@() freq_domain_equalizer(x, 'MED_MSE', struct('half_wlen', 3)), ?MException);
old = struct('half_wlen', 3, 'filtering_perctile', 5, 'outlier_mse_percentage', 1e6); % deprecated name
tc.verifyWarning(@() freq_domain_equalizer(x, 'MED_MSE', old), 'freq_domain_equalizer:deprecatedField');
ws = warning('off', 'freq_domain_equalizer:deprecatedField');
tc.verifyEqual(freq_domain_equalizer(x, 'MED_MSE', old), freq_domain_equalizer(x, 'MED_MSE', p)); warning(ws);
try, freq_domain_equalizer(x, 'BOGUS', p); tc.verifyFail('no error'); catch err, tc.verifySubstring(err.message, 'Undefined method'); end
end

function test_dft_windowed_band_bins(tc)
% bin k (frequency k/N) at index k + 1; a band reaching DC works
x = zeros(1, 1000); x(1) = 1;
S = abs(fft(bp_filter_dft_windowed(x, 0.1, 0.02, 'hamming')));
nz = find(S(1 : 501) > 1e-12) - 1;
tc.verifyEqual([nz(1) nz(end)], [90 110]);
[~, kmax] = max(S(1 : 501)); tc.verifyEqual(kmax - 1, 100);
y = bp_filter_dft_windowed(randn(2, 1001), 0.01, 0.02, 'hamming');
tc.verifyTrue(isreal(y) && all(isfinite(y(:))));
end

function test_lp_filter_kalman_estimates_keep_the_mean(tc)
% the channel mean is added back to y_hat and y_bar, as to y_smoothed
n = 0 : 999;
x = 5 + 0.1 * sin(2*pi*0.005*n) + 0.05 * sin(2*pi*0.3*n);
[y, ~, yh, yb] = lp_filter_kalman(x, 0.02, 100, 100);
tc.verifyEqual(mean(y), 5, 'AbsTol', 0.02);
tc.verifyEqual(mean(yh), 5, 'AbsTol', 0.02);
tc.verifyEqual(mean(yb), 5, 'AbsTol', 0.02);
end

function test_bp_filter_dft_varlen_pads_and_crops(tc)
% zero-padded to N, filtered, cropped to the signal length; N < T is an error
rng(5);
x = randn(2, 1000);
for N = [1000 1001 2048]
    y = bp_filter_dft_varlen(x, 0.05, 0.25, N);
    y_ref = bp_filter_dft([x, zeros(2, N - 1000)], 0.05, 0.25);
    tc.verifySize(y, size(x));
    tc.verifyEqual(y, y_ref(:, 1 : 1000), 'AbsTol', 1e-12);
end
% all-pass band: only the Nyquist bin of the padded signal is removed (relative error was 1.19)
y = bp_filter_dft_varlen(x(1, :), 0, 0.5, 2048);
tc.verifyLessThan(norm(y - x(1, :)) / norm(x(1, :)), 0.1);
tc.verifyError(@() bp_filter_dft_varlen(x, 0.05, 0.25, 512), 'bp_filter_dft_varlen:N');
end

function test_a_vector_in_any_orientation_is_one_channel(tc)
% audit 07-04 and 07-05 (v5.1.0): a column is one channel, filtered along its length and returned as
% a column (it was returned unfiltered, wrongly filtered or stopped with an obscure error)
n = 0 : 599;
rs = RandStream('mt19937ar', 'Seed', 1);
x = cos(2*pi*0.04*n) + 0.1*randn(rs, 1, 600) + 0.002*n;
eq = struct('half_wlen', 5, 'filtering_perctile', 5, 'outlier_rel_deviation', 10);
calls = {
    'baseline_sliding_window md', 1, @(v) baseline_sliding_window(v, 11, 'md')
    'baseline_sliding_window mn', 1, @(v) baseline_sliding_window(v, 11, 'mn')
    'baseline_sliding_window_twice', 2, @(v) baseline_sliding_window_twice(v, 11, 31, 'md')
    'baseline_filter MDMN', 2, @(v) baseline_filter(v, 'MDMN', struct('wlen1', 11, 'wlen2', 31))
    'baseline_filter MNMN', 1, @(v) baseline_filter(v, 'MNMN', struct('wlen1', 11, 'wlen2', 31))
    'baseline_filter LP', 1, @(v) baseline_filter(v, 'LP', struct('fc', 1, 'fs', 100))
    'baseline_filter TIKHONOV', 1, @(v) baseline_filter(v, 'TIKHONOV', struct('DiffOrder', 2, 'lambda', 50))
    'bp_filter_complex_equiripple', 1, @(v) bp_filter_complex_equiripple(v, 0.04, 0.016, 0.8)
    'bp_filter_complex_ma', 1, @(v) bp_filter_complex_ma(v, 0.04, 0.016, 2)
    'bp_filter_complex_ma_alt', 1, @(v) bp_filter_complex_ma_alt(v, 0.04, 0.016, 2)
    'bp_filter_complex_ma_fixed_tap', 1, @(v) bp_filter_complex_ma_fixed_tap(v, 0.04, 25)
    'bp_filter_dft', 1, @(v) bp_filter_dft(v, 0.03, 0.05)
    'bp_filter_dft_varlen', 1, @(v) bp_filter_dft_varlen(v, 0.03, 0.05, 1024)
    'bp_filter_dft_windowed', 1, @(v) bp_filter_dft_windowed(v, 0.04, 0.016, @hann)
    'freq_domain_equalizer', 1, @(v) freq_domain_equalizer(v, 'MED_MSE', eq)
    'lp_filter_kalman', 4, @(v) lp_filter_kalman(v, 0.01, 50, 50)
    'lp_filter_zero_phase', 1, @(v) lp_filter_zero_phase(v, 0.01)
    'lp_filter_zero_phase_2nd', 1, @(v) lp_filter_zero_phase_2nd(v, 0.01)
    'notch_filter_cls', 1, @(v) notch_filter_cls(v, 0.04, 1e3)
    'outlier_filter', 1, @(v) outlier_filter(v, 'MEDIAN', 5, 5)
    'outlier_filter_median', 2, @(v) outlier_filter_median(v, 5, 0.05, 0.1)
    'saturation_tanh', 1, @(v) saturation_tanh(v, 1)
    };
for i = 1 : size(calls, 1)
    [name, nout, f] = calls{i, :};
    ref = cell(1, nout); col = cell(1, nout);
    [ref{:}] = f(x);
    [col{:}] = f(x(:));
    tc.verifyTrue(any(cellfun(@(r) max(abs(r - x)) > 1e-3, ref)), name); % the filter does something on this record
    for k = 1 : nout
        tc.verifySize(ref{k}, [1 600], name);
        tc.verifySize(col{k}, [600 1], name);
        tc.verifyEqual(col{k}, ref{k}.', 'RelTol', 1e-12, 'AbsTol', 1e-12, name);
    end
end
end

function test_bp_filter_complex_equiripple_deviations_are_inputs(tc)
% audit 07-08 (v5.1.0): the gain at fc is 1 within the stopband deviation of the prototype (the
% mirror path leaks): 0.99 to 1.06 with the default 0.1, within 1 % with 0.001
t = 0 : 7999; m = 3001 : 5000;
fcs = [0.02 0.04 0.1 0.25];
g = zeros(2, 4);
devs = {[], 0.001};
for d = 1 : 2
    for i = 1 : 4
        x = cos(2*pi*fcs(i)*t);
        y = bp_filter_complex_equiripple(x, fcs(i), 0.016, 0.8, [], devs{d});
        g(d, i) = sqrt(mean(y(m).^2)/mean(x(m).^2));
    end
end
tc.verifyLessThan(abs(g(1, :) - 1), 0.07);
tc.verifyLessThan(abs(g(2, :) - 1), 0.01);
tc.verifyGreaterThan(abs(g(1, 4) - 1), 0.03); % the default is not a unit gain
% the defaults are the former fixed values
x = cos(2*pi*0.04*(0 : 599)) + 0.002*(0 : 599);
tc.verifyEqual(bp_filter_complex_equiripple(x, 0.04, 0.016, 0.8), bp_filter_complex_equiripple(x, 0.04, 0.016, 0.8, 0.001, 0.1));
for bad = {{0, 0.1}, {0.001, -1}, {[0.1 0.2], 0.1}}
    tc.verifyError(@() bp_filter_complex_equiripple(x, 0.04, 0.016, 0.8, bad{1}{:}), 'bp_filter_complex_equiripple:dev');
end
end
