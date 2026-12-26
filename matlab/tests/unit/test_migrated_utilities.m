function tests = test_migrated_utilities
% Utilities migrated in 2026: coordinates, event cancellation, instantaneous correlation, heart rate
% helpers, phase-matched samples, peak detectors, block-wise smoothers, deflation, HTML report and
% the deprecated names
tests = functiontests(localfunctions);
end

function setupOnce(tc)
fs = 1000; n = 8*fs; R = 400 : 800 : n - 300; i = 1 : n; x = zeros(1, n);
for r = R, x = x + exp(-((i - r)/10).^2) - 0.2*exp(-((i - r - 250)/60).^2); end
rng(0); x = x + 0.01*randn(1, n);
pk = zeros(1, n); pk(R) = 1;
tc.TestData = struct('x', x, 'R', R, 'pk', pk, 'fs', fs);
tc.TestData.w = warning('off', 'all');
end

function teardownOnce(tc)
warning(tc.TestData.w);
end

function test_cartesian_spherical_round_trip(tc)
rng(1); v = randn(7, 4);
tc.verifyEqual(cartesian_spherical_transform(cartesian_spherical_transform(v, 'CARTtoSPHR'), 'SPHRtoCART'), v, 'AbsTol', 1e-12);
tc.verifyEqual(cartesian_spherical_transform([1; 1; sqrt(2)], 'CARTtoSPHR-ISO'), [2; pi/4; pi/4], 'AbsTol', 1e-12);
end

function test_event_canceller_and_correlation(tc)
d = tc.TestData;
y = event_canceller(d.x, exp(-((-30 : 30)/10).^2), d.R);
tc.verifyLessThan(max(abs(y(d.R))), 0.1);
r = instantaneous_correlation(1 : 10, [0 2]);
tc.verifyEqual(r(:, 1), ((1 : 10).^2)');
tc.verifyEqual(r(5, 2), 4*6);
end

function test_heart_rate_helpers(tc)
d = tc.TestData;
tc.verifyEqual(hr_from_peaks(d.pk, d.fs, 0, 'median'), 75);
hr = 75*ones(1, 20); hr(6) = 150;
tc.verifyEqual(hr_smoother(hr, 20, 2), 75*ones(1, 20));
y = hr_smoother_conditional(hr, 20, 2, 'nan'); tc.verifyTrue(isnan(y(6)));
end

function test_in_phase_samples_are_one_beat_apart(tc)
d = tc.TestData;
[T0, T1] = find_in_phase_samples(d.pk, phase_calculator(d.pk));
tc.verifyEqual(median(T1(1000 : 2000) - T0(1000 : 2000)), 800);
end

function test_peak_detectors(tc)
d = tc.TestData;
pk = peak_det_top_local_maxima(d.x, 300, 3);
tc.verifyEqual(sum(pk), 3); tc.verifyLessThanOrEqual(min(abs(find(pk) - d.R), [], 2), 2);
tc.verifyLessThanOrEqual(sum(peak_det_top_local_maxima(d.x, 300, 100)), numel(d.R) + 2);
rr = peak_det_matched_filter_segment(d.x, d.R(3) - 40, d.R(3) + 40, 'median', 30, 5, 50, 1.25, d.fs, 0);
tc.verifyEqual(median(rr), 800, 'AbsTol', 2);
[~, ~, pc] = peak_det_two_stage_matched_filter(d.x, d.x(d.R(3) - 40 : d.R(3) + 40), d.x(d.R(3) - 10 : d.R(3) + 10), 'median', 30, 10, 5, 50, 1.25, d.fs, 0);
tc.verifyEqual(median(diff(pc)), 800, 'AbsTol', 2);
[rr1, ~, i1] = MFPeakDetector2(d.x, d.x(d.R(3) - 40 : d.R(3) + 40), 'median', 30, 5, 50, 1.25, d.fs, 0);
[rr2, ~, i2] = peak_det_matched_filter_pwr_env(d.x, d.x(d.R(3) - 40 : d.R(3) + 40), 'median', 30, 5, 50, 1.25, d.fs);
tc.verifyEqual({rr1, i1}, {rr2, i2});
end

function test_block_wise_smoothers(tc)
t = (0 : 2999)/1000; s = sin(2*pi*3*t); rng(2); x = s + 0.1*randn(size(t));
[~, y2] = ecg_den_seg_wise_smoother_adaptive(x, 100, 0, 2, 300);
tc.verifyLessThan(std(y2 - s), std(x - s));
[~, s2, s3] = ecg_den_seg_wise_smoother_filtfilt(x, 100, 0, 2, 300);
tc.verifyLessThan(std(s2 - s), std(x - s)); tc.verifyLessThan(std(s3 - s2), 0.05);
end

function test_periodic_deflation(tc)
d = tc.TestData; rng(3); n = numel(d.x);
mix = [d.x + 0.1*randn(1, n); 0.5*d.x + 0.1*randn(1, n); 0.1*randn(1, n)];
[T0, T1] = synchronous_phase_samples(d.pk);
[y, crit] = deflation_pica_den_wden(mix, 1, 1, T0, T1, 'rigrsure', 's', 'mln', 4, 'coif5');
tc.verifySize(y, size(mix)); tc.verifyGreaterThan(crit(1), 0.3);
y = deflation_pica_den_kf(mix, 1, d.pk, 250, 1, d.fs, 'auto', 0.5, 3); % EKS windows (s)
tc.verifyLessThan(std(y(1, :)), 0.7*std(mix(1, :)));
y = deflation_pica_den_kf(mix, 1, d.pk, 250, 1, d.fs, struct('init_phases', 'extrema'), 0.5, 3);
tc.verifyLessThan(std(y(1, :)), 0.7*std(mix(1, :))); % non-interactive fit from given phases
tc.verifyError(@() deflation_pica_den_kf(mix, 1, d.pk, 250, 1, d.fs, 'bogus', 0.5, 3), ?MException);
end

function test_html_generator_and_deprecated_class(tc)
f = tempname; mkdir(f);
rep = html_generator(f, 'r.html', 'Results', 'QT analysis');
rep.add_table('QT');
rep.add_table_row({'Lead', 'QT'}, {'H', 'H'}, false);
rep.add_table_row({'II', '402'}, {'D', 'D'}, true);
rep.close();
txt = fileread(fullfile(f, 'r.html'));
tc.verifyTrue(contains(txt, '<h1>QT analysis</h1>') && contains(txt, '<td> 402') && endsWith(strtrim(txt), '</html>'));
tc.verifyTrue(contains(txt, 'width: 750px;') && ~contains(txt, '750%')); % table width in pixels (legacy CSS had 750%)
tc.verifyError(@() rep.add_table('closed'), ?MException);
old = HTMLGenerator([f filesep], 'o.html', 'T', 'H');
old.AddTableHTML('cap'); old.AddTableRowHTML({'a'}, {'D'}, true);
delete(old);
tc.verifyTrue(contains(fileread(fullfile(f, 'o.html')), '<td> a'));
rmdir(f, 's');
end

function test_data_scaling_quantization(tc)
n = 0 : 999;
x = [sin(n/20); 5 + 0.1*cos(n/7)];
p = struct('quant_bits', 12, 'plot_mode', 'noplots', 'remove_mean', true);
[q, bias, gains, max_amp, snr, ~, levs] = data_scaling_quantization(x, 'max_scale', p);
tc.verifyClass(q, 'int16'); tc.verifyEqual(max_amp, 2047); tc.verifyEqual(double(max(abs(q(:)))), 2047);
tc.verifyEqual(bias' + double(q)./gains', x, 'AbsTol', 1e-3);
tc.verifyTrue(all(snr > 60) && all(levs > 100));
p.clip_level = 0.5;
q = data_scaling_quantization(x, 'clip', p);
tc.verifyEqual(double(max(abs(q(1, :)))), 2047); % both polarities clipped at the full range
p.quant_bits = 65;
tc.verifyError(@() data_scaling_quantization(x, 'max_scale', p), ?MException);
end

function test_data_scaling_quantization_bit_widths_and_reserved_code(tc)
% Every supported width (2 to 54) reaches both endpoints +/- (2^(b-1) - 1) exactly and never the reserved missing
% code -2^(b-1); 1 bit and 55 to 64 bits are rejected (pre-release review, item 16; as the Python test).
p = struct('plot_mode', 'noplots', 'remove_mean', false);
for b = 2 : 54
    p.quant_bits = b;
    [q, ~, ~, max_amp] = data_scaling_quantization([-1 0 1], 'max_scale', p);
    limit = bitshift(int64(1), b - 1) - 1;
    tc.verifyEqual(max_amp, double(limit), sprintf('max_amp at %d bits', b));
    tc.verifyEqual(int64(q), [-limit, 0, limit], sprintf('endpoints at %d bits', b));
    rs = RandStream('mt19937ar', 'Seed', b);
    pc = p; pc.clip_level = 1;
    q = data_scaling_quantization(randn(rs, 1, 500), 'clip', pc);
    tc.verifyTrue(all(int64(q) >= -limit & int64(q) <= limit), sprintf('codes within range at %d bits', b));
end
for b = {1, 55, 64, 65, 0, 2.5, true, NaN}
    p.quant_bits = b{1};
    tc.verifyError(@() data_scaling_quantization([-1 1], 'max_scale', p), 'data_scaling_quantization:quant_bits');
end
end

function test_data_scaling_quantization_vector_orientation(tc)
% A row and a column are one channel, returned as a 1 x samples row, with and without mean removal.
x = [1 2 3 -0.5];
for remove_mean = [false true]
    p = struct('quant_bits', 16, 'plot_mode', 'noplots', 'remove_mean', remove_mean);
    ref = cell(1, 7); col = cell(1, 7);
    [ref{:}] = data_scaling_quantization(x, 'max_scale', p);
    [col{:}] = data_scaling_quantization(x(:), 'max_scale', p);
    tc.verifySize(ref{1}, [1 4]);
    tc.verifySize(ref{3}, [1 1]);
    tc.verifyEqual(col, ref);
    x_hat = ref{2}(:) + double(ref{1}) ./ ref{3}(:);   % the reconstruction of the manual
    tc.verifyEqual(x_hat, x, 'AbsTol', 1 / ref{3});
end
end

function test_hr_smoother_conditional_column_input(tc)
% a column input works and gives the column of the row result
hr = 75*ones(1, 20); hr(6) = 150;
tc.verifyEqual(hr_smoother_conditional(hr', 20, 2), hr_smoother_conditional(hr, 20, 2)');
end

function test_data_scaling_quantization_missing_samples(tc)
% audit X-02 / TODO T12 (v5.1.0): a NaN sample is written as the reserved missing code and left out
% of the bias, the limiter, the gain and the SNRs (one NaN made the gain NaN and erased the
% channel); +/-Inf are written as +/- max_amp
x = [0 1 -1 0.5 -0.25 0.75];
xn = [0 1 NaN -1 0.5 Inf -0.25 -Inf 0.75];
keep = isfinite(xn);
for method = {'max_scale', 'tanh_sat', 'clip'}
    for remove_mean = [false true]
        p = struct('quant_bits', 16, 'k_sigma_sat', 3, 'clip_level', 0.8, 'plot_mode', 'noplots', 'remove_mean', remove_mean);
        ref = cell(1, 7); out = cell(1, 7);
        [ref{:}] = data_scaling_quantization(x, method{1}, p);
        [out{:}] = tc.verifyWarningFree(@() data_scaling_quantization(xn, method{1}, p));
        q = out{1};
        tc.verifyEqual(q(keep), ref{1});
        tc.verifyEqual(q([3 6 8]), int16([-32768 32767 -32767]));
        tc.verifyEqual(out(2 : 7), ref(2 : 7)); % bias, gains, max_amp, snr, snr_med, num_quant_levs
    end
end
p = struct('quant_bits', 16, 'plot_mode', 'noplots', 'remove_mean', false);
[q, ~, gains] = data_scaling_quantization([0 1 NaN -1], 'max_scale', p);
tc.verifyEqual(q, int16([0 32767 -32768 -32767]));
tc.verifyEqual(gains, 32767);
end

function test_data_scaling_quantization_channels_without_finite_samples(tc)
% audit X-02: a missing sample in one channel leaves the other channels unchanged; a channel without
% finite samples has a zero bias, a NaN gain, NaN SNRs and no quantization level
p = struct('quant_bits', 8, 'k_sigma_sat', 3, 'clip_level', 1, 'plot_mode', 'noplots', 'remove_mean', true);
x = [NaN NaN Inf -Inf; 0 0 0 0; 1 NaN 3 -2];
for method = {'max_scale', 'tanh_sat', 'clip'}
    [q, bias, gains, max_amp, snr, snr_med, levs] = data_scaling_quantization(x, method{1}, p);
    tc.verifyClass(q, 'int8'); tc.verifyEqual(max_amp, 127);
    tc.verifyEqual(q(1, :), int8([-128 -128 127 -127]));
    tc.verifyEqual(q(2, :), int8([0 0 0 0]));
    % the same codes as Python (bias 2/3; gain 127/(8/3), or 127 after clipping at 1)
    if strcmp(method{1}, 'clip')
        tc.verifyEqual(q(3, :), int8([42 -128 127 -127]));
    else
        tc.verifyEqual(q(3, :), int8([16 -128 111 -127]));
    end
    tc.verifyEqual(bias, [0 0 2/3], 'AbsTol', 1e-12);
    tc.verifyTrue(isnan(gains(1)) && isnan(snr(1)) && isnan(snr_med(1)));
    tc.verifyEqual(levs, [0 1 3]);
    [q1, ~, g1, ~, s1] = data_scaling_quantization(x(3, :), method{1}, p);
    tc.verifyEqual(q1, q(3, :)); tc.verifyEqual(g1, gains(3)); tc.verifyEqual(s1, snr(3));
end
end
