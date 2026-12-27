function tests = test_hrv
% Heart rate variability (hrv and its alias heart_rate_variability): values worked out by hand or by an
% independent computation from the published definitions, edge cases and input checks
tests = functiontests(localfunctions);
end

function t = times_of(rr_ms)
t = [0, cumsum(rr_ms)] / 1000; % s
end

function same(tc, a, b, tol)
% two metrics structures are equal (NaN at the same places)
tc.verifyEqual(fieldnames(a), fieldnames(b));
if nargin < 4
    tc.verifyEqual(a, b);
else
    tc.verifyEqual(a, b, 'RelTol', tol, 'AbsTol', 1e-9);
end
end

function test_time_domain_hand_worked(tc)
% Differences (ms): +50 -51 +20
[m, info] = hrv(times_of([1000 1050 999 1019]), [], [], [], 0.001);
tc.verifyEqual([m.n_rr, m.n_nn, m.nn_rr, m.n_pairs], [4 4 1 3]);
tc.verifyEqual([m.avnn, m.median_nn], [1017 1009.5], 'AbsTol', 1e-9);
dev = [-17 33 -18 2];
tc.verifyEqual(m.sdnn, sqrt(sum(dev.^2) / 3), 'AbsTol', 1e-9); % n - 1
tc.verifyEqual(m.variance_nn, sum(dev.^2) / 3, 'AbsTol', 1e-9);
tc.verifyEqual(m.rmssd, sqrt((50^2 + 51^2 + 20^2) / 3), 'AbsTol', 1e-9);
% A difference of exactly x ms is not larger than x: 50 is not in NN50, 20 is not in NN20
tc.verifyEqual(info.thresholds_ms, [20 50]);
tc.verifyEqual(m.nnx, [2 1]);
tc.verifyEqual(m.pnnx, [200 100] / 3, 'AbsTol', 1e-9);
tc.verifyEqual([m.nn50, m.pnn50], [1, 100 / 3], 'AbsTol', 1e-9);
% Heart rate: average of the beat-to-beat rates, and rate of the average interval (bpm)
tc.verifyEqual(m.hr_mean, mean(60000 ./ [1000 1050 999 1019]), 'AbsTol', 1e-9);
tc.verifyEqual(m.hr_from_avnn, 60000 / 1017, 'AbsTol', 1e-9);
tc.verifyEqual([m.hr_min, m.hr_max], 60000 ./ [1050 999], 'AbsTol', 1e-9);
end

function test_poincare_descriptors(tc)
rr = [800 830 790 860 845 800 815 870 820];
m = hrv(times_of(rr), [], [], [], 0.001);
a = rr(1 : end - 1); b = rr(2 : end);
% Dispersion across and along the identity line; SD1 = SDSD / sqrt(2) (Brennan et al., 2001)
tc.verifyEqual(m.sd1, std((b - a) / sqrt(2)), 'AbsTol', 1e-9);
tc.verifyEqual(m.sd1, m.sdsd / sqrt(2), 'AbsTol', 1e-9);
tc.verifyEqual(m.sd2, std((b + a) / sqrt(2)), 'AbsTol', 1e-9);
tc.verifyEqual([m.sd1_sd2, m.sd2_sd1], [m.sd1 / m.sd2, m.sd2 / m.sd1], 'AbsTol', 1e-12);
end

function test_no_difference_across_a_rejected_beat(tc)
t = times_of([900 950 800 900 1200 1300]);
sinus = [1 1 1 0 1 1 1]; % beat 4 ends the interval of 800 and starts that of 900 ms
[m, info] = hrv(t, sinus, [], [], 0.001);
tc.verifyEqual(info.valid, logical([1 1 0 0 1 1]));
tc.verifyEqual(info.pair_valid, logical([1 0 0 0 1]));
tc.verifyEqual(info.run_lengths, [2 2]);
tc.verifyEqual([m.n_nn, m.n_pairs, m.pnn50], [4 2 50]); % differences 50 and 100 ms
tc.verifyEqual(m.rmssd, sqrt((50^2 + 100^2) / 2), 'AbsTol', 1e-9);
% The same intervals rejected by the interval mask, and by a PVC flag (not a sinus beat)
same(tc, m, hrv(t, [], [], [], 0.001, [], struct('interval_mask', [1 1 0 0 1 1])));
same(tc, m, hrv(t, [], [], [], 0.001, 1 - sinus));
end

function test_nn_bounds_are_strict(tc)
t = [0 0.3 2.1 4.1]; % intervals of 0.3, 1.8 and 2 s
m = hrv(t, [], [], [], 0.001);
tc.verifyEqual(m.n_nn, 0);
m = hrv(t, [], 0.29, 1.81, 0.001);
tc.verifyEqual(m.n_nn, 2);
same(tc, m, hrv(t, struct('nn_min', 0.29, 'nn_max', 1.81, 'fs', 1000)));
tc.verifyError(@() hrv(t, [], 0.2, [], 0.001, [], struct('nn_min', 0.3)), 'hrv:params'); % two different bounds
end

function test_sample_indexes_and_seconds(tc)
% Beats on the sampling grid of an ECG; fs is not necessarily an integer
idx = [0, cumsum(200 + mod(7 * (0 : 119), 23))];
for fs = [250 360 257.3]
    [m, info] = hrv(idx, struct('time_unit', 'samples', 'fs', fs));
    tc.verifyEqual(info.rr_ms, 1000 * diff(idx) / fs, 'RelTol', 1e-9);
    same(tc, m, hrv(idx + 1, struct('time_unit', 'samples', 'fs', fs))); % 1-based indexes
    same(tc, m, hrv(idx / fs, [], [], [], 1 / fs), 1e-9);
    same(tc, m, hrv(idx / fs, struct('fs', fs)), 1e-9);
    % A jitter below half a sample has no effect with the time step
    jitter = 0.4 / fs * sin(2.1 * (0 : numel(idx) - 1));
    same(tc, m, hrv(idx / fs + jitter, [], [], [], 1 / fs), 1e-9);
end
end

function test_segments_sdann_and_sdnn_index(tc)
% 5 minutes at 1 s, then 5 minutes at 0.8 s: segment means 1000 and 800 ms, no spread inside
[m, info] = hrv(times_of([1000 * ones(1, 300), 800 * ones(1, 375)]), [], [], [], 0.001);
tc.verifyEqual(info.segment_means, [1000 800], 'AbsTol', 1e-9);
tc.verifyEqual([m.sdann, m.sdnni], [200 / sqrt(2), 0], 'AbsTol', 1e-9);
% Alternating +/-10 ms inside each segment: the SDNN index is the spread inside the segments
[m, info] = hrv(times_of([repmat([990 1010], 1, 150), repmat([790 810], 1, 188)]), [], [], [], 0.001);
tc.verifyEqual(m.sdnni, mean(info.segment_sd), 'AbsTol', 1e-12);
tc.verifyEqual(m.sdnni, 10, 'AbsTol', 0.1);
% One segment only: no SDANN
m = hrv(times_of(1000 * ones(1, 400)), [], [], [], 0.001);
tc.verifyTrue(isnan(m.sdann));
end

function t = modulated(n, a_lf, a_hf)
% Beat times (s) of an NN series with sinusoids of amplitudes a_lf at 0.1 Hz and a_hf at 0.25 Hz (ms)
t = zeros(1, n + 1);
for k = 1 : n
    mid = t(k) + 0.4; % s: close to the midpoint of the interval
    t(k + 1) = t(k) + 0.8 + 1e-3 * (a_lf * sin(2*pi*0.1*mid) + a_hf * sin(2*pi*0.25*mid));
end
end

function test_spectral_powers_of_sinusoids(tc)
% A sinusoid of amplitude A has the power A^2 / 2 (ms^2). The linear interpolation between samples T apart,
% of 'fft', 'welch' and 'burg', multiplies the power at f by sinc(f T)^4.
t = modulated(750, 20, 10);
sinc4 = @(f) (sin(pi * 0.8 * f) / (pi * 0.8 * f))^4;
for method = {'lomb', 'fft', 'welch', 'burg'}
    % The record of 10 minutes holds 10 periods of the lower edges of LF and HF (Task Force, 1996), and so do
    % the default Welch blocks of 300 s
    p = struct('method', method{1});
    gain = [sinc4(0.1), sinc4(0.25)];
    if strcmp(method{1}, 'lomb'), gain = [1 1]; end
    [m, info] = hrv(t, p);
    tc.verifyEqual([m.lf, m.hf], [200 50] .* gain, 'RelTol', 0.03);
    tc.verifyEqual(m.lf_hf, m.lf / m.hf, 'RelTol', 1e-12);
    tc.verifyEqual(m.lf_nu + m.hf_nu, 100, 'RelTol', 1e-12);
    tc.verifyEqual(info.frequency_hz(end), 0.4, 'RelTol', 1e-12);
    % 10 minutes are too short for ULF and VLF; the total power is the power below 0.4 Hz, these bands included
    tc.verifyEqual(info.band_resolved, [false false true true]);
    tc.verifyTrue(isnan(m.ulf) && isnan(m.vlf));
    f = info.frequency_hz; psd = info.psd;
    if ~strcmp(method{1}, 'burg') % the powers of 'burg' are integrals of the model, not of the sampled density
        tc.verifyEqual(m.total_power, sum(diff(f) .* (psd(1 : end - 1) + psd(2 : end)) / 2), 'RelTol', 1e-9);
    end
    tc.verifyGreaterThanOrEqual(m.total_power, m.lf + m.hf);
    % One period of the upper edge (the weaker condition): every band of the record is reported and they add up
    % to the total power; the ULF band needs 303 s, more than a Welch block
    p.min_band_cycles = 1; p.band_cycles_edge = 'upper';
    [q, q_info] = hrv(t, p);
    tc.verifyEqual([q.lf, q.hf, q.total_power], [m.lf, m.hf, m.total_power]);
    if strcmp(method{1}, 'welch')
        tc.verifyEqual(q_info.band_resolved, [false true true true]);
    else
        tc.verifyEqual(q.ulf + q.vlf + q.lf + q.hf, q.total_power, 'RelTol', 1e-9);
    end
end
% Welch: the default block is 300 s (the 5 min of the Task Force), given or not; blocks of 120 s hold 10
% periods of 0.15 Hz only: no LF, hence no ratio
[m, info] = hrv(t, struct('method', 'welch'));
tc.verifyEqual(info.params.welch_seconds, 300);
tc.verifyEqual(info.band_resolved, [false false true true]);
same(tc, m, hrv(t, struct('method', 'welch', 'welch_seconds', 300)));
[w, w_info] = hrv(t, struct('method', 'welch', 'welch_seconds', 120));
tc.verifyEqual(w_info.band_resolved, [false false false true]);
tc.verifyTrue(all(isnan([w.lf, w.lf_hf, w.lf_nu, w.hf_nu])));
tc.verifyTrue(all(isfinite([w.hf, w.total_power])));
end

function test_time_origin_with_a_time_step(tc)
% Times that start one day after zero: the time resolution, or sample indexes, keep a constant series constant
k = 0 : 300;
ref = hrv(0.8 * k, [], [], [], 0.001);
[m, info] = hrv(86400 + 0.8 * k, [], [], [], 0.001);
same(tc, m, ref);
tc.verifyEqual([info.n_ac, info.n_dc, m.sampen], [0 0 0]); tc.verifyTrue(isnan(m.alpha1));
same(tc, hrv(86400 * 250 + 200 * k, struct('time_unit', 'samples', 'fs', 250)), ref);
end

function [a, e] = burg_model(rr, order, fs)
% AR polynomial and prediction error variance of the interpolated NN series (ms), by Burg's recursion
t = [0, cumsum(rr)];
mid = (t(2 : end) + t(1 : end - 1)) / 2 - t(2) / 2;
v = interp1(mid, 1000 * rr, (0 : floor(mid(end) * fs)) / fs);
v = v - mean(v);
a = 1; e = mean(v.^2); fw = v(2 : end); bw = v(1 : end - 1);
for j = 1 : order
    k = -2 * (fw * bw') / (fw * fw' + bw * bw');
    a = [a, 0] + k * [0, fliplr(a)]; %#ok<AGROW>
    e = e * (1 - k^2);
    next = fw(2 : end) + k * bw(2 : end);
    bw = bw(1 : end - 1) + k * fw(1 : end - 1);
    fw = next;
end
end

function s = model_power(a, e, lo, hi, fs)
% Adaptive quadrature of the one-sided density of the AR model from lo to hi (Hz), split around its narrowest peak
poles = roots(a);
[radius, i] = max(abs(poles));
peak = abs(angle(poles(i))) * fs / (2 * pi); width = (1 - radius) * fs / (2 * pi);
cuts = [lo, hi, peak, peak - width * 10.^(0 : 5), peak + width * 10.^(0 : 5)];
cuts = unique(cuts(cuts >= lo & cuts <= hi));
density = @(f) 2 * e / fs ./ abs(polyval(fliplr(a), exp(-2i * pi * f / fs))).^2;
s = 0;
for k = 1 : numel(cuts) - 1
    s = s + integral(density, cuts(k), cuts(k + 1), 'AbsTol', 0, 'RelTol', 1e-8);
end
end

function test_burg_powers_are_the_integrals_of_the_model(tc)
% Peaks on a bin of the frequency grid (0.25 Hz), between bins, and on both sides of the edges of LF and HF
rs = RandStream('mt19937ar', 'Seed', 0);
for f0 = [0.25 0.2503 0.1503 0.1497 0.0403]
    rr = zeros(1, 500); t = 0;
    for k = 1 : numel(rr)
        rr(k) = 0.8 + 0.04 * sin(2 * pi * f0 * (t + 0.4)) + 0.001 * randn(rs);
        t = t + rr(k);
    end
    [a, e] = burg_model(rr, 16, 4);
    p = struct('method', 'burg', 'min_band_cycles', 1, 'band_cycles_edge', 'upper');
    [m, info] = hrv([0, cumsum(rr)], p);
    edges = info.params.bands;
    ref = zeros(1, 4);
    for k = 1 : 4, ref(k) = model_power(a, e, edges(k), edges(k + 1), 4); end
    tc.verifyEqual([m.ulf m.vlf m.lf m.hf], ref, 'RelTol', 1e-5);
    tc.verifyEqual(m.total_power, sum(ref), 'RelTol', 1e-5);
    tc.verifyEqual(m.lf_hf, ref(3) / ref(4), 'RelTol', 1e-5);
    % The frequency grid of info.psd does not enter the powers
    p.fft_padding = 1;
    q = hrv([0, cumsum(rr)], p);
    tc.verifyEqual([q.hf, q.total_power], [m.hf, m.total_power]);
end
end

function test_burg_power_of_a_periodic_series(tc)
% One oscillation per 5 beats of 0.8 s (0.25 Hz), without jitter: the peak is a line; the power below 0.4 Hz
% stays that of the interpolated series
k = 0 : 500;
m = hrv(k * 0.8 + 0.01 * sin(2 * pi * 0.2 * k), struct('method', 'burg'));
amplitude = 20 * sin(pi * 0.2); % ms, of the NN intervals
tc.verifyEqual(m.hf, amplitude^2 / 2 * (sin(0.2 * pi) / (0.2 * pi))^4, 'RelTol', 0.03);
% A constant series has no power
m = hrv((0 : 400) * 0.8, [], [], [], 0.001, [], struct('method', 'burg'));
tc.verifyEqual([m.lf, m.hf, m.total_power], [0 0 0]);
end

function test_lomb_density_is_the_least_squares_fit(tc)
% Direct least-squares fit of a cosine and a sine at a few frequencies, for a short record (direct sums) and a
% long one (FFT of the gridded series)
for n = [400 2400]
    rr = 700 + mod(37 * (0 : n - 1).^2, 199);
    sinus = ones(1, n + 1); sinus(61 : 75) = 0;
    [~, info] = hrv(times_of(rr), sinus, [], [], 0.001);
    mid = (cumsum(rr) - rr / 2) / 1000;
    mid = mid(info.valid); y = rr(info.valid);
    span = mid(end) - mid(1) + (y(1) + y(end)) / 2000;
    f = info.frequency_hz;
    keep = find(f > 0 & ~ismember(f, info.params.bands)); % the band edges are interpolated
    for k = keep(round(linspace(1, numel(keep), 25)))
        A = [cos(2*pi*f(k)*mid(:)), sin(2*pi*f(k)*mid(:))];
        fit = A * (A \ (y(:) - mean(y)));
        tc.verifyEqual(info.psd(k), 2 * span / numel(y) * sum(fit.^2) / 2, 'RelTol', 1e-6, 'AbsTol', 1e-6);
    end
end
end

function test_uniform_resampling_needs_an_uninterrupted_series(tc)
t = times_of(1000 + 20 * sin(0 : 99));
mask = (0 : 99) ~= 50;
for method = {'fft', 'welch', 'burg', 'lomb'}
    m = hrv(t, struct('interval_mask', mask, 'method', method{1}));
    tc.verifyEqual(isfinite(m.hf), strcmp(method{1}, 'lomb'));
    tc.verifyEqual(m.n_pairs, 97);
end
[m, info] = hrv(times_of([1000 1010 990 1000 1020]), struct('method', 'none'));
tc.verifyTrue(isnan(m.total_power)); tc.verifyEmpty(info.psd);
end

function t = alternating(seconds)
% Beat times of a record of exactly `seconds` s (an even number): NN of 990 and 1010 ms in turn
t = times_of(repmat([990 1010], 1, seconds / 2));
end

function test_bands_reported_follow_the_task_force_rule(tc)
% "The recording should last for at least 10 times the wavelength of the lower frequency bound of the
% investigated component" (Task Force, 1996): HF 10 / 0.15 = 66.7 s, LF 10 / 0.04 = 250 s, VLF
% 10 / 0.0033 = 3030.3 s; ULF (lower edge 0 Hz) as VLF, from its upper edge. Bands: ULF, VLF, LF, HF
cases = {60, [0 0 0 0]; 300, [0 0 1 1]; 3600, [1 1 1 1]; 66, [0 0 0 0]; 68, [0 0 0 1]; 248, [0 0 0 1]
    250, [0 0 1 1]; 3030, [0 0 1 1]; 3032, [1 1 1 1]};
for k = 1 : size(cases, 1)
    bands = logical(cases{k, 2});
    [m, info] = hrv(alternating(cases{k, 1}), [], [], [], 0.001);
    tc.verifyEqual(info.band_resolved, bands, sprintf('%d s', cases{k, 1}));
    tc.verifyEqual(isfinite([m.ulf m.vlf m.lf m.hf]), bands, sprintf('%d s', cases{k, 1}));
    % The total power needs HF; the ratio and the normalized units need LF and HF
    tc.verifyEqual(isfinite(m.total_power), bands(4));
    tc.verifyEqual(isfinite([m.lf_nu m.hf_nu]), repmat(bands(3) && bands(4), 1, 2));
end
% The total power of a short record is the power below 0.4 Hz, not the sum of the reported bands
n = 0 : 299;
[m, info] = hrv(times_of(1000 + 30 * sin(2 * pi * 0.02 * n) + 10 * sin(2 * pi * 0.2 * n)));
tc.verifyTrue(isnan(m.vlf));
tc.verifyGreaterThan(m.total_power, m.lf + m.hf + 300); % 30^2 / 2 = 450 ms^2 at 0.02 Hz
f = info.frequency_hz; psd = info.psd;
tc.verifyEqual(m.total_power, sum(diff(f) .* (psd(1 : end - 1) + psd(2 : end)) / 2), 'RelTol', 1e-9);
tc.verifyEqual(m.lf_nu, 100 * m.lf / (m.lf + m.hf), 'RelTol', 1e-12);
tc.verifyEqual(m.lf_nu + m.hf_nu, 100, 'RelTol', 1e-12);
end

function test_band_rule_settings(tc)
% Fewer periods, and the periods of the upper edge instead of the lower one (ULF always its upper edge)
t = alternating(60);
[~, info] = hrv(t, struct('min_band_cycles', 5)); % 33.3 s
tc.verifyEqual(info.band_resolved, [false false false true]);
[~, info] = hrv(t, struct('min_band_cycles', 2)); % 50 s
tc.verifyEqual(info.band_resolved, [false false true true]);
p = struct('min_band_cycles', 1, 'band_cycles_edge', 'upper'); % 303 s, 25 s, 6.7 s and 2.5 s
[~, info] = hrv(t, p);
tc.verifyEqual(info.band_resolved, [false true true true]);
[~, info] = hrv(alternating(304), p);
tc.verifyEqual(info.band_resolved, true(1, 4));
[~, info] = hrv(alternating(304), struct('min_band_cycles', 1));
tc.verifyEqual(info.band_resolved, true(1, 4));
[~, info] = hrv(alternating(302), struct('min_band_cycles', 1));
tc.verifyEqual(info.band_resolved, [false false true true]);
[~, info] = hrv(t);
tc.verifyEqual(info.params.min_band_cycles, 10);
tc.verifyEqual(info.params.band_cycles_edge, 'lower');
% The second condition is unchanged: the upper edge is at most half the mean heart rate (here 0.5 / 1.5 s)
[~, info] = hrv(times_of(1500 * ones(1, 400)));
tc.verifyEqual(info.band_resolved, [false false true false]);
tc.verifyError(@() hrv(t, struct('band_cycles_edge', 'middle')), 'hrv:edge');
tc.verifyError(@() hrv(t, struct('band_cycles_edge', 1)), 'hrv:edge');
tc.verifyError(@() hrv(t, struct('min_band_cycles', 0)), 'hrv:options');
end

function test_acceleration_and_deceleration_capacities(tc)
% One anchor: the first 1040. DC = (1040 + 1040 - 1000 - 1000) / 4 (Bauer et al., 2006)
one = struct('min_anchors', 1);
[m, info] = hrv(times_of([1000 1000 1040 1040]), one);
tc.verifyEqual(m.dc, 20, 'AbsTol', 1e-9); tc.verifyTrue(isnan(m.ac));
tc.verifyEqual([info.n_dc, info.n_ac], [1 0]);
[m, info] = hrv(times_of([1040 1040 1000 1000]), one);
tc.verifyEqual(m.ac, -20, 'AbsTol', 1e-9); tc.verifyTrue(isnan(m.dc));
% A change of more than prsa_max_change (5 %, Bauer et al., 2006) is not an anchor; one of exactly 5 % is
tc.verifyEqual(info.params.prsa_max_change, 0.05);
m = hrv(times_of([1000 1000 1050 1050]), one);
tc.verifyEqual(m.dc, 25, 'AbsTol', 1e-9);
[~, info] = hrv(times_of([1000 1000 1051 1051]), one);
tc.verifyEqual(info.n_dc, 0);
[~, info] = hrv(times_of([1000 1000 1100 1100]), one);
tc.verifyEqual(info.n_dc, 0);
% The limit of 20 % (Vest et al., 2018) as a setting
wide = struct('min_anchors', 1, 'prsa_max_change', 0.2);
m = hrv(times_of([1000 1000 1100 1100]), wide);
tc.verifyEqual(m.dc, 50, 'AbsTol', 1e-9);
m = hrv(times_of([1100 1100 1000 1000]), wide);
tc.verifyEqual(m.ac, -50, 'AbsTol', 1e-9);
[~, info] = hrv(times_of([1000 1000 1210 1210]), wide);
tc.verifyEqual(info.n_dc, 0);
% Fewer than min_anchors anchors give NaN
m = hrv(times_of([1000 1000 1040 1040]));
tc.verifyTrue(isnan(m.dc));
m = hrv(times_of([1000 1000 1000 1040 1040 1040]), struct('prsa_scale', 3, 'min_anchors', 1));
tc.verifyEqual(m.dc, 20, 'AbsTol', 1e-9);
end

function test_capacities_under_both_anchor_limits(tc)
% 30 periods of 1000 1000 1040 1040 1000 1000 1100 1100 ms. Rises: 30 of 4 % (value 20 ms) and 30 of 10 %
% (50 ms). Falls: 30 from 1040 (3.8 %, -20 ms) and 29 from 1100 (9.1 %, -50 ms; the last 1100 ends the series)
t = times_of(repmat([1000 1000 1040 1040 1000 1000 1100 1100], 1, 30));
[m, info] = hrv(t); % 5 %: the changes of 4 % only
tc.verifyEqual([info.n_dc, info.n_ac], [30 30]);
tc.verifyEqual([m.dc, m.ac], [20 -20], 'AbsTol', 1e-9);
[m, info] = hrv(t, struct('prsa_max_change', 0.2)); % 20 %: all the changes
tc.verifyEqual([info.n_dc, info.n_ac], [60 59]);
tc.verifyEqual([m.dc, m.ac], [35, -(30 * 20 + 29 * 50) / 59], 'AbsTol', 1e-9);
end

function c = brute_matches(y, m, starts, r)
% Numbers of templates within r (largest difference) of each template of m values, itself included
x = zeros(starts, m);
for i = 1 : starts, x(i, :) = y(i : i + m - 1); end
c = zeros(starts, 1);
for i = 1 : starts, c(i) = sum(max(abs(x - x(i, :)), [], 2) <= r); end
end

function test_entropies_against_their_definitions(tc)
y = 780 + mod(37 * (0 : 149).^2, 53);
[m, info] = hrv(times_of(y), [], [], [], 0.001);
r = 0.15 * std(y);
n = numel(y);
tc.verifyEqual(info.tolerance_ms, r, 'RelTol', 1e-9);
% Sample entropy (Richman and Moorman, 2000): the same n - 2 starts at both lengths, no self-match
num = sum(brute_matches(y, 3, n - 2, r) - 1);
den = sum(brute_matches(y, 2, n - 2, r) - 1);
tc.verifyEqual(m.sampen, log(den / num), 'AbsTol', 1e-12);
tc.verifyEqual(m.mse(1), m.sampen);
% Approximate entropy (Pincus, 1991): self-matches included, n - m + 1 starts
phi = [0 0];
for k = [2 3]
    phi(k - 1) = mean(log(brute_matches(y, k, n - k + 1, r) / (n - k + 1)));
end
tc.verifyEqual(m.apen, phi(1) - phi(2), 'AbsTol', 1e-12);
% Multiscale entropy (Costa et al., 2002): averages of 2 intervals, the tolerance of the series
c = mean(reshape(y, 2, []), 1);
num = sum(brute_matches(c, 3, numel(c) - 2, r) - 1);
den = sum(brute_matches(c, 2, numel(c) - 2, r) - 1);
tc.verifyEqual(m.mse(2), log(den / num), 'AbsTol', 1e-12);
% A constant series is perfectly regular
m = hrv(0 : 299);
tc.verifyEqual([m.sampen, m.apen], [0 0]);
end

function test_dfa(tc)
state = rng(113); restore = onCleanup(@() rng(state));
only_dfa = struct('method', 'none', 'scales', 1);
m = hrv(cumsum([0, 800 + 20 * randn(1, 5000)]) / 1000, only_dfa); % white noise: 0.5
tc.verifyEqual(m.alpha1, 0.55, 'AbsTol', 0.08);
tc.verifyEqual(m.alpha2, 0.5, 'AbsTol', 0.06);
walk = cumsum(randn(1, 5000)); % random walk: 1.5
walk = 800 + 100 * (walk - mean(walk)) / (max(walk) - min(walk));
m = hrv(cumsum([0, walk]) / 1000, only_dfa);
tc.verifyEqual(m.alpha2, 1.5, 'AbsTol', 0.1);
% Fluctuation of one box size, with polynomial fits (100 intervals: whole boxes of 5)
rr = 800 + mod(37 * (0 : 99).^2, 41) - 20;
[~, info] = hrv(times_of(rr), [], [], [], 0.001);
profile = reshape(cumsum(rr - mean(rr)), 5, []);
res = zeros(size(profile));
for k = 1 : size(profile, 2)
    res(:, k) = profile(:, k) - polyval(polyfit((0 : 4)', profile(:, k), 1), (0 : 4)');
end
tc.verifyEqual(info.dfa_fluctuation(info.dfa_sizes == 5), sqrt(mean(res(:).^2)), 'RelTol', 1e-9);
end

function [t, pvc] = with_pvcs(n)
% n PVCs (coupling 700 ms, pause 1300 ms) in a rhythm of 1000 ms, each followed by a rise of 10 ms per beat
% from 930 ms; and the PVC flags
rr = repmat([1000 * ones(1, 5), 700, 1300, 930 : 10 : 1070], 1, n);
t = times_of(rr);
pvc = zeros(1, numel(t));
pvc(7 : 22 : end) = 1;
end

function test_heart_rate_turbulence(tc)
[t, pvc] = with_pvcs(5);
[m, info] = hrv(t, [], [], [], 0.001, pvc);
% Onset: 100 ((930 + 940) - (1000 + 1000)) / (1000 + 1000) = -6.5 %; slope: 10 ms per interval
tc.verifyEqual([info.n_pvcs, info.n_hrt], [5 5]);
tc.verifyEqual([m.to, m.ts], [-6.5 10], 'AbsTol', 1e-9);
% Fewer than min_pvcs PVCs: not estimated, unless asked
[t, pvc] = with_pvcs(4);
m = hrv(t, [], [], [], 0.001, pvc);
tc.verifyTrue(isnan(m.to));
m = hrv(t, [], [], [], 0.001, pvc, struct('min_pvcs', 4));
tc.verifyEqual(m.to, -6.5, 'AbsTol', 1e-9);
% A PVC that is not premature enough, or without enough intervals after it, is not used
[~, info] = hrv(t, [], [], [], 0.001, pvc, struct('hrt_prematurity', 0.35));
tc.verifyEqual(info.n_hrt, 0);
[~, info] = hrv(t(1 : end - 1), [], [], [], 0.001, pvc(1 : end - 1));
tc.verifyEqual(info.n_hrt, 3);
% Without PVC flags there is no turbulence
[m, info] = hrv(t, [], [], [], 0.001);
tc.verifyTrue(isnan(m.to) && isnan(m.ts)); tc.verifyEqual(info.n_pvcs, 0);
end

function test_windows(tc)
rr = [1000 * ones(1, 300), 750 * ones(1, 400)]; % 5 minutes at 60 bpm, 5 minutes at 80 bpm
sinus = ones(1, numel(rr) + 1); sinus(321 : 480) = 0;
[m, info] = hrv(times_of(rr), sinus, [], [], 0.001, [], struct('window', 100, 'increment', 100));
tc.verifyEqual(info.window_start, 0 : 100 : 500);
tc.verifyEqual(cellfun(@isempty, info.windows), logical([0 0 0 1 1 0]));
tc.verifyEqual(info.window_coverage(1 : 3), [1 1 1], 'AbsTol', 1e-9);
tc.verifyEqual([info.windows{1}.hr_median, info.windows{6}.hr_median], [60 80], 'AbsTol', 1e-9);
tc.verifyEqual(m.n_rr, 700); % the first output is the whole record
[~, info] = hrv(times_of(rr));
tc.verifyEmpty(info.windows);
end

function test_too_few_beats(tc)
tc.verifyError(@() hrv([]), 'hrv:vector');
tc.verifyError(@() hrv(1), 'hrv:input');
m = hrv([0 1]); % one interval: a mean, no dispersion
tc.verifyEqual([m.avnn, m.n_pairs], [1000 0]);
tc.verifyTrue(all(isnan([m.sdnn m.rmssd m.pnn50 m.sd1 m.lf m.sampen m.alpha1 m.dc m.to])));
m = hrv([0 1 2], [0 0 0]); % no sinus beat
tc.verifyEqual([m.n_nn, m.nn_rr, m.avnn], [0 0 NaN]);
end

function test_input_checks(tc)
t = [0 0.8 1.7 2.4];
bad = {{[0 0.8 0.8 1.6]}, 'hrv:input'; {[0 0.8 NaN]}, 'hrv:vector'; {t, [1 1]}, 'hrv:mask'
    {t, [1 2 1 1]}, 'hrv:mask'; {t, [1 1 1 1], [], [], [], [0 1 0 0]}, 'hrv:flags' % a PVC is not a sinus beat
    {t, [], 1.5, 0.3}, 'hrv:params'; {t, [], [], [], -0.004}, 'hrv:step'
    {[0 0.0001], [], [], [], 0.001}, 'hrv:grid' % two beats in one time step
    {t, [], [], [], 0.004, [], struct('fs', 500)}, 'hrv:step'; {t, struct('unknown', 1)}, 'hrv:options'
    {t, struct('interval_mask', [1 1])}, 'hrv:mask'; {t, struct('time_unit', 'ms')}, 'hrv:units'
    {t, struct('fs', 0)}, 'hrv:options'; {t, struct('time_unit', 'samples')}, 'hrv:fs'
    {t, struct('time_unit', 'samples', 'fs', 250)}, 'hrv:indices'; {t, struct('method', 'ar')}, 'hrv:method'
    {t, struct('bands', [0 0.04 0.15])}, 'hrv:options'; {t, struct('welch_overlap', 1)}, 'hrv:params'
    {t, struct('dfa_min_box', 2)}, 'hrv:params'; {t, struct('prsa_scale', 1.5)}, 'hrv:options'
    {t, struct('hrt_pre', 1)}, 'hrv:params'
    {t, struct('window', 1), [], [], [], [], struct('window', 2)}, 'hrv:params'};
for k = 1 : size(bad, 1)
    tc.verifyError(@() hrv(bad{k, 1}{:}), bad{k, 2});
end
end

function test_orientation_alias_and_replayed_params(tc)
t = times_of(800 + 5 * mod(7 * (0 : 59), 11));
[m, info] = hrv(t, [], [], [], 0.001);
[mc, info_c] = hrv(t(:), [], [], [], 0.001);
same(tc, m, mc);
tc.verifyEqual(info_c, info);
[ma, info_a] = heart_rate_variability(t, [], [], [], 0.001);
same(tc, m, ma);
tc.verifyEqual(info_a, info);
same(tc, m, hrv(t, info.params));
tc.verifyEqual([info.params.fs, info.params.order], [1000 16], 'RelTol', 1e-12);
[~, info] = hrv(t, struct('resample', 8));
tc.verifyEqual(info.params.order, 32); % the 4 s span at 8 Hz
end

function test_flag_length_messages_name_the_input_and_its_unit(tc)
% v5.1.0: the message names the input and says whether it holds one flag per beat or per RR interval
t = cumsum([0 800 810 790 805]) / 1000; % 5 beats, 4 RR intervals
msg = @(varargin) caught_message(varargin{:});
tc.verifySubstring(msg(t, [1 1 1 1], [], [], 0.001), 'is_sinus: expected one binary flag per beat: 5 values of 0 or 1; got 4');
tc.verifySubstring(msg(t, [], [], [], 0.001, [0 0 0 0 0 0]), 'is_pvc: expected one binary flag per beat: 5 values of 0 or 1; got 6');
m = msg(t, [], [], [], 0.001, [], struct('interval_mask', [1 1 1 1 1])); % one flag per beat: one too many
tc.verifySubstring(m, 'interval_mask: expected one binary flag per RR interval (number of beats minus one): 4 values of 0 or 1; got 5 values');
tc.verifySubstring(msg(t, [], [], [], 0.001, [], struct('interval_mask', [1 2 1 1])), 'got 4 values that are not all 0 or 1');
tc.verifyError(@() hrv(t, [], [], [], 0.001, [], struct('interval_mask', [1 1 1 1 1])), 'hrv:mask');
r = hrv(t, [], [], [], 0.001, [], struct('interval_mask', [1 1 0 1]));
tc.verifyEqual(r.n_nn, 3);
end

function m = caught_message(varargin)
% Message of the error raised by hrv for these inputs ('' when it raises none)
m = '';
try
    hrv(varargin{:});
catch err
    m = err.message;
end
end
