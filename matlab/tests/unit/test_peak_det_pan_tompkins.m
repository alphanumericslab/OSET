function tests = test_peak_det_pan_tompkins
% Unit tests of peak_det_pan_tompkins (Pan and Tompkins 1985), 1-based
% indexes; mirror of python/tests/unit/test_peak_det_pan_tompkins.py. The
% synthetic ECG is deterministic, so both languages test the same signals.
tests = functiontests(localfunctions);
end

function [x, r] = synth(fs, varargin)
% ECG-like signal: P, Q, R, S Gaussians and a T wave after each R, a 0.3 Hz
% baseline wander and a small 7.3 Hz ripple. Name-value options: r_times
% (s), r_amp, t_wave ([amplitude of R, delay after R (s), SD (s)]), extra
% (times of QRS complexes without T wave, not counted as beats). Returns
% the signal and the 1-based R samples.
p = inputParser;
p.addParameter('r_times', 0.5 + 0.8 * (0:14));
p.addParameter('r_amp', []);
p.addParameter('t_wave', [0.3, 0.25, 0.04]);
p.addParameter('extra', []);
p.parse(varargin{:});
o = p.Results;
r_amp = o.r_amp;
if isempty(r_amp)
    r_amp = ones(size(o.r_times));
end
t = (0 : round((o.r_times(end) + 1.0) * fs) - 1) / fs;
x = 0.2 * sin(2 * pi * 0.3 * t) + 0.02 * sin(2 * pi * 7.3 * t);
beats = [o.r_times(:), r_amp(:), zeros(numel(o.r_times), 1) + o.t_wave(1); ...
    o.extra(:), ones(numel(o.extra), 1), zeros(numel(o.extra), 1)];
waves = [-0.16, 0.1, 0.02; -0.025, -0.1, 0.008; 0.0, 1.0, 0.01; 0.025, -0.25, 0.008];
for k = 1:size(beats, 1)
    c = beats(k, 1);
    for w = 1:size(waves, 1)
        x = x + beats(k, 2) * waves(w, 2) * exp(-0.5 * ((t - c - waves(w, 1)) / waves(w, 3)) .^ 2);
    end
    x = x + beats(k, 3) * exp(-0.5 * ((t - c - o.t_wave(2)) / o.t_wave(3)) .^ 2);
end
r = round(o.r_times * fs) + 1;
end

function check_beats(tc, idx, r)
% Every beat, on its R peak (within one sample).
tc.verifyNumElements(idx, numel(r));
if numel(idx) == numel(r)
    tc.verifyLessThanOrEqual(max(abs(idx(:)' - r(:)')), 1);
end
end

function test_regular_rhythm(tc)
for fs = [200, 360, 257.3, 1000]
    [x, r] = synth(fs);
    [peaks, idx] = peak_det_pan_tompkins(x, fs);
    tc.verifySize(peaks, size(x));
    tc.verifyEqual(find(peaks)', idx);
    tc.verifySize(idx, [numel(idx), 1]);
    check_beats(tc, idx, r);
    % Any orientation: a column gives the same detections
    [peaks_c, idx_c] = peak_det_pan_tompkins(x', fs);
    tc.verifySize(peaks_c, size(x'));
    tc.verifyEqual(idx_c, idx);
end
end

function test_t_wave_rejection(tc)
% Tall slow T waves (1.5 x R, SD 50 ms, 300 ms after R): above the
% thresholds, but under half the QRS slope
for fs = [200, 360, 257.3, 1000]
    [x, r] = synth(fs, 't_wave', [1.5, 0.30, 0.05]);
    [~, idx] = peak_det_pan_tompkins(x, fs);
    check_beats(tc, idx, r);
    [~, idx2] = peak_det_pan_tompkins(x, fs, [], [], [], struct('t_wave_slope_ratio', 1e-6));
    tc.verifyGreaterThan(numel(idx2), numel(r)); % rule off: T waves detected
end
end

function test_searchback_recovers_missed_beat(tc)
% Beat 10 is small: under THRESHOLD I1, above I2; found when no QRS follows
% within RR MISSED LIMIT
rates = [200, 360, 257.3, 1000];
amps = [0.38, 0.4, 0.4, 0.38];
for k = 1:numel(rates)
    fs = rates(k);
    a = ones(1, 15);
    a(10) = amps(k);
    [x, r] = synth(fs, 'r_amp', a);
    [~, idx, info] = peak_det_pan_tompkins(x, fs);
    check_beats(tc, idx, r);
    tc.verifyEqual(find(info.searchback), 10);
    tc.verifySize(info.thresholds, [numel(r), 2]);
    [~, idx2] = peak_det_pan_tompkins(x, fs, [], [], [], struct('rr_missed', 100));
    tc.verifyEqual(idx2, idx([1:9, 11:end])); % no searchback: the beat is missed
end
end

function test_refractory_period(tc)
% An extra QRS 190 ms after the 6th R: inside the 200 ms refractory period,
% so it is not a beat
r_times = 0.5 + 0.8 * (0:14);
for fs = [200, 257.3]
    [x, r] = synth(fs, 'extra', r_times(6) + 0.19);
    [~, idx] = peak_det_pan_tompkins(x, fs);
    check_beats(tc, idx, r);
    [~, idx2] = peak_det_pan_tompkins(x, fs, [], [], [], struct('refractory', 0.15));
    tc.verifyNumElements(idx2, numel(r) + 1);
    tc.verifyLessThanOrEqual(min(abs(idx2 - (round((r_times(6) + 0.19) * fs) + 1))), 1);
end
end

function test_learning_phase(tc)
for fs = [200, 360]
    [x, r] = synth(fs);
    [~, idx, info] = peak_det_pan_tompkins(x, fs);
    n = round(2.0 * fs);
    i = info.integrated(1:n);
    f = info.polarity * info.bandpass(1:n);
    tc.verifyEqual(info.learning, struct('spki', max(i), 'npki', mean(i), 'spkf', max(f), 'npkf', mean(f)));
    tc.verifyLessThanOrEqual(abs(idx(1) - r(1)), 1); % the beats of the learning period are detected
    % A record shorter than the learning period is an error; a shorter
    % learning period accepts it
    short = x(1:round(1.9 * fs));
    tc.verifyError(@() peak_det_pan_tompkins(short, fs), 'peak_det_pan_tompkins:short');
    [~, idx_short] = peak_det_pan_tompkins(short, fs, [], [], [], struct('learning_period', 1.0));
    tc.verifyEqual(idx_short, r(r - 1 < numel(short) - 0.1 * fs)');
end
end

function test_filters_match_the_paper_at_200hz(tc)
% At 200 Hz the stages are the difference equations of Pan and Tompkins
% (1985) (high-pass: the corrected form of Hamilton and Tompkins 1986), with
% the gains 36 and 32 normalized.
fs = 200;
x = synth(fs);
[~, ~, info] = peak_det_pan_tompkins(x, fs);
imp = [1, zeros(1, 63)];
% y(n) = 2y(n-1) - y(n-2) + x(n) - 2x(n-6) + x(n-12)
h_lp = filter([1, zeros(1, 5), -2, zeros(1, 5), 1], [1, -2, 1], imp);
tc.verifyEqual(36 * info.b_lowpass, h_lp(1:11));
tc.verifyTrue(all(h_lp(12:end) == 0));
% y(n) = y(n-1) - x(n)/32 + x(n-16) - x(n-17) + x(n-32)/32, times its gain 32
h_hp = filter([-1, zeros(1, 15), 32, -32, zeros(1, 14), 1], [1, -1], imp);
tc.verifyEqual(32 * info.b_highpass, h_hp(1:32), 'AbsTol', 1e-13);
tc.verifyTrue(all(h_hp(33:end) == 0));
% y(nT) = (1/8T)[-x(nT-2T) - 2x(nT-T) + 2x(nT+T) + x(nT+2T)], delayed by 2 samples
tc.verifyEqual(info.b_derivative, [1, 2, 0, -2, -1] * fs / 8);
tc.verifyEqual(info.mwi_length, 30);
tc.verifyEqual(info.delays, struct('lowpass', 5, 'highpass', 16, 'derivative', 2, 'integrator', 15));
% The stage signals are the cascade of these filters, delay-compensated
x0 = x - x(1);
f = filter(info.b_highpass, 1, filter(info.b_lowpass, 1, x0));
tc.verifyEqual(info.bandpass(1:end-21), f(22:end), 'AbsTol', 1e-12);
d = filter(info.b_derivative, 1, f);
tc.verifyEqual(info.derivative(1:end-23), d(24:end), 'AbsTol', 1e-10);
tc.verifyEqual(info.squared, info.derivative .^ 2, 'RelTol', 1e-12);
i = filter(ones(1, 30) / 30, 1, d .^ 2);
tc.verifyEqual(info.integrated(1:end-38), i(39:end), 'RelTol', 1e-12, 'AbsTol', 1e-9);
end

function test_scaled_filters(tc)
for fs = [360, 257.3]
    [~, ~, info] = peak_det_pan_tompkins(synth(fs), fs);
    m = round(6 * fs / 200);
    d = round(16 * fs / 200);
    s = round(fs / 200);
    tc.verifyNumElements(info.b_lowpass, 2 * m - 1);
    tc.verifyNumElements(info.b_highpass, 2 * d);
    tc.verifyNumElements(info.b_derivative, 4 * s + 1);
    tc.verifyEqual(info.mwi_length, round(0.15 * fs));
    % Normalized gains: unit pass-band of the low-pass and zero DC gain of
    % the high-pass; derivative of a ramp
    tc.verifyLessThan(abs(sum(info.b_lowpass) - 1), 1e-14);
    tc.verifyLessThan(abs(sum(info.b_highpass)), 1e-14);
    tc.verifyLessThan(abs(-info.b_derivative * (0 : 4 * s)' / fs - 1), 1e-12);
end
end

function test_polarity(tc)
fs = 360;
x = synth(fs);
[~, idx] = peak_det_pan_tompkins(x, fs);
[~, idx_neg, info] = peak_det_pan_tompkins(-x, fs); % default: the sign of the skewness
tc.verifyEqual(info.polarity, -1);
tc.verifyEqual(idx_neg, idx);
[~, i0] = peak_det_pan_tompkins(-x, fs, 0);
[~, i1] = peak_det_pan_tompkins(-x, fs, false);
[~, i2] = peak_det_pan_tompkins(x, fs, 1);
tc.verifyEqual(i0, idx);
tc.verifyEqual(i1, idx);
tc.verifyEqual(i2, idx);
end

function test_legacy_positional_arguments(tc)
fs = 257.3;
x = synth(fs, 't_wave', [1.5, 0.30, 0.05]);
[~, i1] = peak_det_pan_tompkins(x, fs, [], 0.12, 0.30);
[~, i2] = peak_det_pan_tompkins(x, fs, [], [], [], struct('mwi_width', 0.12, 't_wave_window', 0.30));
tc.verifyEqual(i1, i2);
end

function test_errors(tc)
x = synth(200);
bad_fs = {0, -200, NaN, Inf, '200', [200, 250]};
for k = 1:numel(bad_fs)
    tc.verifyError(@() peak_det_pan_tompkins(x, bad_fs{k}), 'peak_det_pan_tompkins:value');
end
tc.verifyError(@() peak_det_pan_tompkins([x; x], 200), 'peak_det_pan_tompkins:vector');
y = x;
y(101) = NaN;
tc.verifyError(@() peak_det_pan_tompkins(y, 200), 'peak_det_pan_tompkins:nonfinite');
tc.verifyError(@() peak_det_pan_tompkins(x, 200, 2), 'peak_det_pan_tompkins:polarity');
tc.verifyError(@() peak_det_pan_tompkins(x, 200, [], [], [], struct('rr_count', 2.5)), 'peak_det_pan_tompkins:rr_count');
bad = {struct('refractory', 0), struct('rr_low', -1), struct('threshold_fraction', NaN), struct('learning_period', 0)};
for k = 1:numel(bad)
    tc.verifyError(@() peak_det_pan_tompkins(x, 200, [], [], [], bad{k}), 'peak_det_pan_tompkins:value');
end
tc.verifyError(@() peak_det_pan_tompkins(x, 200, [], [], [], struct('bogus', 1)), 'peak_det_pan_tompkins:options');
tc.verifyError(@() peak_det_pan_tompkins(x(1:399), 200), 'peak_det_pan_tompkins:short');
end

function test_flat_signal_has_no_beats(tc)
[peaks, idx] = peak_det_pan_tompkins(zeros(1, 1000), 200);
tc.verifyEmpty(idx);
tc.verifyEqual(peaks, zeros(1, 1000));
end
