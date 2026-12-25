function tests = test_equalizer_filter_design
% equalizer_filter_design: the fixes of the 2026-12-22 review (B1-B5, each
% test fails on the former code), the input checks and the theory (mirror of
% python/tests/unit/test_equalizer_filter_design.py; the cross-language
% outputs are in tests/reference/cases/equalizer_filter_design.json)
tests = functiontests(localfunctions);
end

function m = mag(h, f, fs)
% mag - |H(f)| of the FIR filter h at the frequencies f (Hz)
m = abs(exp(-2i * pi * f(:) * (0 : numel(h) - 1) / fs) * h(:)).';
end

function f = bins(n)
% bins - Frequency of each DFT bin folded to [0, 1/2] (fraction of fs)
k = (0 : n - 1) / n;
f = min(k, 1 - k);
end

function test_b1_impulse_response_truncated_not_spectrum(tc)
% fs = 1 kHz, N = 3000, flat Sx, eighth-order lowpass Sy at 40 Hz, 101 taps: the central taps of
% the N-point inverse DFT follow the target (the 101-point inverse DFT gave 0.95, 0.96, 0.975, 0.997)
fs = 1000; n = 3000;
Sy = 1 ./ (1 + (bins(n) * fs / 40).^8);
[h, H2] = equalizer_filter_design(ones(1, n), Sy, struct('filter_len', 101, 'smooth_spectrum', false));
tc.verifySize(h, [1, 101]);
tc.verifyEqual(H2, Sy, 'RelTol', 1e-12);
tc.verifyEqual(mag(h, [10, 40, 100, 300], fs), [1.0016, 0.7071, 0.0259, 0.0003], 'AbsTol', 1e-3);
tc.verifyEqual(h, fliplr(h), 'AbsTol', 1e-15); % linear phase, delay 50 samples
end

function test_b2_even_length_no_null_at_nyquist(tc)
% flat H2, N = filter_len = 512: |H| = 1 at 0, fs/4 and fs/2 (was 1, 0.7071, 0)
h = equalizer_filter_design(ones(1, 512), ones(1, 512), struct('filter_len', 512, 'smooth_spectrum', false));
tc.verifySize(h, [1, 512]);
tc.verifyEqual(h(1), 0); % the unpaired tap
tc.verifyEqual(h(2 : end), fliplr(h(2 : end)), 'AbsTol', 1e-15); % symmetric about tap 257
tc.verifyEqual(mag(h, [0, 0.25, 0.5], 1), [1, 1, 1], 'AbsTol', 1e-12);
% MIN_PHASE makes an even length odd, with a warning (firminphase: DSP System Toolbox)
if ~isempty(which('firminphase'))
    Sy = 1 ./ (1 + (bins(256) / 0.1).^4);
    h_min = tc.verifyWarning(@() equalizer_filter_design(ones(1, 256), Sy, struct('filter_len', 64, ...
        'smooth_spectrum', false, 'innovation_filter_type', 'MIN_PHASE')), 'equalizer_filter_design:oddLength');
    tc.verifySize(h_min, [1, 65]);
end
end

function test_b3_circular_mirror(tc)
% a symmetric (DFT-order) bump of H2 = 2 at bin 50 (0-based) stays 2 (the plain flip gave 1.947 at
% bins 49 and 50); DC is not averaged with bin N - 1
n = 256;
k = 0 : n - 1;
Sy = 1 + exp(-0.5 * ((k - 50) / 5).^2) + exp(-0.5 * ((k - (n - 50)) / 5).^2);
[~, H2] = equalizer_filter_design(ones(1, n), Sy, struct('filter_len', 101));
tc.verifyEqual(H2, Sy, 'RelTol', 1e-12);
tc.verifyEqual(H2(50 : 52), Sy(50 : 52), 'RelTol', 1e-12);
Sy(1) = 4; % DC kept (a threshold that keeps every bin)
[~, H2] = equalizer_filter_design(ones(1, n), Sy, struct('filter_len', 101, 'smooth_threshold', 10));
tc.verifyEqual(H2(1), 4);
% an asymmetric spectrum is made conjugate-symmetric: S(k) averaged with S(N-k)
S = 1 : 8;
[~, H2] = equalizer_filter_design(ones(1, 8), S, struct('filter_len', 9, 'smooth_spectrum', false));
tc.verifyEqual(H2, (S + S([1, 8:-1:2])) / 2);
end

function test_b4_smoothing_threshold_relative(tc)
% a gain-3 line on a flat spectrum is removed at every scale (the absolute threshold 0.05 kept it
% at the scale 1e-3 and removed it at 1 and 1e3); the result does not depend on the scale
n = 256; k0 = 40;
Sy = ones(1, n);
Sy([k0, n - k0] + 1) = 3;
scales = [1e-3, 1, 1e3];
[h_ref] = equalizer_filter_design(scales(1) * ones(1, n), scales(1) * Sy, struct('filter_len', 65));
for c = scales
    [h, H2] = equalizer_filter_design(c * ones(1, n), c * Sy, struct('filter_len', 65));
    tc.verifyEqual(H2, ones(1, n), 'RelTol', 1e-12);
    tc.verifyEqual(h, h_ref, 'RelTol', 1e-12, 'AbsTol', 1e-15);
end
% the window and the threshold are inputs: a threshold above the line keeps it
[~, H2] = equalizer_filter_design(ones(1, n), Sy, struct('filter_len', 65, 'smooth_threshold', 2.5));
tc.verifyEqual(H2(k0 + 1), 3);
% the window wraps around DC: a line at DC is removed too
Sd = ones(1, n); Sd(1) = 3;
[~, H2] = equalizer_filter_design(ones(1, n), Sd, struct('filter_len', 65));
tc.verifyEqual(H2(1), 1);
tc.verifyWarning(@() equalizer_filter_design(ones(1, n), Sy, struct('filter_len', 65, 'smooth_wlen', 6)), ...
    'equalizer_filter_design:smoothWlen');
end

function test_b5_zero_source_bins_floored(tc)
% zero source bins without smoothing: finite filter (was Inf/NaN); Sx floored at epsilon*max(Sx)
n = 64;
Sx = ones(1, n);
Sx([10, n - 10] + 1) = 0;
for eps_rel = {[], 1e-6}
    [h, H2] = equalizer_filter_design(Sx, ones(1, n), struct('filter_len', 33, 'smooth_spectrum', false, ...
        'epsilon', eps_rel{1}));
    tc.verifyTrue(all(isfinite(h)) && all(isfinite(H2)));
    if isempty(eps_rel{1}), fl = eps; else, fl = eps_rel{1}; end
    tc.verifyEqual(H2(11), 1 / fl, 'RelTol', 1e-12);
    keep = true(1, n); keep([10, n - 10] + 1) = false;
    tc.verifyEqual(H2(keep), ones(1, n - 2), 'RelTol', 1e-12);
end
end

function test_theory_and_orientation(tc)
% odd filter_len = N, no smoothing: |H| equals sqrt(H2) at the DFT bins
rng(1);
n = 129;
Sx = abs(fft(randn(1, n))).^2 + 0.1;
y = conv(randn(1, n + 1), [1, 0.5]);
Sy = abs(fft(y(1 : n))).^2 + 0.1;
[h, H2] = equalizer_filter_design(Sx, Sy, struct('filter_len', n, 'smooth_spectrum', false));
tc.verifyEqual(abs(fft(h)), sqrt(H2), 'RelTol', 1e-10);
% minimum phase: same magnitude response as the linear-phase filter (firminphase: DSP System Toolbox)
if ~isempty(which('firminphase'))
    h_min = equalizer_filter_design(Sx, Sy, struct('filter_len', n, 'smooth_spectrum', false, ...
        'innovation_filter_type', 'min_phase'));
    tc.verifyEqual(abs(fft(h_min, 4 * n)), abs(fft(h, 4 * n)), 'RelTol', 1e-6, 'AbsTol', 1e-8);
end
% a column vector gives the same result as a row; the outputs are rows
[h_col, H2_col] = equalizer_filter_design(Sx', Sy', struct('filter_len', 31));
[h_row, H2_row] = equalizer_filter_design(Sx, Sy, struct('filter_len', 31));
tc.verifyEqual(h_col, h_row);
tc.verifyEqual(H2_col, H2_row);
tc.verifySize(h_col, [1, 31]);
end

function test_errors_and_lambda(tc)
o = ones(1, 16);
tc.verifyError(@() equalizer_filter_design(o, ones(1, 15)), 'equalizer_filter_design:length');
tc.verifyError(@() equalizer_filter_design(-o, o), 'equalizer_filter_design:spectra');
tc.verifyError(@() equalizer_filter_design(o, o * NaN), 'equalizer_filter_design:spectra');
tc.verifyError(@() equalizer_filter_design(zeros(1, 16), o), 'equalizer_filter_design:zeroSx');
tc.verifyError(@() equalizer_filter_design(o, o, struct('filter_len', 0)), 'equalizer_filter_design:filterLen');
tc.verifyError(@() equalizer_filter_design(o, o, struct('filter_len', 10.5)), 'equalizer_filter_design:filterLen');
tc.verifyError(@() equalizer_filter_design(o, o, struct('innovation_filter_type', 'X')), 'equalizer_filter_design:filterType');
% fs has no default: required with plot_results (the plots are its only use)
tc.verifyError(@() equalizer_filter_design(o, o, struct('filter_len', 9, 'plot_results', true)), 'equalizer_filter_design:fs');
% lambda had no effect: removed, a warning when given
h = tc.verifyWarning(@() equalizer_filter_design(o, o, struct('lambda', 10, 'filter_len', 9)), 'equalizer_filter_design:lambda');
tc.verifyEqual(h, equalizer_filter_design(o, o, struct('filter_len', 9)));
end
