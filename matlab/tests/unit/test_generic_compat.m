function tests = test_generic_compat
% numpy/scipy compatibility helpers of the MATLAB ports (generic/compat): known values and edge cases
tests = functiontests(localfunctions);
end

function test_np_round_ties_to_even(tc)
tc.verifyEqual(np_round([0.5 1.5 2.5 3.5 -0.5 -1.5 -2.5]), [0 2 2 4 0 -2 -2]);
tc.verifyEqual(np_round(2.5), 2);
z = np_round(-0.5);
tc.verifyEqual(z, 0); tc.verifyTrue(1 / z < 0);               % -0, as numpy
tc.verifyEqual(np_round([1.4999 1.5001 -2.6 7]), [1 2 -3 7]);
tc.verifyEqual(np_round(2^52 - 0.5), 2^52);                   % largest representable half
y = np_round([NaN Inf -Inf]);
tc.verifyTrue(isnan(y(1))); tc.verifyEqual(y(2 : 3), [Inf -Inf]);
tc.verifySize(np_round(ones(3, 2) / 2), [3 2]);
% a 1-based index is rounded on the 0-based value, as in the Python
tc.verifyEqual(np_round(3.5 - 1) + 1, 3);
tc.verifyError(@() np_round('a'), 'np_round:input');
end

function test_np_percentile_linear(tc)
tc.verifyEqual(np_percentile([1 2 3 4], 50), 2.5);
tc.verifyEqual(np_percentile([4 1 3 2], [0 25 50 75 100]), [1 1.75 2.5 3.25 4], 'AbsTol', 1e-15);
tc.verifyEqual(np_percentile([1; 2; 3; 4], [10; 90]), [1.3; 3.7], 'AbsTol', 1e-15);   % size of q
tc.verifyEqual(np_percentile(7, 30), 7);
tc.verifyEqual(np_percentile([1 2; 3 4], 50), 2.5);                                     % flattened
tc.verifyTrue(isnan(np_percentile([1 NaN 3], 50)));
% numpy's rule differs from MATLAB's prctile
tc.verifyNotEqual(np_percentile(1 : 4, 25), prctile(1 : 4, 25));
tc.verifyError(@() np_percentile([], 50), 'np_percentile:input');
tc.verifyError(@() np_percentile(1 : 3, 101), 'np_percentile:q');
end

function test_np_interp(tc)
tc.verifyEqual(np_interp([0.5 2 -1 5 1], [0 1 2], [0 10 20]), [5 20 0 20 10]);
tc.verifyEqual(np_interp([-1 3], [0 1 2], [0 10 20], -5, 99), [-5 99]);
tc.verifyEqual(np_interp([1; 1.5], [0 1 1 2], [0 5 7 9]), [7; 8]);   % repeated sample point, size of xq
y = np_interp([NaN 0.5], [0 1], [0 2]);
tc.verifyTrue(isnan(y(1))); tc.verifyEqual(y(2), 1);
tc.verifyEqual(np_interp([-1 0 1], 0, 3), [3 3 3]);                  % single sample point
tc.verifyError(@() np_interp(1, [0 1], [0 1 2]), 'np_interp:length');
end

function test_np_gradient(tc)
tc.verifyEqual(np_gradient([1 4 9 16]), [3 4 6 7]);
tc.verifyEqual(np_gradient([1; 4; 9; 16]), [3 4 6 7]);              % a vector gives a row
tc.verifyEqual(np_gradient([2 5]), [3 3]);
M = [1 2 4; 1 3 9];
tc.verifyEqual(np_gradient(M), [1 1.5 2; 2 4 6]);                    % along the samples
tc.verifyEqual(np_gradient(M, 1), [0 1 5; 0 1 5]);
tc.verifyError(@() np_gradient(5), 'np_gradient:short');
end

function test_np_linspace(tc)
tc.verifyEqual(np_linspace(0, 1, 5), [0 0.25 0.5 0.75 1]);
y = np_linspace(-pi, pi, 7);
tc.verifyEqual(y(end), pi); tc.verifyEqual(y(1), -pi); tc.verifySize(y, [1 7]);
tc.verifyEqual(np_linspace(3, 9, 1), 3);
tc.verifySize(np_linspace(3, 9, 0), [1 0]);
tc.verifyEqual(np_linspace(2, 2, 3), [2 2 2]);
tc.verifyEqual(numel(np_linspace(0, 1)), 50);
tc.verifyError(@() np_linspace(0, 1, 2.5), 'np_linspace:num');
end

function test_np_geomspace(tc)
y = np_geomspace(1, 1000, 4);
tc.verifyEqual(y, [1 10 100 1000], 'RelTol', 1e-14);
tc.verifyEqual([y(1) y(end)], [1 1000]);                             % exact endpoints
tc.verifyEqual(np_geomspace(-2, -32, 5), -[2 4 8 16 32], 'RelTol', 1e-14);
tc.verifyEqual(np_geomspace(5, 7, 1), 5);
tc.verifyError(@() np_geomspace(0, 1, 3), 'np_geomspace:zero');
end

function test_np_convolve_modes(tc)
a = [1 2 3]; v = [0 1 0.5];
tc.verifyEqual(np_convolve(a, v), [0 1 2.5 4 1.5]);
tc.verifyEqual(np_convolve(a, v, 'same'), [1 2.5 4]);
tc.verifyEqual(np_convolve(a, v, 'valid'), 2.5);
% the longer argument sets the length whatever the order (MATLAB's conv follows the first)
tc.verifyEqual(np_convolve([1 1], [1 2 3 4], 'valid'), [3 5 7]);
tc.verifyEqual(np_convolve([1 1], [1 2 3 4], 'same'), [1 3 5 7]);
tc.verifyEqual(np_convolve([1 2 3 4], [1 1], 'same'), [1 3 5 7]);    % even kernel: offset floor((2 - 1) / 2) = 0
tc.verifyEqual(np_convolve([1 2 3 4 5], [1 1 1 1], 'same'), [3 6 10 14 12]);
tc.verifyEqual(np_convolve((1 : 3)', [1; 1]), [1 3 5 3]);            % row output
tc.verifyError(@() np_convolve([], 1), 'np_convolve:empty');
tc.verifyError(@() np_convolve(1, 1, 'circular'), 'np_convolve:mode');
end

function test_scipy_butter_sos_values(tc)
% scipy.signal.butter(..., output='sos') values (scipy 1.15)
tc.verifyEqual(scipy_butter_sos(2, 0.5), [0.29289321881345248, 0.58578643762690497, 0.29289321881345248, 1, ...
    -1.8403695052228406e-16, 0.17157287525380993], 'AbsTol', 1e-15);
ref3 = [1.5670103505882685e-03, 3.1340207011765369e-03, 1.5670103505882685e-03, 1, -7.7567951104961308e-01, 0; ...
    1, 1, 0, 1, -1.7229288336415642e+00, 7.7881353175078949e-01];
tc.verifyEqual(scipy_butter_sos(3, 10.0, 'low', 250.0), ref3, 'AbsTol', 1e-14);
refbp = [0.0029892512893161666, 0.005978502578632333, 0.0029892512893161666, 1, -1.8687996350476925, 0.8855677535800015; ...
    1, -2, 1, 1, -1.9596569159855484, 0.9614764693868507];                 % scipy's section order and pairing
tc.verifyEqual(scipy_butter_sos(2, [3 12], 'bandpass', 497.3), refbp, 'AbsTol', 1e-14);
end

function test_scipy_butter_sos_responses(tc)
fs = 497.3;
for N = 1 : 8
    lp = scipy_butter_sos(N, 40, 'lowpass', fs);
    hp = scipy_butter_sos(N, 40, 'highpass', fs);
    bp = scipy_butter_sos(N, [5 40], 'bandpass', fs);
    bs = scipy_butter_sos(N, [45 55], 'bandstop', fs);
    tc.verifySize(lp, [ceil(N / 2) 6]); tc.verifySize(bp, [N 6]);
    tc.verifyEqual(abs(sos_gain(lp, 0, fs)), 1, 'AbsTol', 1e-10);
    tc.verifyEqual(abs(sos_gain(lp, 40, fs))^2, 0.5, 'AbsTol', 1e-10);   % -3 dB at the cut-off
    tc.verifyEqual(abs(sos_gain(hp, fs / 2, fs)), 1, 'AbsTol', 1e-10);
    tc.verifyLessThan(abs(sos_gain(hp, 0, fs)), 1e-10);
    % unit gain (band-pass) and zero gain (band-stop) at the digital centre frequency
    fc = @(f1, f2) fs / pi * atan(sqrt(tan(pi * f1 / fs) * tan(pi * f2 / fs)));
    tc.verifyEqual(abs(sos_gain(bp, fc(5, 40), fs)), 1, 'AbsTol', 1e-8);
    tc.verifyLessThan(abs(sos_gain(bs, fc(45, 55), fs)), 1e-8);
    % scipy's ordering: the poles closest to the unit circle in the last section
    r = arrayfun(@(s) max(abs(roots(lp(s, 4 : 6)))), 1 : size(lp, 1));
    tc.verifyTrue(all(diff(r) >= -1e-12));
end
tc.verifyEqual(scipy_butter_sos(4, 0.2, 'hp'), scipy_butter_sos(4, 20, 'highpass', 200), 'AbsTol', 1e-15);
tc.verifyError(@() scipy_butter_sos(2, 300, 'low', 500), 'scipy_butter_sos:Wn');
tc.verifyError(@() scipy_butter_sos(2, [12 3], 'bandpass', 500), 'scipy_butter_sos:Wn');
tc.verifyError(@() scipy_butter_sos(2.5, 0.3), 'scipy_butter_sos:order');
tc.verifyError(@() scipy_butter_sos(2, 0.3, 'comb'), 'scipy_butter_sos:btype');
end

function test_scipy_sosfilt_zi_steady_state(tc)
sos = scipy_butter_sos(4, [2 30], 'bandpass', 250);
zi = scipy_sosfilt_zi(sos);
tc.verifySize(zi, [size(sos, 1) 2]);
y = ones(1, 50);
for s = 1 : size(sos, 1)
    y = filter(sos(s, 1 : 3), sos(s, 4 : 6), y, zi(s, :).');
end
tc.verifyEqual(y, zeros(1, 50) + y(1), 'AbsTol', 1e-12);              % constant from the first sample (DC gain 0)
tc.verifyEqual(scipy_sosfilt_zi(scipy_butter_sos(2, 0.5)), [0.7071067811865476, 0.12132034355964254], 'AbsTol', 1e-15);
tc.verifyError(@() scipy_sosfilt_zi(ones(2, 5)), 'scipy_sosfilt_zi:sos');
end

function test_scipy_lfilter_zi(tc)
b = [0.2 0.3 0.1]; a = [2 -0.4 0.1];
zi = scipy_lfilter_zi(b, a);
tc.verifySize(zi, [2 1]);
y = filter(b, a, ones(1, 20), zi);
tc.verifyEqual(y, sum(b) / sum(a) * ones(1, 20), 'AbsTol', 1e-14);
tc.verifyEqual(scipy_lfilter_zi([1 1] / 2, 1), 0.5);
tc.verifyError(@() scipy_lfilter_zi(1, 1), 'scipy_lfilter_zi:length');
end

function test_scipy_lfilter(tc)
b = [0.2 0.3 0.1]; a = [2 -0.4 0.1];
x = [1 zeros(1, 9)];
y = scipy_lfilter(b, a, x);                                            % impulse response
tc.verifyEqual(y, filter(b, a, x), 'AbsTol', 1e-15);
tc.verifySize(scipy_lfilter(b, a, x.'), [1 10]);                       % a column vector gives a row
% the states carry over: two halves with zi / zf equal one pass
u = sin(1 : 30);
[y1, zf] = scipy_lfilter(b, a, u(1 : 13), [0 0]);
y2 = scipy_lfilter(b, a, u(14 : end), zf);
tc.verifyEqual([y1, y2], scipy_lfilter(b, a, u), 'AbsTol', 1e-15);
tc.verifySize(zf, [1 2]);
% steady state from scipy_lfilter_zi
tc.verifyEqual(scipy_lfilter(b, a, ones(1, 8), scipy_lfilter_zi(b, a)), sum(b) / sum(a) * ones(1, 8), 'AbsTol', 1e-14);
% FIR (scalar a) with states, multichannel
h = [1 2 3] / 4;
[yf, zff] = scipy_lfilter(h, 1, [1 0 0 0; 0 1 0 0], [0.5 0.25]);
tc.verifyEqual(yf, [0.75 0.75 0.75 0; 0.5 0.5 0.5 0.75], 'AbsTol', 1e-15);   % scipy.signal.lfilter values
tc.verifyEqual(zff, [0 0; 0 0], 'AbsTol', 1e-15);
tc.verifyEqual(scipy_lfilter(4, 2, [1 2 3]), [2 4 6]);                 % one coefficient each
tc.verifyEqual(size(scipy_lfilter(b, a, zeros(2, 0))), [2 0]);
tc.verifyError(@() scipy_lfilter(b, [0 1], x), 'scipy_lfilter:a0');
tc.verifyError(@() scipy_lfilter(b, a, x, [1 2 3]), 'scipy_lfilter:zi');
end

function test_scipy_median_filter(tc)
x = [3 1 2 9 5];
tc.verifyEqual(scipy_median_filter(x, 3), [3 2 2 5 5]);                % edges replicated
tc.verifyEqual(scipy_median_filter(x.', 3), [3 2 2 5 5]);              % a column vector gives a row
tc.verifyEqual(scipy_median_filter(x, 1), x);
tc.verifyEqual(scipy_median_filter(x, 4), [3 3 3 5 5]);                % even k: upper middle, window t-2 .. t+1
tc.verifyEqual(scipy_median_filter(x, 51), [3 3 3 5 5]);               % window longer than the signal
tc.verifyEqual(scipy_median_filter([x; -x], 3), [3 2 2 5 5; -3 -2 -2 -5 -5]);
tc.verifyEqual(isnan(scipy_median_filter([1 NaN 3 4 5 6], 3)), [true true true false false false]);   % a window with NaN gives NaN
tc.verifyEmpty(scipy_median_filter(zeros(1, 0), 3));
tc.verifyError(@() scipy_median_filter(x, 0), 'scipy_median_filter:k');
tc.verifyError(@() scipy_median_filter(x, 2.5), 'scipy_median_filter:k');
end

function test_scipy_sosfiltfilt(tc)
fs = 360.3;
sos = scipy_butter_sos(2, 25, 'lowpass', fs);
n = 400;
tc.verifyEqual(scipy_sosfiltfilt(sos, 3 * ones(2, n)), 3 * ones(2, n), 'AbsTol', 1e-12);   % DC gain 1
t = (0 : n - 1) / fs;
x = exp(-0.5 * ((t - t(200)) / 0.02).^2);
x = [x; -x];
y = scipy_sosfiltfilt(sos, x);
tc.verifySize(y, size(x));
[~, k] = max(y(1, :)); tc.verifyEqual(k, 200);                        % zero phase
tc.verifyEqual(y(2, :), -y(1, :), 'AbsTol', 1e-15);
yc = scipy_sosfiltfilt(sos, x(1, :).');
tc.verifySize(yc, [1 n]); tc.verifyEqual(yc, y(1, :));                % a column vector gives a row
% default padlen 3 * (2 * 1 + 1) = 9: the signal must be longer
tc.verifyError(@() scipy_sosfiltfilt(sos, ones(1, 9)), 'scipy_sosfiltfilt:short');
tc.verifySize(scipy_sosfiltfilt(sos, ones(1, 10)), [1 10]);
tc.verifySize(scipy_sosfiltfilt(sos, ones(1, 5), 0), [1 5]);
tc.verifySize(scipy_sosfiltfilt(sos, ones(1, 5), 4), [1 5]);
tc.verifyError(@() scipy_sosfiltfilt(sos, ones(1, 5), 5), 'scipy_sosfiltfilt:short');
end

function test_scipy_filtfilt(tc)
b = [1 1] / 2; a = 1;
tc.verifyEqual(scipy_filtfilt(b, a, 2 * ones(1, 7)), 2 * ones(1, 7), 'AbsTol', 1e-15);
x = [0 0 0 0 1 0 0 0 0];
tc.verifyEqual(scipy_filtfilt(b, a, x, 0), [0 0 0 0.25 0.5 0.25 0 0 0], 'AbsTol', 1e-15);
tc.verifyError(@() scipy_filtfilt(b, a, ones(1, 6)), 'scipy_filtfilt:short');   % padlen 3 * 2 = 6
[bn, an] = scipy_iirnotch(50, 30, 500);
t = (0 : 5999) / 500;
y = scipy_filtfilt(bn, an, sin(2 * pi * 50 * t) + 1);
tc.verifyLessThan(max(abs(y(2000 : 4000) - 1)), 1e-3);                % 50 Hz removed (after the transients), DC kept
tc.verifySize(scipy_filtfilt(bn, an, ones(3, 20)), [3 20]);
end

function test_scipy_find_peaks(tc)
x = [0 1 0 2 2 0 3 3 3 0];
tc.verifyEqual(scipy_find_peaks(x), [2 4 8]);                         % plateau middles (lower on even widths)
[pk, pr] = scipy_find_peaks(x, 1.5);
tc.verifyEqual(pk, [4 8]); tc.verifyEqual(pr.peak_heights, [2 3]);
tc.verifyEqual(scipy_find_peaks(x, [0.5 2.5]), [2 4]);
tc.verifyEqual(scipy_find_peaks(x, [], 2.5), [4 8]);                  % distance rounded up to 3
tc.verifyEqual(scipy_find_peaks(x, [], 5), [2 8]);
tc.verifyEqual(scipy_find_peaks([5 0 5]), zeros(1, 0));               % the ends are never peaks
tc.verifyEqual(scipy_find_peaks([]), zeros(1, 0));
tc.verifyEqual(scipy_find_peaks([0 1 1 0]'), 2);
tc.verifyError(@() scipy_find_peaks(x, [], 0.5), 'scipy_find_peaks:distance');
end

function test_scipy_welch(tc)
fs = 500.0;
t = (0 : 2999) / fs;
x = [sin(2 * pi * 50 * t); 2 * sin(2 * pi * 100 * t)];
[f, P] = scipy_welch(x, fs, 250);
tc.verifySize(f, [1 126]); tc.verifySize(P, [2 126]);
tc.verifyEqual(f(2) - f(1), 2.0, 'AbsTol', 1e-12);
[~, k1] = max(P(1, :)); [~, k2] = max(P(2, :));
tc.verifyEqual(f([k1 k2]), [50 100]);
% one-sided density: the integral is the power (mean square) of each row
tc.verifyEqual(sum(P, 2) * (f(2) - f(1)), [0.5; 2], 'RelTol', 1e-2);
% nperseg longer than the signal is cut to its length (scipy warns)
[f2, P2] = scipy_welch(ones(1, 100), 1.0);
tc.verifySize(f2, [1 51]); tc.verifyEqual(P2, zeros(1, 51), 'AbsTol', 1e-30);   % constant removed
tc.verifyError(@() scipy_welch(x, fs, 100, 100), 'scipy_welch:noverlap');
tc.verifyError(@() scipy_welch(x), 'scipy_welch:fs');   % no fs default
end

function test_scipy_iirnotch(tc)
[b, a] = scipy_iirnotch(50.0, 30.0, 500.0);
tc.verifyEqual(b, [0.9896361753628921, -1.6012649682336106, 0.9896361753628921], 'AbsTol', 1e-15);
tc.verifyEqual(a, [1, -1.6012649682336106, 0.9792723507257841], 'AbsTol', 1e-15);
H = @(f) polyval(b, exp(1i * 2 * pi * f / 500)) / polyval(a, exp(1i * 2 * pi * f / 500));
tc.verifyLessThan(abs(H(50)), 1e-12);
tc.verifyEqual(abs(H(0)), 1, 'AbsTol', 1e-12);
[b2, a2] = scipy_iirnotch(0.2, 30.0, 2.0);                           % normalized (fs = 2)
tc.verifyEqual([b2 a2], [b a], 'AbsTol', 1e-15);
tc.verifyError(@() scipy_iirnotch(0.2, 30.0), 'scipy_iirnotch:fs');   % no fs default
tc.verifyError(@() scipy_iirnotch(300, 30, 500), 'scipy_iirnotch:w0');
end

function g = sos_gain(sos, f, fs)
z = exp(1i * 2 * pi * f / fs);
g = 1;
for s = 1 : size(sos, 1)
    g = g * polyval(sos(s, 1 : 3), z) / polyval(sos(s, 4 : 6), z);
end
end
