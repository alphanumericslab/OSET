function tests = test_notch_filter_iir
% Unit tests of notch_filter_iir (mirroring python/tests/unit/test_notch_filter_iir.py): identical to the direct
% compat calls (scipy_iirnotch, scipy_filtfilt with scipy's default odd padding of 9 samples, at most N - 1), the
% other padtypes, the forward-backward magnitude response |H|^2, zero phase (a symmetric pulse stays centered),
% vectors of either orientation, short and empty records, parameter validation, and the removal of the 60 Hz line
% of the synthetic notch-filter test records noise_0004 and noise_0005.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.TestData.fs = 500;
rs = RandStream('mt19937ar', 'Seed', 1);
tc.TestData.X = randn(rs, 3, 2000);
end

function y = direct(x, fs, f0, q, padlen)
% the compat calls, channel by channel along the rows (odd padding)
[b, a] = scipy_iirnotch(f0, q, fs);
y = zeros(size(x));
for c = 1 : size(x, 1)
    y(c, :) = scipy_filtfilt(b, a, x(c, :), padlen);
end
end

function test_known_answer_compat(tc)
fs = tc.TestData.fs; X = tc.TestData.X;
tc.verifyEqual(notch_filter_iir(X, fs, 50), direct(X, fs, 50, 30, 9));
tc.verifyEqual(notch_filter_iir(X, fs, 60, q=10, padlen=100), direct(X, fs, 60, 10, 100));
end

function test_padtypes(tc)
% even and constant padding: the filter without padding (padtype []) on the record extended by hand, cut back
fs = tc.TestData.fs; x = tc.TestData.X(1, :); e = 100; n = numel(x);
ext = {[x(e + 1 : -1 : 2), x, x(n - 1 : -1 : n - e)], [repmat(x(1), 1, e), x, repmat(x(n), 1, e)]};
types = {'even', 'constant'};
for i = 1 : 2
    y = notch_filter_iir(x, fs, 60, q=10, padlen=e, padtype=types{i});
    u = notch_filter_iir(ext{i}, fs, 60, q=10, padtype=[]);
    tc.verifyEqual(y, u(e + 1 : end - e));
end
% padtype [] ignores padlen
tc.verifyEqual(notch_filter_iir(x, fs, 50, padtype=[], padlen=40), notch_filter_iir(x, fs, 50, padtype=[]));
end

function test_frequency_response_is_the_squared_single_pass(tc)
fs = tc.TestData.fs; t = (0 : 20 * fs - 1) / fs;          % 20 s
f_test = [10 48 50 52 100];                               % Hz
mid = 5 * fs + 1 : 15 * fs;                               % away from the end transients
[b, a] = scipy_iirnotch(50, 30, fs);
h = zeros(size(f_test));
for i = 1 : numel(f_test)
    zf = exp(-1j * 2 * pi * f_test(i) / fs) .^ (0 : 2);
    h(i) = sum(b .* zf) / sum(a .* zf);
    y = notch_filter_iir(cos(2 * pi * f_test(i) * t), fs, 50);
    tc.verifyEqual(max(abs(y(mid))), abs(h(i)) ^ 2, 'AbsTol', 2e-3);
end
tc.verifyLessThan(abs(h(3)), 1e-12);                       % the line itself is removed
end

function test_zero_phase_symmetric_pulse_stays_centred(tc)
fs = tc.TestData.fs; n = 0 : 4000; c = 2000;            % pulse center (0-based sample)
x = exp(-0.5 * ((n - c) / 10) .^ 2);
y = notch_filter_iir(x, fs, 50);
[~, k] = max(y);
tc.verifyEqual(k, c + 1);                                 % lag 0 samples (1-based index)
tc.verifyEqual(y, fliplr(y), 'AbsTol', 1e-9);
end

function test_vector_orientations_and_matrix_rows(tc)
fs = tc.TestData.fs; X = tc.TestData.X; x = X(1, :);
y = notch_filter_iir(x, fs, 50);
tc.verifySize(y, size(x));
tc.verifyEqual(notch_filter_iir(x', fs, 50), y');
Y = notch_filter_iir(X, fs, 50);
tc.verifyEqual(Y(1, :), y);
tc.verifyEqual(notch_filter_iir(X', fs, 50, axis=1)', Y);   % Python axis 0 = MATLAB dimension 1
end

function test_short_records(tc)
% the default padding, scipy's 9 samples, is capped at N - 1: any record of one sample or more is filtered
fs = tc.TestData.fs; X = tc.TestData.X;
for n = [1 2 5 9]
    x = X(:, 1 : n);
    tc.verifyEqual(notch_filter_iir(x, fs, 50, axis=2), direct(x, fs, 50, 30, n - 1));
end
tc.verifyEqual(notch_filter_iir(X(:, 1 : 10), fs, 50), direct(X(:, 1 : 10), fs, 50, 30, 9));
end

function test_empty_record_is_an_error(tc)
for x = {zeros(1, 0), zeros(2, 0)}
    tc.verifyError(@() notch_filter_iir(x{1}, 500, 50), 'notch_filter_iir:empty');
end
end

function test_parameter_validation(tc)
X = tc.TestData.X;
bad = {{0, 50, {}}, 'fs'; {Inf, 50, {}}, 'fs'; {500, 0, {}}, 'f0_hz'; {500, 250, {}}, 'f0_hz'; ...
    {500, 50, {'q', 0}}, 'q'; {500, 50, {'padlen', -1}}, 'padlen'; {500, 50, {'padlen', 2000}}, 'padlen'; ...
    {500, 50, {'padlen', 2.5}}, 'padlen'; {500, 50, {'padtype', 'zero'}}, 'padtype'; {500, 50, {'axis', 0}}, 'axis'};
for i = 1 : size(bad, 1)
    a = bad{i, 1};
    tc.verifyError(@() notch_filter_iir(X, a{1}, a{2}, a{3}{:}), ['notch_filter_iir:' bad{i, 2}]);
end
end

function test_removes_the_60hz_line_of_the_synthetic_samples(tc)
% channel 1 is dominated by a 60 Hz line, channel 2 is about 1 with small fluctuations (2500 Hz, arbitrary units)
line_hz = 60; % Hz: the line of the synthetic notch-filter test records
max_line_power = 0.01; % power of the line after the notch, relative to before (-20 dB, as the Kalman notch tests)
for name = {'noise_0004', 'noise_0005'}
    [x, fs] = sample_record(tc, name{1});
    y = notch_filter_iir(x, fs, line_hz);
    tc.verifyLessThan(line_power(y(1, :), fs, line_hz), max_line_power * line_power(x(1, :), fs, line_hz), name{1});
    % the notch passes 0 Hz (gain 1): the level of channel 2 is kept, within a tenth of its fluctuations
    tc.verifyLessThan(abs(mean(y(2, :)) - mean(x(2, :))), 0.1 * std(x(2, :), 1), name{1});
end
end

function [x, fs] = sample_record(tc, name)
% data (channels x samples, arbitrary units) and fs (Hz) of a sample record
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))); % the repository root
f = fullfile(root, 'datasets', 'sample-data', [name '.mat']);
tc.assumeTrue(exist(f, 'file') == 2, 'datasets/ not available');
d = load(f, 'data', 'fs');
x = double(d.data); fs = double(d.fs);
end

function p = line_power(x, fs, f0)
% power (units of x squared) of the sinusoid at f0 (Hz) of the least-squares fit of a sinusoid and an offset
n = (0 : numel(x) - 1)';
c = [cos(2*pi*f0*n/fs), sin(2*pi*f0*n/fs), ones(numel(x), 1)] \ x(:);
p = (c(1)^2 + c(2)^2) / 2;
end
