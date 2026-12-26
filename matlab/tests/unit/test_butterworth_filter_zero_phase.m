function tests = test_butterworth_filter_zero_phase
% Unit tests of butterworth_filter_zero_phase (mirroring python/tests/unit/test_butterworth_filter_zero_phase.py):
% identical to the direct compat calls (scipy_butter_sos, scipy_sosfiltfilt with odd padding of
% min(N - 1, floor(3 fs)) samples), the other padtypes, the forward-backward magnitude response |H|^2, zero phase
% (a symmetric pulse stays centered), vectors of either orientation, short and empty records, and parameter
% validation.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.TestData.fs = 500;
rs = RandStream('mt19937ar', 'Seed', 0);
tc.TestData.X = randn(rs, 3, 2000);
end

function y = direct(x, fs, cutoff, btype, order, pad_s)
% the compat calls, channel by channel along the rows (odd padding)
sos = scipy_butter_sos(order, cutoff / (fs / 2), btype);
padlen = min(size(x, 2) - 1, floor(pad_s * fs + 1e-9));
y = zeros(size(x));
for c = 1 : size(x, 1)
    y(c, :) = scipy_sosfiltfilt(sos, x(c, :), padlen);
end
end

function test_known_answer_compat(tc)
fs = tc.TestData.fs; X = tc.TestData.X;
cases = {'lowpass', 40; 'highpass', 0.5; 'bandpass', [5 30]; 'bandstop', [45 55]};
for i = 1 : size(cases, 1)
    [b, c] = cases{i, :};
    tc.verifyEqual(butterworth_filter_zero_phase(X, fs, c, btype=b), direct(X, fs, c, b, 2, 3));
    tc.verifyEqual(butterworth_filter_zero_phase(X, fs, c, btype=b, order=4, pad_s=0.5), direct(X, fs, c, b, 4, 0.5));
end
end

function test_padtypes(tc)
% even and constant padding: the filter without padding (padtype []) on the record extended by hand, cut back
fs = tc.TestData.fs; x = tc.TestData.X(1, 1 : 600); e = 250; n = numel(x);
ext = {[x(e + 1 : -1 : 2), x, x(n - 1 : -1 : n - e)], [repmat(x(1), 1, e), x, repmat(x(n), 1, e)]};
types = {'even', 'constant'};
for i = 1 : 2
    y = butterworth_filter_zero_phase(x, fs, 1.0, btype='highpass', order=3, pad_s=0.5, padtype=types{i});
    u = butterworth_filter_zero_phase(ext{i}, fs, 1.0, btype='highpass', order=3, padtype=[]);
    tc.verifyEqual(y, u(e + 1 : end - e));
end
% padtype [] ignores pad_s
tc.verifyEqual(butterworth_filter_zero_phase(x, fs, 1.0, padtype=[], pad_s=0.2), ...
    butterworth_filter_zero_phase(x, fs, 1.0, padtype=[], pad_s=0));
end

function test_padding_capped_at_n_minus_1(tc)
fs = tc.TestData.fs; x = tc.TestData.X(:, 1 : 700);   % 1.4 s: the 3 s padding is capped at 699 samples
tc.verifyEqual(butterworth_filter_zero_phase(x, fs, 0.5, btype='highpass'), direct(x, fs, 0.5, 'highpass', 2, 699 / fs));
end

function test_frequency_response_is_the_squared_single_pass(tc)
fs = tc.TestData.fs; t = (0 : 20 * fs - 1) / fs;          % 20 s
f_test = [1 10 40 50 100];                                % Hz
mid = 5 * fs + 1 : 15 * fs;                               % away from the end transients
cases = {'lowpass', 40; 'highpass', 2; 'bandpass', [5 30]; 'bandstop', [45 55]};
for i = 1 : size(cases, 1)
    [b, c] = cases{i, :};
    sos = scipy_butter_sos(2, c / (fs / 2), b);
    for f = f_test
        zf = exp(1j * 2 * pi * f / fs);
        h = prod((sos(:, 1) + sos(:, 2) / zf + sos(:, 3) / zf ^ 2) ./ (1 + sos(:, 5) / zf + sos(:, 6) / zf ^ 2));
        y = butterworth_filter_zero_phase(cos(2 * pi * f * t), fs, c, btype=b);
        tc.verifyEqual(max(abs(y(mid))), abs(h) ^ 2, 'AbsTol', 2e-3);
    end
end
end

function test_minus_6_db_at_the_cutoff(tc)
fs = tc.TestData.fs; t = (0 : 20 * fs - 1) / fs;
y = butterworth_filter_zero_phase(cos(2 * pi * 40 * t), fs, 40);
tc.verifyEqual(max(abs(y(2501 : 7500))), 0.5, 'AbsTol', 1e-3);
end

function test_zero_phase_symmetric_pulse_stays_centred(tc)
fs = tc.TestData.fs; n = 0 : 4000; c = 2000;            % pulse center (0-based sample)
x = exp(-0.5 * ((n - c) / 10) .^ 2);
cases = {'lowpass', 20; 'highpass', 1; 'bandpass', [2 30]};
for i = 1 : size(cases, 1)
    y = butterworth_filter_zero_phase(x, fs, cases{i, 2}, btype=cases{i, 1});
    [~, k] = max(y);
    tc.verifyEqual(k, c + 1);                             % lag 0 samples (1-based index)
    tc.verifyEqual(y, fliplr(y), 'AbsTol', 1e-9);         % symmetric about the center
end
end

function test_vector_orientations_and_matrix_rows(tc)
fs = tc.TestData.fs; X = tc.TestData.X; x = X(1, :);
y = butterworth_filter_zero_phase(x, fs, 40);
tc.verifySize(y, size(x));
tc.verifyEqual(butterworth_filter_zero_phase(x', fs, 40), y');
Y = butterworth_filter_zero_phase(X, fs, 40);
tc.verifyEqual(Y(1, :), y);
tc.verifyEqual(butterworth_filter_zero_phase(X', fs, 40, axis=1)', Y);   % Python axis 0 = MATLAB dimension 1
tc.verifyEqual(butterworth_filter_zero_phase(X, fs, 40, axis=2), Y);
end

function test_short_records(tc)
fs = tc.TestData.fs; X = tc.TestData.X;
for n = [1 2 5 12]
    x = X(:, 1 : n);
    y = butterworth_filter_zero_phase(x, fs, 0.5, btype='highpass', axis=2);   % (3 x 1): channels, not a column
    tc.verifySize(y, size(x)); tc.verifyTrue(all(isfinite(y(:))));
    tc.verifyEqual(y, direct(x, fs, 0.5, 'highpass', 2, (n - 1) / fs));
end
% without the axis, a (3 x 1) matrix is a column vector of 3 samples
tc.verifyEqual(butterworth_filter_zero_phase(X(:, 1), fs, 0.5, btype='highpass'), ...
    butterworth_filter_zero_phase(X(:, 1)', fs, 0.5, btype='highpass')');
end

function test_empty_record_is_an_error(tc)
for x = {zeros(1, 0), zeros(2, 0)}
    tc.verifyError(@() butterworth_filter_zero_phase(x{1}, 500, 40), 'butterworth_filter_zero_phase:empty');
end
end

function test_parameter_validation(tc)
X = tc.TestData.X;
bad = {{0, 40, {}}, 'fs'; {NaN, 40, {}}, 'fs'; {500, 0, {}}, 'cutoff_range'; {500, 250, {}}, 'cutoff_range'; ...
    {500, [5 30], {}}, 'cutoff_size'; {500, 40, {'btype', 'bandpass'}}, 'cutoff_size'; ...
    {500, [30 5], {'btype', 'bandpass'}}, 'cutoff_order'; {500, 40, {'btype', 'low'}}, 'btype'; ...
    {500, 40, {'order', 0}}, 'order'; {500, 40, {'order', 2.5}}, 'order'; {500, 40, {'order', true}}, 'order'; ...
    {500, 40, {'order', NaN}}, 'order'; {500, 40, {'order', Inf}}, 'order'; {500, 40, {'order', '2'}}, 'order'; ...
    {500, 40, {'pad_s', -1}}, 'pad_s'; ...
    {500, 40, {'padtype', 'zero'}}, 'padtype'; {500, 40, {'axis', 3}}, 'axis'};
for i = 1 : size(bad, 1)
    a = bad{i, 1};
    tc.verifyError(@() butterworth_filter_zero_phase(X, a{1}, a{2}, a{3}{:}), ...
        ['butterworth_filter_zero_phase:' bad{i, 2}]);
end
end

function test_integer_class_order_is_the_double_order(tc)
% an order of an integer class: the same filter as the double (Python: a whole float order 2.0 as the int 2)
X = tc.TestData.X;
tc.verifyEqual(butterworth_filter_zero_phase(X, 500, 40, order=int32(2)), butterworth_filter_zero_phase(X, 500, 40, order=2));
end

function test_exact_design_cutoff_for_minus_3_db_zero_phase(tc)
% audit 07-07 (v5.1.0): the help gives the design cutoff that puts the -3 dB point of the
% forward-backward filter at fc exactly (on the prewarped frequency); fc/k and fc*k are its
% approximation for fc << fs/2
fs = 500; t = (0 : 19999)/fs; m = 5001 : 15000;
for fc = [40 150]
    x = cos(2*pi*fc*t);
    for order = [1 2 4]
        k = (sqrt(2) - 1)^(1/(2*order));
        design = {'lowpass', fs/pi*atan(tan(pi*fc/fs)/k), fc/k; 'highpass', fs/pi*atan(tan(pi*fc/fs)*k), fc*k};
        for b = 1 : 2
            y = butterworth_filter_zero_phase(x, fs, design{b, 2}, btype=design{b, 1}, order=order);
            tc.verifyEqual(sqrt(mean(y(m).^2)/mean(x(m).^2)), 1/sqrt(2), 'AbsTol', 1e-6);
            y = butterworth_filter_zero_phase(x, fs, design{b, 3}, btype=design{b, 1}, order=order);
            tc.verifyGreaterThan(abs(sqrt(mean(y(m).^2)/mean(x(m).^2)) - 1/sqrt(2)), 1e-3);
        end
    end
end
end
