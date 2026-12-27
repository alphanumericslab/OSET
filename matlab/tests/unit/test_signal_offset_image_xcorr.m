function tests = test_signal_offset_image_xcorr
% Unit tests of signal_offset_image_xcorr (mirroring python/tests/unit/test_signal_offset_image_xcorr.py): known
% delays and amplitude offsets of an ECG-like signal with noise and a missing segment, robustness to outliers
% (against the difference of the means), signals of different lengths, the options, vectors of any orientation,
% and input validation.
tests = functiontests(localfunctions);
end

function ref = reference()
% 700 samples at 250 Hz of an ECG-like signal: four beats with P, R and T waves (amplitude 1)
t = (0 : 899)/250;
ecg = zeros(1, 900);
for k = [0.4 1.25 2.2 3.1]
    ecg = ecg + exp(-(t - k).^2/(2*0.012^2)) + 0.15*exp(-(t - k + 0.17).^2/(2*0.03^2)) ...
        + 0.3*exp(-(t - k - 0.28).^2/(2*0.05^2));
end
ref = ecg(101 : 800);
end

function x = shifted(ref, lag, offset)
% Copy of ref delayed by lag samples (cut for a negative lag) and shifted by offset, with uniform noise
if lag >= 0
    x = [nan(1, lag), ref];
else
    x = ref(1 - lag : end);
end
rng(1);
x = x + offset + 0.02*(rand(1, numel(x)) - 0.5);
end

function test_known_offsets(tc)
ref = reference();
cases = [190 0.73; -60 -0.4; 0 0];
for k = 1 : 3
    lag = cases(k, 1); offset = cases(k, 2);
    x = shifted(ref, lag, offset);
    x(301 : 380) = NaN;  % a missing segment
    [time_offset, amp_offset, amp_offset_mean] = signal_offset_image_xcorr(ref, x);
    tc.verifyEqual(time_offset, lag);
    tc.verifyLessThan(abs(amp_offset - offset), 0.01);
    tc.verifyLessThan(abs(amp_offset_mean - offset), 0.002);
    if offset >= 0  % the offset of the correlation is a multiple of the level spacing
        step = (max(x) - min(min(ref), min(x)))/511;
        tc.verifyLessThan(abs(amp_offset/step - round(amp_offset/step)), 1e-6);
    end
    % x(n + time_offset) matches x_ref(n)
    n = max(1, 1 - lag) : min(numel(ref), numel(x) - lag);
    tc.verifyLessThan(max(abs(x(n + lag) - amp_offset_mean - ref(n))), 0.02);
end
end

function test_robust_to_outliers(tc)
ref = reference();
x = shifted(ref, 25, 0.3);
x(1 : 20 : end) = x(1 : 20 : end) + 5;  % 5 % of the samples are outliers
[time_offset, amp_offset, amp_offset_mean] = signal_offset_image_xcorr(ref, x);
tc.verifyEqual(time_offset, 25);
tc.verifyLessThan(abs(amp_offset - 0.3), 0.02);
tc.verifyGreaterThan(abs(amp_offset_mean - 0.3), 0.2);  % the mean difference is biased by the outliers
% a range that excludes the outliers gives a finer level spacing
[~, amp_offset] = signal_offset_image_xcorr(ref, x, [], [], [-0.5 2]);
tc.verifyLessThan(abs(amp_offset - 0.3), 0.01);
end

function test_amp_range_applies_to_the_three_outputs(tc)
% a sample outside the range does not enter the mean difference either
[a, b, c] = signal_offset_image_xcorr([0 1 2], [0 1 1000], 3, 0, [0 2]);
tc.verifyEqual([a b c], [0 0 0]);
[a, b, c] = signal_offset_image_xcorr([0 1 1000], [0 1 2], 3, 0, [0 2]);
tc.verifyEqual([a b c], [0 0 0]);
ref = reference();
x = shifted(ref, 25, 0.3);
x(1 : 20 : end) = x(1 : 20 : end) + 5;
[~, ~, c] = signal_offset_image_xcorr(ref, x, [], [], [-0.5 2]);
tc.verifyLessThan(abs(c - 0.3), 0.002);
% a range that holds all the samples of both signals changes nothing in the mean difference
x = shifted(ref, 25, 0.3);
[~, ~, c] = signal_offset_image_xcorr(ref, x, 512, 0.5, [-1 3]);
[~, ~, d] = signal_offset_image_xcorr(ref, x);
tc.verifyEqual(c, d);
% no sample of one signal inside the range
tc.verifyError(@() signal_offset_image_xcorr([0 1 2], [10 11 12], 3, 0, [0 2]), 'signal_offset_image_xcorr:empty');
tc.verifyError(@() signal_offset_image_xcorr([10 11 12], [0 1 2], 3, 0, [0 2]), 'signal_offset_image_xcorr:empty');
end

function test_help_example(tc)
% the example of the help, and the opposite direction
x_ref = sin(2*pi*(0 : 199).^2/8000);
[time_offset, amp_offset, amp_offset_mean] = signal_offset_image_xcorr(x_ref, x_ref(31 : end) + 0.5);
tc.verifyEqual(time_offset, -30);
tc.verifyEqual([amp_offset, amp_offset_mean], [0.5 0.5], 'AbsTol', 2.5/511);
tc.verifyEqual(amp_offset_mean, 0.5, 'AbsTol', 1e-12);
[time_offset, amp_offset, amp_offset_mean] = signal_offset_image_xcorr(x_ref(31 : end) + 0.5, x_ref);
tc.verifyEqual(time_offset, 30);
tc.verifyEqual(amp_offset, -0.5, 'AbsTol', 2.5/511);
tc.verifyEqual(amp_offset_mean, -0.5, 'AbsTol', 1e-12);
end

function test_options(tc)
ref = reference();
x = shifted(ref, 40, -0.25);
options = {{512, 0.5}, {128, 0}, {128, 1}, {1024, 0.5}, {256, 0.5, [-1 2]}};
for k = 1 : numel(options)
    [time_offset, amp_offset, amp_offset_mean] = signal_offset_image_xcorr(ref, x, options{k}{:});
    if numel(options{k}) == 3
        step = 3/255;
    else
        step = (max(ref) - min(x))/(options{k}{1} - 1);
    end
    tc.verifyEqual(time_offset, 40);
    tc.verifyLessThanOrEqual(abs(amp_offset + 0.25), max(step, 0.01));  % the level spacing or the noise
    tc.verifyLessThan(abs(amp_offset_mean + 0.25), 0.002);
end
% identical signals: zero offsets, also without blur (equal maxima are resolved by the smallest offsets)
[time_offset, amp_offset, amp_offset_mean] = signal_offset_image_xcorr(ref, ref, 64, 0);
tc.verifyEqual([time_offset, amp_offset, amp_offset_mean], [0 0 0]);
% a signal with one valid sample matches a reference sample of its level, within the level spacing
one = nan(1, 50);
one(11) = ref(101);
[~, ~, amp_offset_mean] = signal_offset_image_xcorr(ref, one, 64, 0);
tc.verifyLessThanOrEqual(abs(amp_offset_mean), (max(ref) - min(ref))/63);
end

function test_orientation(tc)
ref = reference();
x = shifted(ref, 12, 0.1);
[a, b, c] = signal_offset_image_xcorr(ref, x);
[d, e, f] = signal_offset_image_xcorr(ref', x);
tc.verifyEqual([d e f], [a b c]);
end

function test_bad_inputs(tc)
ref = reference();
tc.verifyError(@() signal_offset_image_xcorr(ones(2, 5), ref), 'signal_offset_image_xcorr:input');
tc.verifyError(@() signal_offset_image_xcorr(ref, ref, 1), 'signal_offset_image_xcorr:num_levels');
tc.verifyError(@() signal_offset_image_xcorr(ref, ref, 64, -1), 'signal_offset_image_xcorr:sigma');
tc.verifyError(@() signal_offset_image_xcorr(ref, nan(1, 10)), 'signal_offset_image_xcorr:empty');
tc.verifyError(@() signal_offset_image_xcorr(ones(1, 10), ones(1, 10)), 'signal_offset_image_xcorr:amp_range');
tc.verifyError(@() signal_offset_image_xcorr(ref, ref, 64, 0.5, [1 1]), 'signal_offset_image_xcorr:amp_range');
tc.verifyError(@() signal_offset_image_xcorr(ref, ref, 64, 0.5, [1 2 3]), 'signal_offset_image_xcorr:amp_range');
end

function test_infinite_samples_are_ignored_by_the_default_range(tc)
x_ref = sin(2*pi*(0 : 199).^2/8000);
x = x_ref(31 : end) + 0.5;
x([21 91]) = [Inf -Inf];
[time_offset, amp_offset, amp_offset_mean] = signal_offset_image_xcorr(x_ref, x);
tc.verifyEqual(time_offset, -30);
tc.verifyEqual(amp_offset, 0.5, 'AbsTol', 0.01);
tc.verifyEqual(amp_offset_mean, 0.5, 'AbsTol', 1e-12);
end
