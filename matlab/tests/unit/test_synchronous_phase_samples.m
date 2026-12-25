function tests = test_synchronous_phase_samples
% test_synchronous_phase_samples - unit tests of synchronous_phase_samples: on a regular rhythm each sample maps to the
%   same phase in the next beat, and too few R-peaks are rejected.
tests = functiontests(localfunctions);
end

function test_regular_rhythm_maps_to_next_beat(tc)
peaks = zeros(1, 100); peaks([11 31 51 71]) = 1;
[T0, T1] = synchronous_phase_samples(peaks);
tc.verifyEqual(T0, 11 : 51);
tc.verifyEqual(T1, T0 + 20);
end

function test_too_few_peaks(tc)
[T0, T1] = synchronous_phase_samples([0 1 0 1 0]);
tc.verifyEmpty(T0); tc.verifyEmpty(T1);
end

function test_phase_mode_maps_to_next_beat_up_to_the_signal_end(tc)
% regular rhythm: every sample maps one period ahead, also in the last beat (T1 was
% limited to length(T1) instead of the signal length)
peaks = zeros(1, 100); peaks([11 31 51 71 91]) = 1;
[T0, T1] = synchronous_phase_samples(peaks, phase_calculator(peaks));
tc.verifyEqual(T0, 1 : 80);
tc.verifyEqual(T1, T0 + 20);
% irregular rhythm: the lag stays within the RR range
peaks = zeros(1, 130); peaks([11 31 53 73 95 115]) = 1;
[T0, T1] = synchronous_phase_samples(peaks, phase_calculator(peaks));
tc.verifyLessThanOrEqual(max(T1), 130);
tc.verifyGreaterThanOrEqual(min(T1 - T0), 19); tc.verifyLessThanOrEqual(max(T1 - T0), 23);
end

function test_phase_difference_is_wrapped(tc)
% matlab_issues item 65: pi - 0.01 is closest to -pi + 0.005 (circular distance 0.015), not
% to pi - 0.3
peaks = zeros(1, 130); peaks([11 31 53 73 95 115]) = 1;
phase = zeros(1, 130); phase(1) = pi - 0.01; phase(21) = -pi + 0.005; phase(23) = pi - 0.3;
[~, T1] = synchronous_phase_samples(peaks, phase);
tc.verifyEqual(T1(1), 21);
[~, T1] = find_in_phase_samples(peaks, phase);
tc.verifyEqual(T1(1), 21);
end
