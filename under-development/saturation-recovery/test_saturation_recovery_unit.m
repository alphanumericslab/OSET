function tests = test_saturation_recovery_unit
% Unit tests of saturation_recovery (under development; moved from matlab/tests/unit/test_misc.m)
tests = functiontests(localfunctions);
end

function setupOnce(tc) %#ok<INUSD>
addpath(fileparts(mfilename('fullpath')));
end

function test_recovers_a_clipped_sinusoid(tc)
t = (0 : 999) / 250;
s = min(max(sin(2*pi*2*t), -0.8), 0.8);
y = saturation_recovery(s, -0.79, 0.79, 30, [], 0.05); % thresholds inside the clipping level (TODO 1)
tc.verifyGreaterThan(max(y), 0.85);
lastwarn(''); w = warning('off', 'all'); saturation_recovery(s, -2, 2, 1, [], 0.05); warning(w);
tc.verifyNotEmpty(lastwarn); % not saturated: a warning
end
