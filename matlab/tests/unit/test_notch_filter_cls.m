function tests = test_notch_filter_cls
% test_notch_filter_cls - unit test of notch_filter_cls: a mains tone added to a signal is removed.
tests = functiontests(localfunctions);
end

function test_removes_mains_tone(tc)
fs = 500; f0 = 50;
x = sin(2*pi*f0*(0 : 399)/fs);
y = notch_filter_cls(x, f0/fs, 1e4);
tc.verifyLessThan(std(y(51 : end-50)), 0.05 * std(x));
tc.verifySize(y, size(x));
end
