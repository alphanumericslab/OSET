function tests = test_t1b_strip_grid
% ecg_strip_viewer_standard_grid: the short strips stay inside the page (tracker item 200)
tests = functiontests(localfunctions);
end

function x = leads(n_leads, seconds, fs)
% Gaussian pulses at 1.2 Hz (amplitude 1 mV), one row per lead (mV)
t = (0 : round(seconds*fs) - 1)/fs; x = zeros(size(t));
for c = 0.3 : 1/1.2 : seconds - eps, x = x + exp(-((t - c)/0.02).^2); end
x = repmat(x, n_leads, 1);
end

function test_strips_inside_the_x_limits(tc)
% 12 leads (3 x 4), 10 s: four 4 s strips are wider than the rhythm strip
fs = 250;
names = arrayfun(@(k) sprintf('L%d', k), 0 : 11, 'UniformOutput', false);
for t2_small = [2.5 4.0]
    close all
    ecg_strip_viewer_standard_grid(leads(12, 10, fs), fs, names, 2, 0, t2_small, 'grid', []);
    ax = gca; xl = xlim(ax);
    ln = findall(ax, 'type', 'line');
    for k = 1 : numel(ln)
        tc.verifyGreaterThanOrEqual(min(ln(k).XData), xl(1));
        tc.verifyLessThanOrEqual(max(ln(k).XData), xl(2), sprintf('t2_small = %g', t2_small));
    end
end
close all
end

function test_strips_start_at_their_place_whatever_t1_small(tc)
% The short strips are drawn from their first sample: t1_small = 5 s places
% them where t1_small = 0 does (they were shifted right by t1_small and clipped)
fs = 250;
names = arrayfun(@(k) sprintf('L%d', k), 0 : 11, 'UniformOutput', false);
spans = [0 2.5; 5 7.5];
starts = zeros(2, 12);
for r = 1 : 2
    close all
    ecg_strip_viewer_standard_grid(leads(12, 10, fs), fs, names, 2, spans(r, 1), spans(r, 2), 'grid', []);
    ax = gca; xl = xlim(ax);
    ln = flipud(findall(ax, 'type', 'line')); % creation order
    for k = 1 : numel(ln)
        tc.verifyGreaterThanOrEqual(min(ln(k).XData), xl(1));
        tc.verifyLessThanOrEqual(max(ln(k).XData), xl(2));
    end
    starts(r, :) = arrayfun(@(k) ln(k).XData(1), 1 : 12);
end
tc.verifyEqual(starts(2, :), starts(1, :), 'AbsTol', 1e-12);
close all
end

function test_title_is_optional(tc)
% Title may be left out (default '', no title), as in Python; the default PDF goes to a
% temporary working folder
tc.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
fs = 500;
names = arrayfun(@(k) sprintf('L%d', k), 0 : 11, 'UniformOutput', false);
close all
ecg_strip_viewer_standard_grid(leads(12, 10, fs), fs, names, 2, 0, 2.5);
tc.verifyTrue(isfile('LandscapePage.pdf'));
close all
ecg_strip_viewer_standard_grid(leads(12, 10, fs), fs, names, 2, 0, 2.5, [], []);
close all
end
