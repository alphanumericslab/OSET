function tests = test_plot
% Plotting tools: smoke tests (figures are created and closed, the PDF is written)
tests = functiontests(localfunctions);
end

function setup(tc)
tc.TestData.folder = tempname; mkdir(tc.TestData.folder);
tc.TestData.cwd = cd(tc.TestData.folder);
tc.TestData.vis = get(0, 'DefaultFigureVisible'); set(0, 'DefaultFigureVisible', 'off');
x = ecg_like(250, 12, 1.2);
tc.TestData.leads = [x; 0.6 * x; -0.4 * x];
end

function teardown(tc)
close all; set(0, 'DefaultFigureVisible', tc.TestData.vis);
cd(tc.TestData.cwd); rmdir(tc.TestData.folder, 's');
end

function test_plot_multichannel_data(tc)
n0 = numel(findall(0, 'type', 'figure'));
plot_multichannel_data(tc.TestData.leads', 2, 'r', 250, 'test');
tc.verifyEqual(numel(findall(0, 'type', 'figure')) - n0, 2);
% fs has no default
tc.verifyError(@() plot_multichannel_data(tc.TestData.leads, 2), 'plot_multichannel_data:fs');
tc.verifyError(@() plot_multichannel_data(tc.TestData.leads, 2, 'r', []), 'plot_multichannel_data:fs');
tc.verifyError(@() plot_multichannel_data(tc.TestData.leads, 2, 'r', 0), 'plot_multichannel_data:fs');
% 14 in wide, 1.3 in per panel; the last (partial) figure has a time label too
close all
plot_multichannel_data(tc.TestData.leads', 2, 'r', 250, 'test');
h = gcf;
h.Units = 'inches';
tc.verifyEqual(h.Position(3:4), [14, 2 * 1.3 + 1], 'AbsTol', 1e-6);
ax = findall(h, 'type', 'axes');
tc.verifyEqual(ax(1).XLabel.String, 'Time (s)');
% optional time window (s): only the samples with t1 <= t <= t2 are plotted
close all
plot_multichannel_data(tc.TestData.leads, 3, [], 250, [], [1 2]);
ax = findall(gcf, 'type', 'axes'); % last created first
ln = findall(ax(1), 'type', 'line');
tc.verifyEqual([ln.XData(1), ln.XData(end), numel(ln.XData)], [1, 2, 251], 'AbsTol', 1e-12);
tc.verifyEqual(ln.YData, tc.TestData.leads(3, 251:501), 'AbsTol', 1e-12);
close all
plot_multichannel_data(tc.TestData.leads, 3, [], 250, [], []); % empty: the whole record
ln = findall(findall(gcf, 'type', 'axes'), 'type', 'line');
tc.verifyEqual(numel(ln(1).XData), size(tc.TestData.leads, 2));
tc.verifyError(@() plot_multichannel_data(tc.TestData.leads, 3, [], 250, [], [2 1]), 'plot_multichannel_data:time_window');
tc.verifyError(@() plot_multichannel_data(tc.TestData.leads, 3, [], 250, [], [1e6 2e6]), 'plot_multichannel_data:time_window');
close all
end

function test_strip_viewers(tc)
L = tc.TestData.leads;
ecg_strip_viewer_multichannel(L, 250, {'I', 'II', 'III'}, 2, 0, 3, 0, 10, 'demo');
tc.verifyEqual(numel(findall(gcf, 'type', 'axes')), 6);
% open item 33: any number of leads, panels inside the figure and not overlapping
for n = [1 2 5 16]
    M = repmat(L, ceil(n / size(L, 1)), 1);
    close all
    ecg_strip_viewer_multichannel(M(1 : n, :), 250, [], 1, 0, 3, 0, 10, repmat('t', 1, n > 2));
    ax = findall(gcf, 'type', 'axes');
    tc.verifyEqual(numel(ax), n + 3);
    pos = vertcat(ax.Position);
    tc.verifyTrue(all(pos(:, 1) >= 0 & pos(:, 2) >= 0 & sum(pos(:, [1 3]), 2) <= 1 & sum(pos(:, [2 4]), 2) <= 1));
    for a = 1 : n + 3
        for b = a + 1 : n + 3
            w = min(sum(pos(a, [1 3])), sum(pos(b, [1 3]))) - max(pos(a, 1), pos(b, 1));
            h = min(sum(pos(a, [2 4])), sum(pos(b, [2 4]))) - max(pos(a, 2), pos(b, 2));
            tc.verifyFalse(w > 1e-9 && h > 1e-9, sprintf('%d leads: panels %d and %d overlap', n, a, b));
        end
    end
    tc.verifyEqual(max(sum(pos(:, [1 3]), 2)), 0.98, 'AbsTol', 1e-9); % the average beats end with the grid
    labels = arrayfun(@(x) x.YLabel.String, ax, 'UniformOutput', false);
    tc.verifyTrue(ismember(sprintf('Lead %d', n), labels)); % default names: the lead numbers
end
close all
ecg_strip_viewer_standard_grid(L, 250, {'I', 'II', 'III'}, 1, 1, 3, 'grid');
tc.verifyTrue(isfile('LandscapePage.pdf'));
close all
ecg_strip_viewer_standard_grid(L, 250, {'I', 'II', 'III'}, 1, 1, 3, 'grid', fullfile(tc.TestData.folder, 'grid.pdf')); % pdf_path
tc.verifyTrue(isfile(fullfile(tc.TestData.folder, 'grid.pdf')));
delete('LandscapePage.pdf'); close all
ecg_strip_viewer_standard_grid(L, 250, {'I', 'II', 'III'}, 1, 1, 3, 'grid', []); % no PDF
tc.verifyFalse(isfile('LandscapePage.pdf'));
tc.verifyEqual(numel(findall(gcf, 'type', 'line')), 3 + 3); % 3 short strips, long strip, R-peaks, pulse
tc.verifyError(@() ecg_strip_viewer_standard_grid(L, 250, {'I', 'II', 'III'}, 1, 1, 30, ''), ?MException);
end
