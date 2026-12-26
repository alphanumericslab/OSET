function ecg_strip_viewer_multichannel(data, fs, varargin)
% ecg_strip_viewer_multichannel - Multilead ECG overview with the heart rate and average beats of a reference lead.
%
%   Plots, in one landscape figure, a short time window of every lead in a
%   grid and, below it, three panels for a reference lead: the beat-to-beat
%   heart rate, a long strip with the detected R-peaks, and the ensemble of
%   all beats with their robust mean and median. It is meant for a quick
%   visual check of a multilead ECG (signal quality, rhythm, beat
%   morphology and the reliability of the R-peak detection).
%
%   The R-peaks of the reference lead are detected with peak_det_likelihood
%   (default parameters). The heart rate is 60*fs/RR (BPM) for each pair of
%   consecutive R-peaks within the long window, plotted at the second peak.
%   For the average beat, every beat is cut out around its R-peak
%   (event_stacker) with a window of 1.05 times the median RR interval,
%   rounded to an odd number of samples so that the R-peak is the center
%   sample, and the ensemble is averaged by robust weighted averaging
%   (robust_weighted_average): each beat is weighted by the inverse of its
%   residual variance about the ensemble mean, so noisy or ectopic beats
%   count less [1]. The 'Median' curve is the same weighted average with the
%   residuals taken about the sample-wise median beat (less sensitive to
%   outlier beats).
%
% Syntax:
%   ecg_strip_viewer_multichannel(data, fs)
%   ecg_strip_viewer_multichannel(data, fs, ch_names, ref_ch, t1_small, t2_small, t1_long, t2_long, Title)
%
% Inputs:
%   data: Multilead ECG (leads x samples), one lead per row. Any number of
%       leads: the leads are arranged in a grid of about 1.5 columns per row
%       (1 x 3 for 3 leads, 2 x 3 for 6, 3 x 4 for 12, 3 x 5 for 15). A
%       vector (any orientation) is one lead.
%       Any amplitude unit (plotted as given; the y-axes carry no unit).
%   fs: Sampling frequency (Hz).
%   ch_names (optional): Cell array of lead names, one per row of data,
%       shown as 'Lead <name>' on the y-axes. Default: the lead numbers.
%   ref_ch (optional): Index (1-based row of data) of the reference lead of
%       the heart rate, long strip and average-beat panels. Default: 1.
%   t1_small, t2_small (optional): Time span (s) of the short strips of all
%       leads. Default: 0 to 3 s.
%   t1_long, t2_long (optional): Time span (s) of the long strip and of the
%       heart rate panel. Default: 0 to 10 s.
%   Title (optional): Figure title. Default: '' (no title).
%   Empty inputs ([]) take their default values.
%
% Outputs:
%   None. A new 2000 x 900-pixel figure is created.
%
% Requirements:
%   Signal Processing Toolbox (via peak_det_likelihood)
%   Wavelet Toolbox (via peak_det_likelihood): with the default filter_type of peak_det_likelihood
%
% Notes:
%   - The R-peaks and the average beats are computed on the whole reference
%     lead; only the heart rate and long strip are limited to the long
%     window.
%   - The time spans are clipped to the signal: each window runs from the
%     first sample at or after its start time to the last sample at or
%     before its end time. A long window that contains no sample gives an
%     error; an empty short window leaves the lead panels empty.
%   - Beats near the signal edges are zero-padded by event_stacker.
%   - The font size is 14 points up to 16 leads and decreases (down to 8)
%     for more leads. The average-beat panel spans the last lead column(s),
%     at least 0.14 of the figure width (0.25 when the columns are wide).
%
% Example:
%   % Overview of a 12-lead ECG (rows = leads, in mV, fs = 500 Hz), lead II
%   % as the reference, 2.5 s strips and a 10 s rhythm strip
%   leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
%   ecg_strip_viewer_multichannel(ecg, 500, leads, 2, 0, 2.5, 0, 10, 'Record 100');
%
% References:
%   [1] J. M. Leski, "Robust weighted averaging," IEEE Trans. Biomed. Eng.,
%       vol. 49, no. 8, pp. 796-804, 2002. doi:10.1109/TBME.2002.800757
%
% Revision History:
%   2022: First release
%   2023: Renamed from deprecated version MultiLeadECGPlotter
%   2026: Any number of leads (the grid was defined for 1, 3, 6, 12 or 15
%       leads only, and one lead failed); panel positions computed from the
%       grid; smaller font for more than 16 leads; default lead names are
%       the lead numbers; average-beat axis with 10% margins of the range
%       (1.1 times the extrema clipped averages that stay above zero)
%   2026: The average-beat time axis puts the R-peak (center sample) at 0 ms
%       (it was half a sample early)
%   2026 (v5.1.0): A vector data of any orientation is one lead (a column
%       was taken as one-sample leads and failed)
%
% Authors:
%   Reza Sameni, 2022-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isvector(data)
    data = data(:)'; % a vector of any orientation is one lead
end

% Optional inputs; empty inputs take the defaults
if nargin > 2 && ~isempty(varargin{1})
    ch_names = varargin{1};
else
    ch_names = arrayfun(@num2str, 1 : size(data, 1), 'UniformOutput', false);
end

if nargin > 3 && ~isempty(varargin{2})
    ref_ch = varargin{2};
else
    ref_ch = 1;
end

if nargin > 4 && ~isempty(varargin{3})
    t1_small = varargin{3};
else
    t1_small = 0.0;
end

if nargin > 5 && ~isempty(varargin{4})
    t2_small = varargin{4};
else
    t2_small = 3.0;
end

if nargin > 6 && ~isempty(varargin{5})
    t1_long = varargin{5};
else
    t1_long = 0.0;
end

if nargin > 7 && ~isempty(varargin{6})
    t2_long = varargin{6};
else
    t2_long = 10.0;
end

if nargin > 8 && ~isempty(varargin{7})
    Title = varargin{7};
else
    Title = '';
end

% Figure position and size (pixels)
fig_left = 100;
fig_bottom = 100;
fig_width = 2000;
fig_height = 900;

% R-peaks of the reference lead (default detector parameters), over the whole record
[~, peak_indexes, ~] = peak_det_likelihood(data(ref_ch, :), fs);

% Beat window: 1.05 times the median RR interval (the signal edges count as
% events, so a record with a single beat still has a width), made odd so
% that the R-peak is the center sample
event_width = round(1.05 * median(diff([1, peak_indexes, size(data, 2)])));
if mod(event_width, 2) == 0
    event_width = event_width + 1;
end

% Stack the beats around their R-peaks and average them: robust weighted
% mean and median (weights inversely proportional to each beat's residual
% variance about the mean or the median beat)
stacked_beats = event_stacker(data(ref_ch, :), peak_indexes, event_width);
[ECG_mean, ~, ECG_median] = robust_weighted_average(stacked_beats);

figure('Position', [fig_left, fig_bottom, fig_width, fig_height],'PaperUnits', 'points', 'PaperOrientation', 'landscape');

% Sample ranges of the short and long windows (clipped to the signal) and
% the R-peaks within the long window
t = (0 : size(data, 2) - 1)/fs;
n1_small = find(t >= t1_small, 1, 'first');
n2_small = find(t <= t2_small, 1, 'last');
n1_long = find(t >= t1_long, 1, 'first');
n2_long = find(t <= t2_long, 1, 'last');
peak_indexes_long = peak_indexes(find(peak_indexes >= n1_long, 1, 'first') : find(peak_indexes <= n2_long, 1, 'last'));
num_channels = size(data, 1);
[lead_pos, hr_pos, long_pos, avg_pos, font_size] = strip_layout(num_channels, ~isempty(Title));

% Short strips of all leads, one panel per lead
for ch = 1 : num_channels
    subplot('Position', lead_pos(ch, :));
    plot(t(n1_small:n2_small), data(ch, n1_small:n2_small), 'color', 'k', 'linewidth', 1);
    grid
    ylabel(['Lead ' ch_names{ch}]);
    set(gca, 'fontsize', font_size);
    axis tight
end

% Heart rate (BPM) from consecutive RR intervals, plotted at the second R-peak
% of each pair, on the same time axis as the long strip below
lead = 0; % time shift of the heart rate axis (none)
RR = 60.0 * fs ./ diff(peak_indexes_long);
subplot('Position', hr_pos);
plot(t(peak_indexes_long(2:end)) - lead, RR, 'k')
hold on
plot(t(peak_indexes_long(2:end)) - lead, RR, 'ro', 'markersize', 14)
grid
set(gca, 'fontsize', font_size);
hold off
ylabel('HR (BPM)');
aa = axis;
aa(1) = t(n1_long) - lead;
aa(2) = t(n2_long) - lead;
axis(aa);
xticklabels([]) % shares the time axis of the long strip

% Long strip of the reference lead with its R-peaks
subplot('Position', long_pos);
plot(t(n1_long:n2_long), data(ref_ch, n1_long:n2_long), 'color', 'k', 'linewidth', 1);
hold on
plot(t(peak_indexes_long), data(ref_ch, peak_indexes_long), 'ro', 'markersize', 14)
grid
set(gca, 'fontsize', font_size);
hold off
ylabel(['Lead ' ch_names{ref_ch}]);
xlabel('time (s)');
axis tight

% All beats of the reference lead with their robust mean and median, on a
% time axis (ms) centered on the R-peak (the center sample of the odd-length
% stacked beats, event_stacker)
lgnd = {};
event_width = size(stacked_beats, 2);
tm = 1000.0 * ((0 : event_width - 1) - (event_width - 1)/2)/fs;
subplot('Position', avg_pos);
plot(tm, ECG_median, 'linewidth', 3); lgnd = cat(2, lgnd, 'Median');
hold on
plot(tm, ECG_mean, 'linewidth', 3); lgnd = cat(2, lgnd, 'Mean');
plot(tm, stacked_beats', 'color', 0.7*ones(1, 3)); lgnd = cat(2, lgnd, 'All beats');
legend(lgnd, 'Location', 'Best');
grid
% Reverse the stacking order so that the averages are drawn over the beats
chi = get(gca, 'Children');
set(gca, 'Children',flipud(chi));
xlabel('time (ms)');
ylabel(['Lead ' ch_names{ref_ch}]);
set(gca, 'fontsize', font_size)
set(gca, 'box', 'on')
% Amplitude axis: range of the averages with 10% margins (eps guards a flat average)
lo = min([ECG_mean, ECG_median]);
hi = max([ECG_mean, ECG_median]);
pad = 0.1 * max(hi - lo, eps(max(abs([lo, hi])) + 1));
axis([tm(1), tm(end), lo - pad, hi + pad]);

sgtitle(Title, 'fontsize', 18)
end

function [lead_pos, hr_pos, long_pos, avg_pos, font_size] = strip_layout(n, has_title)
% strip_layout - Panel positions of the viewer, in normalized figure units
% [left, bottom, width, height]. The n leads fill a grid of about 1.5
% columns per row (rows = round(sqrt(n/1.5)), which gives the usual 1 x 3,
% 2 x 3, 3 x 4 and 3 x 5 layouts for 3, 6, 12 and 15 leads) in the upper
% part of the figure; below it, the heart rate and the long strip span the
% left part and the average beats the right part, aligned with the last
% lead column(s). lead_pos is n x 4 (row-wise order of the leads),
% font_size is 14 up to 16 leads and decreases (down to 8) beyond, and
% has_title leaves room for the figure title.
rows = max(1, round(sqrt(n / 1.5)));
cols = ceil(n / rows);
font_size = max(8, round(14 * sqrt(15 / max(n, 15)))); % 14 up to 16 leads
left = 0.05; right = 0.98; gap_x = 0.045; gap_y = 0.045;
top = 0.95 - 0.04 * has_title; % room for the title
bottom_top = 0.27; % top of the heart rate panel
lead_bottom = bottom_top + 0.06; % room for the time ticks of the lowest leads
col_w = (right - left - (cols - 1) * gap_x) / cols;
row_h = (top - lead_bottom - (rows - 1) * gap_y) / rows;
% Lead panels, row by row from the top
lead_pos = zeros(n, 4);
for k = 1 : n
    r = ceil(k / cols);
    c = k - (r - 1) * cols;
    lead_pos(k, :) = [left + (c - 1) * (col_w + gap_x), top - r * row_h - (r - 1) * gap_y, col_w, row_h];
end
% Width of the average-beat panel: whole lead columns, so that it lines up with the grid
if col_w > 0.3 % few wide columns (1, 2 or 4 leads): a fixed width
    avg_w = 0.25;
else % the last columns, at least 0.14 wide
    k = ceil((0.14 + gap_x) / (col_w + gap_x));
    avg_w = k * col_w + (k - 1) * gap_x;
end
avg_pos = [right - avg_w, 0.05, avg_w, bottom_top - 0.05];
strip_w = right - avg_w - gap_x - left;
hr_pos = [left, 0.21, strip_w, bottom_top - 0.21];
long_pos = [left, 0.05, strip_w, 0.12];
end
