function ecg_strip_viewer_standard_grid(data, fs, ch_names, ref_ch, t1_small, t2_small, Title, pdf_path)
% ecg_strip_viewer_standard_grid - Plot a multilead ECG on a standard ECG paper grid and print it to PDF.
%
%   Draws the leads as on a printed ECG: one set of axes with a grid of
%   0.2 s x 0.5 mV major squares (5 mm squares at the standard 25 mm/s and
%   10 mm/mV paper scale), the short strips of all leads arranged in rows and
%   columns, a long rhythm strip of a reference lead (the whole record)
%   with its R-peaks at the bottom, and a 1 mV / 0.2 s calibration pulse at
%   the end of the rhythm strip. The figure is then printed to a landscape
%   PDF file.
%
%   The leads are placed in the usual grids (1 x 1, 1 x 2, 1 x 3, 2 x 2,
%   2 x 3, 3 x 4 and 3 x 5 for 1, 2, 3, 4, 6, 12 and 15 leads; 4 columns
%   otherwise), 4 mV apart vertically, each lead name written above the
%   start of its strip. The short strips of a row are spaced evenly over
%   the page width: the larger of the rhythm strip (including the
%   calibration pulse and its label) and the row of short strips with one
%   0.2 s major square between strips. The axes are sized in centimeters
%   from this paper scale (0.4 s and 1 mV per cm) for the time and
%   amplitude ranges that they show, so that a major square is 5 mm x 5 mm
%   for every number of leads; the figure is the axes plus a 0.5 cm border
%   on each side and 1 cm for the title, and the PDF page has the size of
%   the figure. The R-peaks are detected with peak_det_likelihood (default
%   parameters).
%
% Syntax:
%   ecg_strip_viewer_standard_grid(data, fs, ch_names, ref_ch, t1_small, t2_small)
%   ecg_strip_viewer_standard_grid(data, fs, ch_names, ref_ch, t1_small, t2_small, Title)
%   ecg_strip_viewer_standard_grid(data, fs, ch_names, ref_ch, t1_small, t2_small, Title, pdf_path)
%
% Inputs:
%   data: Multilead ECG (leads x samples), in mV (the grid assumes mV).
%   fs: Sampling frequency (Hz).
%   ch_names: Cell array of lead names, one per row of data.
%   ref_ch: Index (1-based row of data) of the lead of the rhythm strip.
%   t1_small, t2_small: Time span (s) of the short strips; must lie within
%       the record (0 <= t1_small, t2_small <= record length).
%   Title (optional): Figure title. Default: '' (no title).
%   pdf_path (optional): Output PDF file. Default: 'LandscapePage.pdf' in
%       the current folder; [] or '' skips the PDF.
%
% Outputs:
%   None. A new figure is created (and printed to pdf_path, on a page of
%   the size of the figure, i.e. at 25 mm/s and 10 mm/mV).
%
% Requirements:
%   Signal Processing Toolbox (via peak_det_likelihood)
%   Wavelet Toolbox (via peak_det_likelihood): with the default filter_type of peak_det_likelihood
%
% Notes:
%   - The PDF page has the size of the figure (it is not a standard paper
%     size); printed at 100% (no "fit to page") it is at the paper scale.
%     On a screen smaller than the page the system may limit the figure
%     window, and with it the scale.
%   - The y-offsets assume amplitudes of a few mV; leads with large
%     amplitudes or offsets overlap the neighboring rows.
%   - t2_small larger than the record length or a negative t1_small gives
%     an error.
%
% Example:
%   % 12-lead ECG (rows = leads, in mV, fs = 500 Hz, 10 s): 2.5 s strips of
%   % all leads in a 3 x 4 grid and a lead II rhythm strip, saved as ecg.pdf
%   leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
%   ecg_strip_viewer_standard_grid(ecg, 500, leads, 2, 0, 2.5, 'Record 100', 'ecg.pdf');
%
% Revision History:
%   2023: First release
%   2026: Help header added; optional pdf_path input; removed a disabled
%       (if 0) block and the beat stacking and averaging that only fed it
%       (no change of the figure); the time axis uses the number of samples,
%       size(data, 2) (was length(data))
%   2026: The short strips are spaced over the page width and the x-limit
%       covers the page width (strips longer together than the rhythm
%       strip were drawn beyond the axes and clipped)
%   2026: The short strips are drawn from their first sample (t1_small > 0
%       shifted every strip right by t1_small seconds)
%   2026: Title is optional (default '', no title), as in Python
%   2026 (v5.1.0): The axes are sized from the time and amplitude ranges
%       that they show, so the page is at 25 mm/s and 10 mm/mV with 5 mm
%       squares for every layout (it was at 24.2 mm/s and 8.2 to 9.1 mm/mV:
%       the axes were 1 cm smaller than the scale needs and the limits
%       larger); the PDF page has the size of the figure (was -bestfit)
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 7 || isempty(Title)
    Title = '';
end
if nargin < 8
    pdf_path = 'LandscapePage.pdf';
end

% The rhythm strip covers the whole record
t1_long = 0; % beginning of the long segment in seconds
t2_long = size(data, 2)/fs; % end of long segment in seconds
num_channels = size(data, 1); % number of channels

% Grid of the short strips: the usual layouts, otherwise rows of 4 leads
switch num_channels
    case 1
        rows = 1; cols = 1;
    case 2
        rows = 1; cols = 2;
    case 3
        rows = 1; cols = 3;
    case 4
        rows = 2; cols = 2;
    case 6
        rows = 2; cols = 3;
    case 12
        rows = 3; cols = 4;
    case 15
        rows = 3; cols = 5;
    otherwise
        cols = 4; rows = ceil(num_channels/cols);
end

% The short strips must lie within the record
if t2_small > t2_long
    error('requested end time is longer than the signal length');
end
if t1_small < 0
    error('negative time is unacceptable');
end
    
short_ecg_lens_in_seconds = abs(t2_small - t1_small); % length of small ECGs
long_ecg_len_in_seconds = abs(t2_long - t1_long); % length of long ECG stripe

% Paper scale: 25 mm/s (0.4 s per cm) and 10 mm/mV, with 5 mm major squares
cm_per_seconds = 0.4; % seconds per cm of paper
cm_per_mV = 1.0; % mV per cm of paper
major_time_ticks_in_seconds = 0.2; % ECG vertical major time ticks in seconds
major_amp_ticks_in_mV = 0.5; % ECG horizontal amplitude major ticks in mV
left_border_in_cm = 0.0; 
bottom_border_in_cm = 0.0;

% Calibration pulse: 0 for 0.2 s, 1 mV for 0.2 s, 0 for 0.2 s
pulse_duration = 0.6;
square_width_in_seconds = 0.2;
square_amp_in_mV = 1.0;

vertical_gap_in_mV = 4.0; % vertical spacing of the rows

% Page width (s): the larger of the row of short strips (with one major
% square between strips) and the rhythm strip followed by the calibration
% pulse and its label (the last 5 squares). The short strips of a row are
% spaced over the page width; the rhythm strip is centered when the row of
% short strips is wider.
min_short_ecg_total_width_in_seconds = cols * short_ecg_lens_in_seconds + (cols + 1) * major_time_ticks_in_seconds;
long_ecg_total_width_in_seconds = long_ecg_len_in_seconds + pulse_duration + 3 * major_time_ticks_in_seconds + 5.0 * square_width_in_seconds;
ecg_width_in_seconds = max(long_ecg_total_width_in_seconds, min_short_ecg_total_width_in_seconds);
time_gap_between_plots_in_seconds = (ecg_width_in_seconds - cols * short_ecg_lens_in_seconds)/cols; % > 0, page width
side_time_gaps_long_ecg_in_seconds = abs(long_ecg_total_width_in_seconds - ecg_width_in_seconds)/2.0;

% Page height (mV): the rows of short strips above the rhythm strip, 4 mV apart
ecg_height_in_mV = (rows + 1) * vertical_gap_in_mV;
first_row_vertical_offset = 1.5 * vertical_gap_in_mV;
strip_row_vertical_offset = vertical_gap_in_mV/2;
all_channels_left_offset = square_width_in_seconds;

% Calibration pulse after the rhythm strip, starting on a major grid line
stripe_left_offset_in_seconds = all_channels_left_offset + side_time_gaps_long_ecg_in_seconds;
pulse = square_amp_in_mV * (mod((0 : fs * pulse_duration - 1)/fs, 2.0*square_width_in_seconds) >= square_width_in_seconds);
pulse_time = (0:length(pulse)-1)/fs;
pulse_start_time = ceil((long_ecg_len_in_seconds + stripe_left_offset_in_seconds + major_time_ticks_in_seconds)/major_time_ticks_in_seconds)*major_time_ticks_in_seconds;

% Ranges shown by the axes. Time: the page ends 0.8 s (2 cm) after the
% calibration pulse, and covers at least the page width with its left and
% right margins. Amplitude: the rows and half a calibration pulse above them.
x_max = max(all_channels_left_offset + pulse_time(end) + pulse_start_time + 2*cm_per_seconds, ecg_width_in_seconds + 2*all_channels_left_offset);
y_max = ecg_height_in_mV + square_amp_in_mV/2;

% Axes sized in centimeters from the paper scale for exactly these ranges
% (x_max s at 0.4 s per cm, y_max mV at 1 mV per cm), so that a major square
% is 5 mm x 5 mm for every layout; the figure is the axes plus a 0.5 cm
% border on each side and 1 cm for the title
axis_vs_fig_border_in_cm = 0.5;
title_border = 1.0; % room for the title (cm)
plot_width_in_cm = x_max / cm_per_seconds;
plot_height_in_cm = y_max / cm_per_mV;
fig_width_in_cm = plot_width_in_cm + 2 * axis_vs_fig_border_in_cm;
fig_height_in_cm = plot_height_in_cm + 2 * axis_vs_fig_border_in_cm + title_border;
fig = figure;
fig.Units = 'centimeters';
fig.Position = [left_border_in_cm, bottom_border_in_cm, fig_width_in_cm, fig_height_in_cm];

% One set of axes for the whole page
ax1 = axes;
ax1.Units = 'centimeters';
ax1.Clipping = 'on';
ax1.Position = [axis_vs_fig_border_in_cm, axis_vs_fig_border_in_cm, plot_width_in_cm, plot_height_in_cm];

% Sample ranges of the short strips and of the rhythm strip
t = (0 : size(data, 2) - 1)/fs;
n1_small = find(t >= t1_small, 1, 'first');
n2_small = find(t <= t2_small, 1, 'last');
n1_long = find(t >= t1_long, 1, 'first');
n2_long = find(t <= t2_long, 1, 'last');

% Short strips, row by row from the top, each shifted to its place on the
% page, with the lead name above its start
axes(ax1);
for ch = 1 : num_channels
    row = ceil(ch / cols);
    col = ch - (row -1) * cols;
    row_reversed = rows - row + 1; % rows are counted from the bottom of the page
    
    horizontal_offset = (col-1)*abs(short_ecg_lens_in_seconds + time_gap_between_plots_in_seconds) + all_channels_left_offset + time_gap_between_plots_in_seconds/2;
    text_horizontal_offset = -0.25;
    vertical_offset = (row_reversed-1) * vertical_gap_in_mV + first_row_vertical_offset;
    
    % strip time measured from its first sample, so that it starts at horizontal_offset
    plot(ax1, t(n1_small:n2_small) - t(n1_small) + horizontal_offset, data(ch, n1_small:n2_small) + vertical_offset, 'color', 'k', 'linewidth', 0.25);
    hold on
    text(ax1, horizontal_offset + text_horizontal_offset, data(ch, n1_small) + vertical_offset + major_amp_ticks_in_mV, ch_names{ch}, 'color', 'b', 'fontsize', 12);
end

% R-peaks of the reference lead (default detector parameters)
[~, peak_indexes, ~] = peak_det_likelihood(data(ref_ch, :), fs);
peak_indexes_selected_segment = peak_indexes(find(peak_indexes >= n1_long, 1, 'first') : find(peak_indexes <= n2_long, 1, 'last'));

% Rhythm strip of the reference lead at the bottom, with its R-peaks
plot(ax1, t(n1_long : n2_long) + stripe_left_offset_in_seconds, data(ref_ch, n1_long : n2_long) + strip_row_vertical_offset, 'color', 'k', 'linewidth', 0.25);
plot(ax1, t(peak_indexes_selected_segment) + stripe_left_offset_in_seconds, data(ref_ch, peak_indexes_selected_segment) + strip_row_vertical_offset, 'ro', 'markersize', 4)
text(ax1, t(n1_long) + stripe_left_offset_in_seconds, data(ref_ch, n1_long) + strip_row_vertical_offset + 0.5, ch_names{ref_ch}, 'color', 'b', 'fontsize', 12);

% Calibration pulse
plot(ax1, pulse_time + pulse_start_time, pulse + strip_row_vertical_offset, 'k', 'linewidth', 0.5);
text(ax1, pulse_time(end) + pulse_start_time, strip_row_vertical_offset, '1mV/0.2s', 'color', 'k', 'fontsize', 12);

% ECG paper: grid lines on the major ticks (0.2 s, 0.5 mV), no tick labels,
% very short ticks
set(ax1, 'fontsize', 12);
set(ax1,'LineWidth', 0.25)
set(ax1, 'xtick', 0 : major_time_ticks_in_seconds : (ecg_width_in_seconds + all_channels_left_offset));
set(ax1, 'ytick', 0 : major_amp_ticks_in_mV : (ecg_height_in_mV + first_row_vertical_offset));

tklen = get(ax1, 'TickLength');
set(ax1, 'TickLength', 0.1*tklen);
grid on
xticklabels([]);
yticklabels([]);
% The limits for which the axes were sized
axis([0, x_max, 0, y_max]);

sgtitle(Title, 'fontsize', 12)
if ~isempty(pdf_path)
    % PDF page of the size of the figure, so that the printout is at the paper scale
    fig.PaperUnits = 'centimeters';
    fig.PaperSize = [fig_width_in_cm, fig_height_in_cm];
    fig.PaperPosition = [0, 0, fig_width_in_cm, fig_height_in_cm];
    print(fig, pdf_path, '-dpdf', '-r0')
end
end
