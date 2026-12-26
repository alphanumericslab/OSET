% example_ecg_image_digitization - From an ECG image back to a signal: grid size,
%   trace extraction and alignment with the original.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/ecg/example_ecg_image_digitization.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% From an ECG image back to a signal: grid size, trace extraction and alignment with the original
% A paper ECG is a trace on a grid: at the standard settings 1 mm of the fine grid is 40 ms (25 mm/s) and 0.1 mV
% (10 mm/mV), and the coarse grid is 5 mm. To turn the image of such a page back into a signal, the size of the
% grid in pixels gives the two scales, and the trace gives one amplitude per image column. OSET has four grid
% size estimators (ecg_image_grid_size_paper, from the paper width; ecg_image_grid_size_margdist,
% ecg_image_grid_size_matched_filter and ecg_image_grid_size_spectral, from the image), ecg_image_to_sequence for
% the trace, and signal_offset_image_xcorr, which finds the time and amplitude offsets between the digitized
% signal and a reference.
%
% OSET has no scanned ECG, so the page here is drawn from a real one: 4 s of lead II of the PTB record ecg_0009
% on a standard grid at 8 pixels/mm, with a shadow across the page and noise. Since the page is drawn from a
% known signal on a known grid, every step can be checked: the grid estimates against 8 pixels (fine) and 40
% pixels (coarse), and the digitized trace against the original ECG.
%
% What to look for: the image-based estimators find the fine grid of 8 pixels (with its multiples or harmonics
% as further candidates); the digitized trace, once shifted by the offsets found, lies on the original ECG,
% except on the steep slopes of the QRS complexes, where one image column holds a long stroke of ink. Try a
% darker shadow, more noise, a grid as dark as the trace, or another method of ecg_image_to_sequence.
%
% Reference: K. K. Shivashankara et al., "ECG-Image-Kit: a synthetic image generation toolbox to facilitate deep
% learning-based electrocardiogram digitization," Physiol. Meas., 45(5):055019, 2024,
% doi:10.1088/1361-6579/ad4954.

clear
close all
clc
% matplotlib's default color cycle (tab10): the figures have the same colors as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% An ECG page drawn from a real record
% Lead II of ecg_0009 (1000 Hz, mV), baseline removed (zero-phase lowpass at 0.5 Hz). The page is 100 mm x 40 mm at
% 8 pixels/mm (800 x 320 pixels): at 25 mm/s one column is 5 ms, so the ECG is taken every 5 ms (200 Hz), and at
% 10 mm/mV one row is 12.5 uV. The page shows 4 s of the record, starting at 1 s, with the 0 mV level 16 mm above
% the bottom of the page: two offsets that the digitization will have to find. The page is an RGB image with
% values from 0 (black) to 1 (white): a fine grid every 8 pixels, a coarse grid every 40 pixels, and the trace,
% drawn as a pen does (in every column a stroke joins the sample to the next one). A shadow darkens the left of
% the page and uniform noise (rand after rng(0): the same numbers in MATLAB and Python) is added.
%
% What to look for in the figure: the page as a digitizer receives it, a dark trace on a lighter grid, unevenly lit.
rec = load('ecg_0009.mat');
fs = rec.fs; % Hz
lead = 2; % lead II (1-based)
f_baseline = 0.5; % Hz, cutoff of the baseline estimate
ecg = rec.data(lead, 1 : floor(10 * fs)); % mV, the first 10 s
ecg = ecg - lp_filter_zero_phase(ecg, f_baseline / fs);

px_per_mm = 8; % image resolution
speed = 25.0; % mm/s, paper speed
gain = 10.0; % mm/mV, paper gain
fs_img = speed * px_per_mm; % columns per second: 200 Hz
ecg_ref = ecg(1 : floor(fs / fs_img) : end); % mV, the record at one sample per column
t_start = 1.0; % s, time of the left border of the page
zero_mm = 16.0; % mm, height of the 0 mV level above the bottom of the page
num_cols = 100 * px_per_mm;
num_rows = 40 * px_per_mm;
n_start = floor(t_start * fs_img); % samples before the first one on the page
shown = ecg_ref(n_start + (1 : num_cols + 1)); % mV (one sample more: the end of the last stroke)
row = num_rows - floor(zero_mm * px_per_mm) - floor(shown * gain * px_per_mm + 0.5); % from the top (1-based)

paper_rgb = [1.0 0.97 0.94];
fine_rgb = [1.0 0.8 0.8];
coarse_rgb = [1.0 0.6 0.6];
trace_level = 0.1; % gray level of the ink
img = ones(num_rows, num_cols, 3);
for c = 1 : 3
    img(:, :, c) = paper_rgb(c);
    img(:, 1 : px_per_mm : end, c) = fine_rgb(c);
    img(1 : px_per_mm : end, :, c) = fine_rgb(c);
    img(:, 1 : 5 * px_per_mm : end, c) = coarse_rgb(c);
    img(1 : 5 * px_per_mm : end, :, c) = coarse_rgb(c);
end
for k = 1 : num_cols
    img(min(row(k), row(k + 1)) : max(row(k), row(k + 1)), k, :) = trace_level;
end
shade = 0.75 + 0.25 * (0 : num_cols - 1) / num_cols; % the left of the page is darker
noise_range = 0.04; % peak-to-peak, on the 0 to 1 scale
rng(0);
noise = noise_range * (rand(num_rows, num_cols) - 0.5);
img = min(max(img .* shade + noise, 0), 1);

figure('Position', [50 50 1400 600]);
image(img); axis image;
xlabel('column (pixels)'); ylabel('row (pixels)');
title('The page: 4 s of lead II on a 1 mm and 5 mm grid at 8 pixels/mm, with a shadow and noise');

%% The size of the grid
% Four estimates of the grid period in pixels. `ecg_image_grid_size_paper` needs no image, only its width in pixels
% and the width of the paper it covers (100 mm): it is exact when the image covers the whole page.
% `ecg_image_grid_size_margdist` returns one period per direction; the matched-filter and spectral estimators
% return candidates, strongest first, which include the multiples of the fine grid (matched filter) or its
% harmonics (spectral): the paper size, or the image resolution, tells which candidate is the fine grid. The three
% image-based estimators work on random patches of the image, drawn from the random stream of OSET; `rng(1)`
% before each call makes the patches, and the results, the same in MATLAB and Python.
%
% What to look for in the figure: the output power of the matched filter against the size of its square. It has
% local maxima (marks) at the fine grid (8 pixels, the most prominent) and at its multiples, the coarse grid (40
% pixels) among them.
[coarse_paper, fine_paper] = ecg_image_grid_size_paper(num_cols, 100.0);
rng(1);
[period_x, period_y] = ecg_image_grid_size_margdist(img);
min_size = 2; max_size = 60; % pixels: the range of sizes tested, which includes the coarse grid
rng(1);
[grid_sizes, prominences, sizes, power] = ecg_image_grid_size_matched_filter(img, min_size, max_size);
rng(1);
[periods_x, periods_y] = ecg_image_grid_size_spectral(img);
[~, i_near] = min(abs(periods_x - fine_paper));
spectral_fine = periods_x(i_near); % the candidate nearest to the paper value
fprintf('true grid: fine %d pixels, coarse %d pixels\n', px_per_mm, 5 * px_per_mm);
fprintf('paper width:      fine %.2f, coarse %.2f pixels\n', fine_paper, coarse_paper);
fprintf('marginal density: horizontal %.2f, vertical %.2f pixels\n', period_x, period_y);
fprintf('matched filter:   candidates %s pixels\n', strjoin(compose('%.0f', grid_sizes(1 : 5)), ', '));
fprintf('spectral:         horizontal candidates %s pixels; nearest to the paper value: %.2f\n', ...
    strjoin(compose('%.2f', periods_x(1 : 4)), ', '), spectral_fine);

num_marked = 5; % the strongest candidates
[~, marked] = ismember(grid_sizes(1 : num_marked), sizes);
figure('Position', [50 50 1400 450]);
plot(sizes, power, 'Color', line_colors(1, :), 'LineWidth', 1.5); hold on;
plot(sizes(marked), power(marked), 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xline(px_per_mm, 'k:', 'LineWidth', 1);
xline(5 * px_per_mm, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off');
xlabel('size of the square (pixels)'); ylabel('power (dB)');
title('Matched filter: local maxima at the fine grid (8 pixels) and its multiples');
legend({'matched filter output power', sprintf('the %d strongest candidates', num_marked), ...
    'true fine and coarse grid'}, 'Location', 'northeastoutside', 'FontSize', 8);
grid on;

%% From the trace to a signal
% `ecg_image_to_sequence` returns the height of the trace in every column, in pixels above the bottom row. The grid
% periods give the scales: a fine square is 1 mm, so one mV is `gain` x `period_y` pixels and one second is
% `speed` x `period_x` columns (200 here). The result is the ECG in mV, but measured from the bottom of the page
% and with a time axis that starts at the left border: the amplitude and time offsets are still unknown.
height = ecg_image_to_sequence(img); % pixels above the bottom row, one value per column
ecg_digitized = height / (gain * period_y); % mV above the bottom of the page
fs_digitized = speed * period_x; % Hz
fprintf('%d samples at %.1f Hz, from %.2f to %.2f mV above the bottom of the page\n', numel(ecg_digitized), ...
    fs_digitized, min(ecg_digitized), max(ecg_digitized));

%% Alignment with the original
% `signal_offset_image_xcorr` finds both offsets between the digitized signal and the 10 s of the original ECG at
% 200 Hz: the delay in samples (negative here: the page starts after the reference) and the amplitude offset in mV.
% The true values are -200 samples (the page starts at 1 s) and 1.6 mV (the 0 mV level is 16 mm above the bottom
% of the page, at 10 mm/mV).
%
% What to look for in the figure: the digitized signal, shifted by the two offsets, lies on the original ECG
% (top). The error (bottom) is within a few rows (tens of uV) except on the steep slopes of the QRS complexes:
% there one column holds a stroke of ink many rows long, any row of which can be taken for the trace, an error
% in amplitude that corresponds to less than one column (5 ms) in time.
[time_offset, amp_offset, amp_offset_mean] = signal_offset_image_xcorr(ecg_ref, ecg_digitized);
fprintf('time offset %d samples (true %d); amplitude offset %.4f mV (true %.4f)\n', time_offset, -n_start, ...
    amp_offset_mean, zero_mm / gain);
ecg_aligned = ecg_digitized - amp_offset_mean; % mV
t_page = ((0 : num_cols - 1) - time_offset) / fs_img; % s, in the time of the record
ecg_true = ecg_ref(-time_offset + (1 : num_cols)); % mV, the part of the record on the page
err_uv = 1000 * (ecg_aligned - ecg_true); % uV
err_median = median(abs(err_uv)); % uV
err_rms = sqrt(mean(err_uv.^2)); % uV
within_50 = 100 * mean(abs(err_uv) <= 50); % % of the samples
fprintf('error of the digitized ECG: median |error| %.1f uV, RMS %.1f uV, %.1f%% of the samples within 50 uV\n', ...
    err_median, err_rms, within_50);

figure('Position', [50 50 1400 650]);
ax1 = subplot(2, 1, 1);
plot(t_page, ecg_true, 'Color', [0.5 0.5 0.5], 'LineWidth', 3); hold on;
plot(t_page, ecg_aligned, 'Color', line_colors(4, :), 'LineWidth', 1);
ylabel('amplitude (mV)');
title('The digitized trace lies on the original ECG');
legend({'original ECG', 'digitized, offsets removed'}, 'Location', 'northeastoutside', 'FontSize', 8);
grid on; xlim([t_page(1) t_page(end)]);
ax2 = subplot(2, 1, 2);
plot(t_page, err_uv, 'k', 'LineWidth', 0.8);
ylabel('error (uV)'); xlabel('time in the record (s)');
title('Error: tens of uV, larger only on the steep slopes of the QRS complexes');
legend({'digitized - original'}, 'Location', 'northeastoutside', 'FontSize', 8);
grid on; xlim([t_page(1) t_page(end)]);
linkaxes([ax1 ax2], 'x');
