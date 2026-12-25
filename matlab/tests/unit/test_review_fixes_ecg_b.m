function tests = test_review_fixes_ecg_b
% Regression tests of the trivial fixes after the review round (batch ecg-b);
% mirrored in python/tests/unit/test_review_fixes_ecg_b.py (1-based indexes here)
tests = functiontests(localfunctions);
end

function x = gaussian_train(fs, n, peaks, sigma)
% Gaussian pulses at the given (1-based) peaks plus a small deterministic disturbance
t = 0 : n - 1;
x = zeros(1, n);
for p = peaks
    x = x + exp(-0.5 * ((t + 1 - p) / sigma).^2);
end
x = x + 0.01 * sin(2*pi*37*t/fs) + 0.005 * cos(2*pi*53*t/fs);
end

function test_likelihood_wavelet_analysis_uses_wden_type(tc)
% bug 12: modwt used the default sym4 while imodwt used wden_type (peaks shifted by up to 60 samples)
fs = 500; n = 5000;
true_peaks = (250 : 400 : n - 101) + 1;
x = gaussian_train(fs, n, true_peaks, 4);
for wname = {'db8', 'haar'}
    params = struct('filter_type', 'WAVELET', 'wden_type', wname{1}, 'verbose', false);
    peaks = peak_det_likelihood(x, fs, params);
    idx = find(peaks);
    tc.verifyEqual(numel(idx), numel(true_peaks));
    if numel(idx) == numel(true_peaks)
        tc.verifyLessThanOrEqual(max(abs(idx - true_peaks)), 1);
    end
end
end

function test_matched_filter_pwr_env_column_input(tc)
% bug 13: a column x errored in 'CAUSAL' mode; same outputs as a row
x = ecg_like(250, 12, 1.2);
tmpl = x(86 : -1 : 61);
for mode = {'CAUSAL', 'NON-CAUSAL'}
    row = cell(1, 4); col = cell(1, 4);
    [row{:}] = peak_det_matched_filter_pwr_env(x, tmpl, 'median', 25, 5, 50, 1.25, 250, mode{1});
    [col{:}] = peak_det_matched_filter_pwr_env(x(:), tmpl, 'median', 25, 5, 50, 1.25, 250, mode{1});
    tc.verifyEqual(col, row);
    tc.verifySize(col{4}, [1, numel(x)]);
end
end

function test_matched_filter_segment_column_input(tc)
% bug 14: a column x errored (template taken from its first row)
x = ecg_like(250, 12, 1.2);
row = cell(1, 3); col = cell(1, 3);
[row{:}] = peak_det_matched_filter_segment(x, 61, 86, 'median', 25, 5, 50, 1.25, 250, 0);
[col{:}] = peak_det_matched_filter_segment(x(:), 61, 86, 'median', 25, 5, 50, 1.25, 250, 0);
tc.verifyGreaterThan(numel(row{3}), 5);
tc.verifyEqual(col, row);
end

function test_matched_filter_mn_aligned_for_even_template(tc)
% bug 15: for an even template length mn was one sample late (argmax(mn) = argmax(h) - 1)
for L = [20 21]
    h = exp(-0.5 * (((0 : L - 1) - 9) / 2).^2);
    x = zeros(1, 1000);
    for p = [110 410 710] + 1
        x(p - 9 : p - 10 + L) = x(p - 9 : p - 10 + L) + h;
    end
    [peaks, mn] = peak_det_matched_filter(x, 500, h, 0.3, 3);
    tc.verifyEqual(nnz(peaks), 3);
    tc.verifyEqual(mn, h, 'AbsTol', 1e-12);
end
end

function test_matched_filter_column_input(tc)
% item 211: a column x failed at the zero padding; it now gives the row-input result
h = exp(-0.5 * (((0 : 20) - 10) / 2).^2);
x = zeros(1, 1000);
for p = [110 410 710]
    x(p - 10 : p + 10) = x(p - 10 : p + 10) + h;
end
[p_row, mn_row, r_row] = peak_det_matched_filter(x, 500, h, 0.3, 3);
[p_col, mn_col, r_col] = peak_det_matched_filter(x', 500, h, 0.3, 3);
tc.verifyEqual(p_col, p_row);
tc.verifyEqual(mn_col, mn_row);
tc.verifyEqual(r_col, r_row);
end

function test_atrial_activity_spectrum_column_channel(tc)
% bug 16 (Python): an n x 1 column was read as n channels; MATLAB already took one channel
fs = 500;
t = (0 : 4999) / fs;
x = sin(2*pi*5*t) + 0.2 * sin(2*pi*10*t);
org = x + 0.5 * sin(2*pi*1*t);
row = cell(1, 3); col = cell(1, 3);
[row{:}] = atrial_activity_spectrum(x, fs, original=org);
[col{:}] = atrial_activity_spectrum(x(:), fs, original=org(:));
tc.verifyEqual(col, row);
tc.verifySize(col{1}, [1 1]);
end

function test_qrst_cancel_template_column_lead(tc)
% bug 17 (Python): an n x 1 column was read as n channels; MATLAB already took one lead
fs = 500;
pos = [1000 2000 3000 4000] + 1;
x = gaussian_train(fs, 5000, pos, 6);
row = cell(1, 3); col = cell(1, 3);
[row{:}] = qrst_cancel_template(x, fs, pos);
[col{:}] = qrst_cancel_template(x(:), fs, pos);
tc.verifySize(col{1}, [1 5000]);
tc.verifyEqual(col, row);
tc.verifyTrue(all(col{3}(:, 2) > col{3}(:, 1)));
end

function test_atrial_event_select_median_pr_ignores_missing_qrs_onset(tc)
% bug 18: a matched beat without QRS onset made the median PR NaN and turned step 3 off
for q0 = [181 NaN]
    [~, reason] = atrial_event_select([101 501 901 1951], 0.9 * ones(1, 4), [1 2 0 0], ...
        [q0 581 981], [NaN 661 1061], NaN(1, 3), 500, 2000, on_rhythm=true(1, 4));
    tc.verifyEqual(reason{4}, 'incomplete');
end
end

function test_emg_quantification_column_trials(tc)
% bug 22: the ECG estimate of a column trial was not smoothed; same result as row trials
fs = 2048;
rng(3);
trials = {randn(1, 3*2048), randn(1, 3*2048), randn(1, 3*2048)};
onsets = [2000 2100 2200] + 1;
row = cell(1, 4); col = cell(1, 4);
[row{:}] = emg_quantification(trials, fs, onsets, 1);
[col{:}] = emg_quantification(cellfun(@(v) v(:), trials, 'UniformOutput', false), fs, onsets, 1);
tc.verifyEqual(col, row);
end

function write_bdf(f, x, rec_dur, num_sam)
% minimal BioSemi BDF file: 256-byte header, 256 bytes per signal, 24-bit little-endian
[num_chan, n] = size(x);
num_rec = n / num_sam;
field = @(v, w) sprintf(['%-', num2str(w), 's'], v);
hdr = [char(255), field('BIOSEMI', 7), field('test patient', 80), field('test recording', 80), ...
    field('01.01.26', 8), field('00.00.00', 8), field(num2str(256*(num_chan + 1)), 8), ...
    field('24BIT', 44), field(num2str(num_rec), 8), field(num2str(rec_dur), 8), field(num2str(num_chan), 4)];
sig = {@(k) sprintf('A%d', k), @(k) 'electrode', @(k) 'uV', @(k) '-262144', @(k) '262143', ...
    @(k) '-8388608', @(k) '8388607', @(k) 'HP:DC', @(k) num2str(num_sam), @(k) ''};
widths = [16 80 8 8 8 8 8 80 8 32];
for j = 1 : numel(widths)
    for k = 1 : num_chan
        hdr = [hdr, field(sig{j}(k), widths(j))]; %#ok<AGROW>
    end
end
fid = fopen(f, 'w', 'ieee-le');
fwrite(fid, double(hdr), 'uint8');
for r = 1 : num_rec
    fwrite(fid, x(:, (r - 1)*num_sam + (1 : num_sam))', 'bit24');
end
fclose(fid);
end

function test_eeg_read_bdf_full_header_widths(tc)
tc.assumeTrue(eeg_read_bdf_available(), 'the BDF reader (third_party/eeg-read-bdf) is not on the path');
% bug 30: header fields were cut (samples per record 4 of 8 characters, record duration 3 of 8)
num_sam = 10000; rec_dur = 0.25; num_rec = 2;
k = 0 : num_rec*num_sam - 1;
x = [k - 5000; -(k + 1) * 3 + 8000000];
f = [tempname, '.bdf'];
cleanup = onCleanup(@() delete(f));
write_bdf(f, x, rec_dur, num_sam);
[data, nchan, labels, ~, fs] = eeg_read_bdf(f, 'all', 'n');
tc.verifyEqual(nchan, 2);
tc.verifyEqual(labels', {'A1', 'A2'});
tc.verifyEqual(fs, num_sam / rec_dur);
tc.verifyEqual(data, x);
end

function test_strip_viewer_average_beat_axis_centred(tc)
% bug 31: the centre sample (R-peak) of the average-beat axis was at -0.5 sample
vis = get(0, 'DefaultFigureVisible'); set(0, 'DefaultFigureVisible', 'off');
cleanup = onCleanup(@() set(0, 'DefaultFigureVisible', vis));
x = ecg_like(250, 12, 1.2);
ecg_strip_viewer_multichannel([x; 0.6 * x], 250, [], 1, 0, 3, 0, 10, '');
fig = gcf;
ax = findall(fig, 'type', 'axes');
ax = ax(arrayfun(@(a) strcmp(a.XLabel.String, 'time (ms)'), ax));
tc.verifyNumElements(ax, 1);
ln = findobj(ax, 'type', 'line');
tm = ln(1).XData;
w = numel(tm);
tc.verifyEqual(mod(w, 2), 1);
tc.verifyEqual(tm((w + 1)/2), 0);
tc.verifyEqual(tm, -fliplr(tm), 'AbsTol', 1e-12);
close(fig);
end

function test_html_generator_cell_style_rule(tc)
% bug 32: the CSS '}, td {' was invalid, so the td rule was dropped
folder = tempname; mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
rep = html_generator(folder, 'r.html', 't', 'h');
rep.add_table('c');
rep.add_table_row({'a', 'b'}, {'D', 'D'}, true);
rep.close();
txt = fileread(fullfile(folder, 'r.html'));
tc.verifyTrue(contains(txt, 'th, td {padding: 8px;'));
tc.verifyFalse(contains(txt, '}, td'));
end

function test_avg_beat_calculator_column_input(tc)
% bug 38: column x or peaks errored; same output as rows
[x, r] = ecg_like(250, 12, 1.2);
peaks = zeros(size(x));
peaks(r) = 1;
[m_row, s_row] = avg_beat_calculator(x, peaks, 50, 'mean');
[m_col, s_col] = avg_beat_calculator(x(:), peaks(:), 50, 'mean');
tc.verifySize(m_col, [1 100]);
tc.verifyEqual(m_col, m_row);
tc.verifyEqual(s_col, s_row);
end
