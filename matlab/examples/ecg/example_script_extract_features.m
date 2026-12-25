% Feature extraction from ECG records: extract_ecg_features runs the
% lead-wise and multi-lead feature extraction on an ECG record, or on every
% record of a folder (WFDB records or OSET MAT-file records; here the
% PTB-XL sample record datasets/sample-data/ecg_0006.mat), and saves the
% features as CSV files (in a temporary folder).
%
% Seyedeh Somayyeh Mousavi, Reza Sameni, 2026
% Emory University, Georgia, USA
% Revision History:
%   2026: Renamed from test_script_extract_features (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2026: update (an OSET MAT-file record as input)
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% `extract_ecg_features` computes a large set of ECG features for an ECG record, or for every record of
% a folder, and writes them to CSV files:
%
% * lead-wise features: heart rate variability and fragmentation, beat SNR, the mean beat in the
%   phase domain, the time intervals (QRS, QT, PR, ...), wave amplitudes and areas,
%   amplitude-to-interval ratios, Hjorth parameters and singular values of the beats;
% * multilead features: the electrical axes of the QRS complex, P and T waves.
%
% Internally, each record is preprocessed, the R-peaks of every lead are detected (`peak_det_likelihood`;
% `peak_det_likelihood_long_recs` in 10-s segments for records longer than 10 s) and its beats are delineated
% (`ecg_delineate_lsim`). The records may be WFDB records (read with
% WFDB-x) or records in the OSET MAT-file format of the sample records (`data`, `fs`, `channel_names`,
% `units`, and `adc_gain`/`adc_zero` for integer samples; the leads are converted to microvolts). This
% example runs it on the PTB-XL sample record `ecg_0006` (12 leads, 10 s at 500 Hz) and reads the features
% back. The record holds int16 ADC samples with adc_gain = 1000 per mV and adc_zero = 0 (its description): one
% sample unit is 1 uV, and the amplitude features are in uV.
%
% What to look for: the number of features per lead and the QRS axis; a table of a few named features of three
% leads; the heart rate of every lead, which shows that the R-peaks of the low-amplitude leads III and aVF are
% not reliable (their HRV features are then wrong); and the mean beat of lead I with the QRS and T bounds that
% the interval features measure.
%
% Reference (the record): P. Wagner et al., "PTB-XL, a large publicly available electrocardiography dataset,"
% Sci. Data, 7:154, 2020, doi:10.1038/s41597-020-0495-6.

clc
clear
close all

%% Feature extraction
% Input (one record file) and output paths
input_path = which('ecg_0006.mat');
output_path = fullfile(tempdir, 'oset_features', 'ecg_0006');

% Run the feature extraction code
disp('Run the feature extraction script.')
extract_ecg_features(input_path, output_path)
disp('Running script finished successfully.')

%% Reading the features back
% Each CSV file has a row of feature names, a row of descriptions, a row of units, then one row per lead
% (lead-wise) or one row of values (multilead), the first column holding the row label.
[names, units, leads, leadwise] = read_csv(fullfile(output_path, 'leadwise_features', 'ecg_0006_features_leadwise.csv'));
[m_names, ~, ~, multileads] = read_csv(fullfile(output_path, 'multileads_features', 'ecg_0006_features_multileads.csv'));
fprintf('%d lead-wise features of %d leads; R-axis (mean amplitudes, formula 1): %g degrees\n', ...
    size(leadwise, 2), size(leadwise, 1), multileads(1, strcmp(m_names, 'Raxis_mean.Form_1')));

%% A few named features of three leads
% Leads I and V5 (large R waves) and lead III (small QRS complexes in this record): the median heart rate,
% the RMSSD of the RR intervals, the median beat SNR, the mean QRS duration and QT interval, Fridericia's QTc,
% and the mean R and T amplitudes (uV). The rhythm is the same in all leads, but each lead has its own
% R-peaks: lead III finds two extra beats, so its heart rate and RMSSD differ from those of leads I and V5.
table_feats = {'n_beats', 'hr_median', 'rmssd', 'snr_median', 'mean_qrs_complex_interval', 'mean_qt_interval', ...
    'qtc_f', 'mean_qrs_amp', 'mean_t_amp'};
table_leads = {'I', 'III', 'V5'};
fprintf('%-28s %-7s%s\n', 'feature', 'unit', sprintf('%10s', table_leads{:}));
for f = 1:numel(table_feats)
    k = find(strcmp(names, table_feats{f}));
    vals = zeros(1, numel(table_leads));
    for j = 1:numel(table_leads)
        vals(j) = leadwise(strcmp(leads, table_leads{j}), k);
    end
    fprintf('%-28s %-7s%s\n', table_feats{f}, units{k}, sprintf('%10.1f', vals));
end

%%
% What to look for in the figure: the number of beats and the median heart rate found in each lead. A
% 10-s record at about 64 bpm holds 11 beats; leads III and aVF, whose QRS complexes are small, count 13
% and give a higher heart rate. When features are compared across leads or records, the beat count (n_beats)
% is a quick check of the R-peaks.
k_n = find(strcmp(names, 'n_beats')); k_hr = find(strcmp(names, 'hr_median'));
figure('Position', [100 100 1400 400]);
subplot(1, 2, 1);
bar(1:numel(leads), leadwise(:, k_n), 'FaceColor', [0.122 0.467 0.706], 'EdgeColor', 'k');
ylabel('number of beats'); title('n_beats: 11 beats in most leads, 13 in III and aVF', 'Interpreter', 'none');
subplot(1, 2, 2);
bar(1:numel(leads), leadwise(:, k_hr), 'FaceColor', [1.000 0.498 0.055], 'EdgeColor', 'k');
ylabel('median heart rate (bpm)'); title('hr_median: about 64 bpm, except III and aVF', 'Interpreter', 'none');
for k = 1:2
    subplot(1, 2, k);
    xticks(1:numel(leads)); xticklabels(leads); xlabel('lead'); grid on
end
sgtitle('Lead-wise R-peaks: the low-amplitude leads III and aVF have extra beats');

% Caption: the HRV and fragmentation features of leads III and aVF (and of II and aVR, whose 11 beats include
% a misplaced one: RMSSD about 100 ms against 20 ms) are not those of the rhythm; use the leads with large
% QRS complexes, or multilead R-peaks, for the HRV.
%
%% The mean beat of lead I and its QRS and T bounds
% The mean beat (mean_ecg_beat_sample_1 to _100) is averaged in the cardiac phase domain: 100 bins of one RR
% interval, from -pi to pi with the R peak at phase 0 (bin 51 in MATLAB, 50 in Python). With the median RR
% interval (60000 / hr_median ms) a bin is about 9.4 ms, and the interval features place the waves around the
% R peak: QRS onset at R - mean_qr_peaks_interval, QRS offset at R + mean_rs_peaks_interval, T offset at QRS
% onset + mean_qt_interval and P onset at QRS onset - mean_pr_interval.
%
% What to look for in the figure: the bounds fall at the start and end of the QRS complex and at the end of the
% T wave of the mean beat (the delineation is done beat by beat on the signal, not on this average).
ld = find(strcmp(leads, 'I'));
beat_cols = find(startsWith(names, 'mean_ecg_beat_sample_'));
beat = leadwise(ld, beat_cols); % uV
n_bins = numel(beat_cols);
rr_ms = 60000 / leadwise(ld, k_hr); % ms: median RR interval
t_beat = ((0:n_bins - 1) - floor(n_bins / 2)) * rr_ms / n_bins; % ms from the R peak
fv = @(n) leadwise(ld, strcmp(names, n));
qrs_on = -fv('mean_qr_peaks_interval'); % ms from the R peak
b_names = {'P onset', 'QRS onset', 'QRS offset', 'T offset'};
b_vals = [qrs_on - fv('mean_pr_interval'), qrs_on, fv('mean_rs_peaks_interval'), qrs_on + fv('mean_qt_interval')];
b_cols = [0.173 0.627 0.173; 0.839 0.153 0.157; 0.839 0.153 0.157; 0.122 0.467 0.706];
fprintf('lead I: median RR %.0f ms, %.1f ms per bin; bounds (ms from R): %s\n', rr_ms, rr_ms / n_bins, ...
    strjoin(arrayfun(@(k) sprintf('%s %.0f', b_names{k}, b_vals(k)), 1:4, 'UniformOutput', false), ', '));
figure('Position', [100 100 1400 450]);
h = plot(t_beat, beat, 'k', 'LineWidth', 1.5); hold on
labels = {'mean beat of lead I (phase domain)'};
for k = 1:4
    h(end + 1) = xline(b_vals(k), '--', 'Color', b_cols(k, :), 'LineWidth', 2); %#ok<SAGROW>
    labels{end + 1} = sprintf('%s (%.0f ms)', b_names{k}, b_vals(k)); %#ok<SAGROW>
end
yl = ylim;
patch([b_vals(2) b_vals(3) b_vals(3) b_vals(2)], yl([1 1 2 2]), [0.839 0.153 0.157], 'FaceAlpha', 0.08, 'EdgeColor', 'none');
patch([b_vals(2) b_vals(4) b_vals(4) b_vals(2)], yl([1 1 2 2]), [0.122 0.467 0.706], 'FaceAlpha', 0.05, 'EdgeColor', 'none');
ylim(yl);
xlabel('time from the R peak (ms; phase bins times the median RR interval)');
ylabel('amplitude (uV)');
title(sprintf('Mean beat of lead I with the mean QRS (%.0f ms) and QT (%.0f ms) bounds of the interval features', ...
    b_vals(3) - b_vals(2), fv('mean_qt_interval')));
grid on
legend(h, labels, 'Location', 'eastoutside', 'FontSize', 8);

%%
% Caption: the QRS span (red) and the QT span (light blue) on the phase-domain mean beat; the QRS duration
% here, QRSon-R plus R-QRSoff, is close to mean_qrs_complex_interval (both are means over the beats).

function [names, units, labels, values] = read_csv(path)
% The feature names, units, row labels and values of a feature CSV file.
c = readcell(path, 'Delimiter', ',');
names = cellfun(@char, c(1, 2:end), 'UniformOutput', false);
units = cellfun(@char, c(3, 2:end), 'UniformOutput', false);
labels = cellfun(@char, c(4:end, 1), 'UniformOutput', false)';
v = c(4:end, 2:end);
values = nan(size(v)); % empty or missing cells (features not computed) stay NaN
isnum = cellfun(@(e) isnumeric(e) && isscalar(e), v);
values(isnum) = cell2mat(v(isnum));
end
