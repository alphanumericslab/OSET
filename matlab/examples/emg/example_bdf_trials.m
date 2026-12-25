% example_bdf_trials - BioSemi BDF trial files: reading them, extracting the
%   EEG and EMG trials, their EMG trend, and splitting a session.
%
%   eeg_read_bdf, emg_trials_from_bdf, sig_trend and task_separator on
%   three trial files written in a temporary folder from sample records.
%
% Revision History:
%   2026: First release. Python twin: python/examples/emg/example_bdf_trials.py
%   2026: Amplitudes in uV (ADC units times the gain of the header); the
%       EMG of the three trials with their onsets; 2 s of the read-back EEG.
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% BioSemi BDF trial files
% The EMG/ERP toolbox of OSET works on BioSemi BDF recordings, one file per trial, with the EEG electrodes
% followed by the EMG channels:
%
% - eeg_read_bdf reads one BDF file: the samples (the raw 24-bit integers, ADC units), the number of channels,
%   their labels, the sampling frequency, the gain (physical units per ADC unit) and the physical unit;
% - emg_trials_from_bdf reads all the trial files of a subject and returns the EEG channels and the EMG
%   channel of interest of every trial, with their drift removed (and, optionally, the movement onsets);
% - sig_trend follows the trend of a signal through its successive local maxima and minima: on the rectified
%   EMG it shows the rise of the muscle activity at the contraction;
% - task_separator splits a MAT-file that holds the recordings of several tasks of one session into one
%   MAT-file per task.
%
% The original recordings of the toolbox are not public. Three trial files are written here, in a temporary
% folder, from sample records: 10 s at 360 Hz, with four EEG channels (channels 1-4 of eeg_0003, 250 Hz,
% interpolated linearly to 360 Hz) and one EMG channel (10-s excerpts of the muscle noise record noise_0003 of
% the MIT-BIH Noise Stress Test Database, in ADC units, attenuated to 5 % before a contraction at 4.0, 4.5 and
% 3.6 s, as in example_emg_quantification). The samples are stored as 24-bit integers: EEG times 100 and EMG
% times 1000, rounded. The header written here declares the physical unit uV, with a gain of 0.03125 uV per ADC
% unit (the physical range over the digital range): the uV values shown are those that the file declares, an
% illustration only, since the source records are in undocumented units (EEG) or ADC units (EMG).
%
% What to look for: the header read back from the file; the EMG of each trial, much stronger after its
% contraction; the trend of the rectified EMG, which jumps at the contraction. Try emg_trials_from_bdf with
% 'nodrift' (the drift is then removed from the EMG only).

clear
close all
clc

%% Trial files
% write_bdf writes a minimal BDF file (a 256-byte header, 256 bytes per channel, then 1-s data records of
% little-endian 24-bit integers); its physical range is +/-262144 uV for the digital range +/-8388608.
eeg = load('eeg_0003.mat');
emg = load('noise_0003.mat');
fs = emg.fs;                        % 360 Hz: the rate of the files
trial_s = 10.0;                     % trial length (s)
n = round(trial_s*fs);
onsets_true = [4.0, 4.5, 3.6];      % contraction onsets (s)
rest_gain = 0.05;                   % EMG attenuation before the contraction
eeg_scale = 100.0; emg_scale = 1000.0; % scaling to the 24-bit integers of the file
labels = {'Fp1', 'Fp2', 'F3', 'F4', 'EXG1'};
t = (0 : n - 1)/fs;
folder = tempname;
mkdir(folder);
for k = 1 : 3
    seg = emg.data(1, (k - 1)*n + 1 : k*n);
    gain_k = ones(1, n);
    gain_k(t < onsets_true(k)) = rest_gain;
    x_emg = gain_k.*seg;
    start = round((k - 1)*trial_s*eeg.fs);
    te = (0 : round(trial_s*eeg.fs))/eeg.fs; % one more sample, to cover the last time of t
    x_eeg = zeros(4, n);
    for c = 1 : 4
        x_eeg(c, :) = interp1(te, eeg.data(c, start + 1 : start + numel(te)), t);
    end
    sig = floor([eeg_scale*x_eeg; emg_scale*x_emg] + 0.5); % rounded, halves up
    write_bdf(fullfile(folder, sprintf('trial_%d.bdf', k)), sig, fs, labels);
end
files = dir(fullfile(folder, '*.bdf'));
fprintf('trial files: %s\n', strjoin(sort({files.name}), ' '));

%% Reading one file
% All the records ('all') of trial 1, in the order of the file ('n': no reordering into the 10-20 system).
[data, nchan, lab, txt, fs_bdf, gain, prefilt, dim] = eeg_read_bdf(fullfile(folder, 'trial_1.bdf'), 'all', 'n');
fprintf('eeg_read_bdf: %d channels (%s), %d samples, fs = %g Hz, gain %g %s per ADC unit\n', nchan, ...
    strjoin(strtrim(lab(:)'), ' '), size(data, 2), fs_bdf, gain, strtrim(dim{1}));
fprintf('EMG samples 1-3 (ADC units): %s\n', strtrim(sprintf('%d ', data(5, 1 : 3))));
gain_uv = gain; % uV per ADC unit, from the header

% What to look for: the four EEG channels read back from trial 1, converted to uV (ADC units times the gain of
% the header), over the first 2 s: ordinary EEG traces, so the 24-bit samples were written and read back
% consistently (the large slow deflection at the very start is in the source record).
w2 = t < 2.0;
figure('Position', [50 50 1400 880]);
tl = tiledlayout(4, 1, 'TileSpacing', 'compact');
for c = 1 : 4
    nexttile;
    plot(t(w2), gain_uv*double(data(c, w2)), 'k', 'LineWidth', 0.8);
    ylabel(sprintf('%s (uV)', strtrim(lab{c}))); grid on
end
xlabel('time (s)');
title(tl, 'The EEG channels of trial 1 read back from the BDF file (first 2 s)');

%% EEG and EMG trials
% Three trials, four EEG electrodes, the EMG on channel 5 (index 4 in Python) and the EEG channels 1 and 2
% (indexes 0 and 1); 'drift' removes the drift of both. The onset detection of emg_trials_from_bdf is tuned
% for 2048 Hz recordings, so it is turned off (0) for these 360 Hz files. The figure shows the EMG of trial 1
% as stored in the file and after the drift removal of emg_trials_from_bdf, with the contraction onset: the
% slow drift is removed, and the muscle activity starts at the onset. The drift estimate also follows the
% sudden jump of the signal at the onset, which leaves a dip in the last 0.3 s before it: a known side effect
% of drift removal at abrupt changes.
[eeg_data, emg_data, fs_trials] = emg_trials_from_bdf(3, 4, 5, [1, 2], fullfile(folder, 'trial_%d.bdf'), ...
    'drift', 0);
fprintf('emg_trials_from_bdf: %d trials, EEG (%d, %d), EMG (%d,), fs = %g Hz\n', numel(eeg_data), ...
    size(eeg_data{1}, 1), size(eeg_data{1}, 2), numel(emg_data{1}), fs_trials);
for k = 1 : 3
    e = emg_data{k}(:)';
    ratio = std(e(t >= onsets_true(k) + 0.5))/std(e(t < onsets_true(k) - 0.5));
    fprintf('trial %d: EMG standard deviation after / before the contraction: %.1f\n', k, ratio);
end
figure('Position', [50 50 1400 560]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
sigs = {gain_uv*double(data(5, :)), gain_uv*emg_data{1}(:)'};
ttl = {'Trial 1, EMG channel EXG1 as read from the file (eeg\_read\_bdf)', 'After the drift removal of emg\_trials\_from\_bdf'};
cols = {[0.4 0.4 0.4], [0.12 0.47 0.71]};
for r = 1 : 2
    nexttile; hold on
    plot(t, sigs{r}, 'Color', cols{r}, 'LineWidth', 0.5, 'HandleVisibility', 'off');
    xline(onsets_true(1), 'r--', 'LineWidth', 1.5, 'DisplayName', 'contraction onset');
    title(ttl{r}); ylabel('EMG (uV)'); grid on; box on
    legend('Location', 'eastoutside');
end
xlabel('time (s)');

%%
% What to look for: the EMG of the three trials after the drift removal, each with its own contraction onset
% (4.0, 4.5 and 3.6 s, dashed): the muscle activity starts at a different time in each trial, which is what
% the movement-onset detection of `emg_trials_from_bdf` must find before the trials can be averaged.
figure('Position', [50 50 1400 660]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
ax = gobjects(1, 3);
for k = 1 : 3
    ax(k) = nexttile; hold on
    plot(t, gain_uv*emg_data{k}(:)', 'Color', [0.12 0.47 0.71], 'LineWidth', 0.5, 'HandleVisibility', 'off');
    xline(onsets_true(k), 'r--', 'LineWidth', 1.5, 'DisplayName', sprintf('onset %.1f s', onsets_true(k)));
    ylabel(sprintf('trial %d (uV)', k)); grid on; box on
    legend('Location', 'eastoutside');
end
linkaxes(ax, 'xy');
xlabel('time (s)');
title(tl, 'The EMG of the three trials: the contraction starts at a different time in each');

%% Trend of the rectified EMG
% sig_trend places one trend value at the minimum of every (maximum, minimum) pair of |EMG| of trial 1. The
% figure shows the rectified EMG and its trend: the trend is low and flat at rest and jumps at the
% contraction onset.
e1 = abs(emg_data{1}(:)');
[trend, loc] = sig_trend(e1);
rise = mean(trend(t(loc) >= onsets_true(1)))/mean(trend(t(loc) < onsets_true(1)));
fprintf('sig_trend: %d trend values, first at sample %d (1-based); mean after / before the contraction: %.1f\n', ...
    numel(trend), loc(1), rise);
figure('Position', [50 50 1400 400]);
plot(t, gain_uv*e1, 'Color', [0.6 0.6 0.6], 'LineWidth', 0.4);
hold on
plot(t(loc), gain_uv*trend, '.-', 'MarkerSize', 6, 'LineWidth', 0.8, 'Color', [1.00 0.50 0.05]);
xline(onsets_true(1), 'r--', 'LineWidth', 1.5);
title(sprintf('Trend of the rectified EMG of trial 1: %.1f times higher after the contraction onset', rise));
xlabel('time (s)');
ylabel('|EMG| (uV)'); grid on
legend('|EMG|', 'sig\_trend', 'contraction onset', 'Location', 'eastoutside');

%% Splitting a session file into tasks
% A session file holds two tasks, 'rest' and 'grip', each with its data name and EEG (here 1 s of trial 1).
% task_separator writes one file per task, data_rest.mat and data_grip.mat, in the current folder (here the
% temporary folder).
data = {struct('dataname', 'rest.bdf', 'eeg', data(1 : 4, 1 : round(fs))), ...
    struct('dataname', 'grip.bdf', 'eeg', data(1 : 4, round(fs) + 1 : 2*round(fs)))};
here = pwd;
cd(folder);
save('session.mat', 'data');
names = task_separator('session');
cd(here);
fprintf('task files: %s\n', strjoin(names, ' '));
rmdir(folder, 's'); % the temporary files

function write_bdf(path, signals, fs, labels)
% Minimal BioSemi BDF writer: integer samples (channels x samples), 1-s records, fs samples per record.
[ns, n] = size(signals);
field = @(v, w) sprintf(['%-', num2str(w), 's'], v);
hdr = [char(255), field('BIOSEMI', 7), field('OSET example', 80), field('OSET example', 80), ...
    field('01.01.26', 8), field('00.00.00', 8), field(num2str(256*(ns + 1)), 8), field('24BIT', 44), ...
    field(num2str(floor(n/fs)), 8), field('1', 8), field(num2str(ns), 4)];
values = {labels, repmat({'electrode'}, 1, ns), repmat({'uV'}, 1, ns), repmat({'-262144'}, 1, ns), ...
    repmat({'262143'}, 1, ns), repmat({'-8388608'}, 1, ns), repmat({'8388607'}, 1, ns), ...
    repmat({'HP:DC'}, 1, ns), repmat({num2str(fs)}, 1, ns), repmat({''}, 1, ns)};
widths = [16 80 8 8 8 8 8 80 8 32];
for j = 1 : numel(widths)
    for c = 1 : ns
        hdr = [hdr, field(values{j}{c}, widths(j))]; %#ok<AGROW>
    end
end
fid = fopen(path, 'w', 'ieee-le');
fwrite(fid, double(hdr), 'uint8');
for r = 1 : floor(n/fs)
    fwrite(fid, signals(:, (r - 1)*fs + (1 : fs))', 'bit24');
end
fclose(fid);
end
