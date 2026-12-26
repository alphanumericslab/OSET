function tests = test_v510_eeg_emg_plot
% Regression tests of the v5.1.0 fixes in the EEG, EMG and plot tools: short trials in trigger_synch and
% emg_quantification, the paper scale of ecg_strip_viewer_standard_grid, and column vectors as one channel in
% plv_raw_sig, phase_features, eog_canceller_nsca and ecg_strip_viewer_multichannel. Mirrors
% python/tests/unit/test_v510_eeg_emg_plot.py.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.TestData.visible = get(0, 'DefaultFigureVisible');
set(0, 'DefaultFigureVisible', 'off');
end

function teardownOnce(tc)
close all
set(0, 'DefaultFigureVisible', tc.TestData.visible);
end

% trigger_synch, emg_quantification: a trial that ends before onset + duration is an error

function test_trigger_synch_short_trial_is_an_error(tc)
rng(0);
trials = {randn(1, 3000), randn(1, 3000)}; % 12 s at 250 Hz
% onset at 11 s + 4 s: 3750 samples needed (was an index error that did not name the trial)
tc.verifyError(@() trigger_synch(trials, 250, [11 11], 4, []), 'trigger_synch:shortTrial');
tc.verifyError(@() trigger_synch(trials, 250, [4 11], 4, []), 'trigger_synch:shortTrial');
try
    trigger_synch(trials, 250, [4 11], 4, []);
catch err
    tc.verifySubstring(err.message, 'EEG trial 2 has 3000 samples: 3750 are needed');
end
emg = {randn(1, 3000), randn(1, 2500)};
try
    trigger_synch(trials, 250, [4 7], 4, emg);
    tc.verifyFail('no error for a short EMG trial');
catch err
    tc.verifyEqual(err.identifier, 'trigger_synch:shortTrial');
    tc.verifySubstring(err.message, 'EMG trial 2 has 2500 samples: 2750 are needed');
end
% trials of exactly the needed length pass
[ens, ~, ~, tv, synch_emg] = trigger_synch(trials, 250, [8 8], 4, trials([2 1]));
tc.verifySize(ens, [2 3000]); tc.verifySize(tv, [1 3000]); tc.verifySize(synch_emg{1}, [1 3000]);
end

function test_emg_quantification_short_trial_is_an_error(tc)
rng(0);
trials = {randn(1, 6000), randn(1, 6000)};
% onset 2001 + round(2*2048) samples: 6097 needed
tc.verifyError(@() emg_quantification(trials, 2048, [2001 2001], 2), 'emg_quantification:shortTrial');
try
    emg_quantification(trials, 2048, [1001 2001], 2);
    tc.verifyFail('no error for a short trial');
catch err
    tc.verifyEqual(err.identifier, 'emg_quantification:shortTrial');
    tc.verifySubstring(err.message, 'EMG trial 2 has 6000 samples: 6097 are needed');
end
% a trial of exactly the needed length passes: onset 1904 + 4096 = 6000
[q, synch, ~, tv] = emg_quantification(trials, 2048, [1904 1904], 2);
tc.verifySize(synch, [2 6000]); tc.verifySize(q, [1 6000]); tc.verifySize(tv, [1 6000]);
end

% ecg_strip_viewer_standard_grid: 25 mm/s and 10 mm/mV, 5 mm squares, for every layout

function test_standard_grid_paper_scale(tc)
fs = 500; t = (0 : 10*fs - 1)/fs; x = zeros(size(t));
for c = 0.3 : 1/1.2 : 10 - eps, x = x + exp(-((t - c)/0.02).^2); end
pdf = [tempname '.pdf'];
for n_leads = [1 3 12]
    close all
    names = arrayfun(@(k) sprintf('L%d', k), 0 : n_leads - 1, 'UniformOutput', false);
    ecg_strip_viewer_standard_grid(repmat(x, n_leads, 1), fs, names, 1, 0, 2.5, 't', pdf);
    fig = gcf; ax = findall(fig, 'type', 'axes'); ax = ax(end);
    ax.Units = 'centimeters'; fig.Units = 'centimeters';
    pos = ax.Position; xl = xlim(ax); yl = ylim(ax);
    % 0.4 s per cm (25 mm/s) and 1 mV per cm (10 mm/mV): it was 24.2 mm/s and 8.2 to 9.1 mm/mV.
    % The figure size is a whole number of pixels, so the scale is checked within 0.05 cm (about one pixel)
    tc.verifyEqual(pos(3)*0.4, diff(xl), 'AbsTol', 0.05*0.4, sprintf('%d leads', n_leads));
    tc.verifyEqual(pos(4), diff(yl), 'AbsTol', 0.05, sprintf('%d leads', n_leads));
    % the PDF page has the size of the figure (the on-screen size is a whole number of pixels)
    fig.PaperUnits = 'centimeters';
    tc.verifyEqual(fig.PaperSize, fig.Position(3 : 4), 'AbsTol', 0.05);
    tc.verifyTrue(isfile(pdf));
    delete(pdf);
end
close all
end

% A single channel given as a column vector is one channel

function [fs, t, x, x2] = two_signals()
rng(0); fs = 250; t = (0 : 4999)/fs;
x = sin(2*pi*10*t) + 0.5*randn(1, numel(t));
x2 = sin(2*pi*10*t + 1) + 0.5*randn(1, numel(t));
end

function test_plv_raw_sig_column_vectors(tc)
[fs, ~, x, x2] = two_signals();
ref = plv_raw_sig('Trad', x, fs, 10, [], [], [], x2);
tc.verifyEqual(plv_raw_sig('Trad', x', fs, 10, [], [], [], x2'), ref);
tc.verifyError(@() plv_raw_sig('Trad', x', fs, 10), ?MException); % one channel alone, whatever its orientation
end

function test_phase_features_column_vectors(tc)
[fs, t] = two_signals();
ph = 2*pi*10*t + pi*(t >= 5);
ph2 = 2*pi*10*t + 0.3;
ref = cell(1, 4); col = cell(1, 4);
[ref{:}] = phase_features(ph, fs, 0.2);
[col{:}] = phase_features(ph', fs, 0.2);
tc.verifyEqual(col, ref);
ref = cell(1, 5); col = cell(1, 5);
[ref{:}] = phase_features(ph, fs, 0.2, ph2);
[col{:}] = phase_features(ph', fs, 0.2, ph2');
tc.verifyEqual(col, ref);
end

function test_eog_canceller_nsca_column_reference(tc)
rng(0);
eeg = randn(4, 5000); eog = randn(1, 5000); eog(1000 : 1200) = 20*eog(1000 : 1200);
eeg = eeg + randn(4, 1)*eog;
sp = struct('num_noise_gevds', 1);
ref = eog_canceller_nsca(eeg, eog, 250, 0.5, 1, 'envelope-mean-fraction', 2.0, 'fixed', 'remove', sp, 'no', 0);
col = eog_canceller_nsca(eeg, eog', 250, 0.5, 1, 'envelope-mean-fraction', 2.0, 'fixed', 'remove', sp, 'no', 0);
tc.verifyEqual(col, ref);
end

function test_strip_viewer_multichannel_column_vector(tc)
fs = 250; t = (0 : 12*fs - 1)/fs; x = zeros(size(t));
for c = 0.3 : 1/1.2 : 12 - eps, x = x + exp(-((t - c)/0.02).^2); end
close all
ecg_strip_viewer_multichannel(x, fs);
n_row = numel(findall(gcf, 'type', 'line'));
close all
ecg_strip_viewer_multichannel(x', fs); % (it failed: one-sample leads)
tc.verifyEqual(numel(findall(gcf, 'type', 'line')), n_row);
close all
end
