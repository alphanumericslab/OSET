% example_eeg_connectivity - EEG functional connectivity around an event:
%   pairwise magnitude-squared coherence and phase locking values (PLV) in
%   the alpha band, the time course of the PLV (tc_plv) and its chance level
%   from trial-shuffling surrogates.
%
%   The original study used BioSemi BDF recordings of hand and tongue
%   movements (not public); eight 4-s trials are cut from the sample record
%   eeg_0003 upsampled to 2048 Hz, with a pseudo event at 2 s.
%
% Revision History:
%   2018: First release (test_connectivity_main of the ERP connectivity EMG
%       analysis toolbox, on private BDF recordings)
%   2026: Renamed (snake_case); trials from the sample record eeg_0003 (the
%       BDF recordings are not available); tc_plv replaces TCPLV. Python
%       twin: python/examples/eeg/example_eeg_connectivity.py
%   2026: Moved from examples/emg to examples/eeg; eight trials and six
%       channels for all the measures; coherence vs PLV of the channel pairs;
%       chance level of the PLV from trial-shuffling surrogates; labelled
%       figures
%   2026: Renamed from test_eeg_connectivity (the test_ prefix is reserved for the unit tests).
%
% Esmaeil Seraj and Karthiga Mahalingam, 2018
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% EEG functional connectivity around an event: pairwise coherence, PLV, the PLV time course and its chance level.
% Functional connectivity measures how strongly the activities of two brain regions are coupled.
% Two classical measures, computed between pairs of EEG channels in a frequency band, are:
%
% * the magnitude-squared coherence (MSC), a frequency-domain correlation that depends on both the
%   amplitudes and the phases of the two signals (`pw_coherence`);
% * the phase locking value (PLV), $\mathrm{PLV} = |\frac{1}{N}\sum_n e^{j(\phi_1(n) - \phi_2(n))}|$,
%   which only depends on the consistency of the phase difference (1: constant phase difference,
%   0: random phase differences) (`pw_plv` for all the pairs, `tc_plv` for the time course of one
%   pair or of one channel against all the others).
%
% Both are dimensionless, between 0 and 1. The functions work on trials aligned on an event (a
% movement onset in the original motor study) and return the measures in consecutive 1-s windows
% around it, so that the connectivity before and after the event can be compared. The PLV phases are
% estimated by the perturbed band-pass filters of `phase_est` (Seraj and Sameni, 2017), robust to the
% phase jumps of the low-amplitude segments.
%
% The original data (BioSemi BDF recordings of a motor task) are not public; this example cuts eight
% 4-s trials from a 31-channel EEG (eeg_0003, six channels used, upsampled to 2048 Hz, the rate of the
% original recordings) with a pseudo event at 2 s, so the values illustrate the functions rather than
% a physiological effect of the event.
%
% What to look for: the coherence and PLV matrices are symmetric with ones on the diagonal; the two
% measures are related but not equivalent (the coherence also depends on the amplitudes); and the PLV
% of unrelated signals (channels taken from different trials) is far from 0 in 1-s windows of a
% narrowband signal (about 0.55 to 0.67 here). This chance level is the reference against which a PLV
% must be judged: before the event, the PLV of channels 1 and 2 (0.70) is within the chance range;
% after it, the PLV (0.87) exceeds the surrogates, but the artefact of trial 1 right after the event,
% common to all the channels, raises their phase locking, so this is no evidence of a neural coupling.
% Try another band (e.g. [13, 30] Hz, beta), longer windows, or more
% perturbations (`pertnum`).
%
% References: J.-P. Lachaux, E. Rodriguez, J. Martinerie and F. J. Varela, "Measuring phase synchrony
% in brain signals," Human Brain Mapping, vol. 8, no. 4, pp. 194-208, 1999,
% doi:10.1002/(sici)1097-0193(1999)8:4<194::aid-hbm4>3.0.co;2-c. E. Seraj and R. Sameni, "Robust
% electroencephalogram phase estimation with applications in brain-computer interface systems,"
% Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017, doi:10.1088/1361-6579/aa5bba. E. Seraj
% and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and functional connectivity
% MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.

clear
close all
clc

%% Trials
% Six EEG channels are upsampled from 250 Hz to 2048 Hz (the sampling rate for which the default
% windows of the functions were tuned) and eight 4-s trials are cut, with the pseudo event at 2 s.
% The functions filter the raw trials in the band themselves. Trial 1 has a large deflection (an eye
% blink or a movement artefact) just after its pseudo event.
eeg = load('eeg_0003.mat');
fs = 2048;
up = resample(eeg.data(1:6, :)', 1024, 125)'; % 250 Hz -> 2048 Hz
n_trials = 8; L = 4*fs; % eight trials of 4 s (8192 samples)
trials = cell(1, n_trials);
for k = 1 : n_trials
    trials{k} = up(:, k*L+1 : (k+1)*L);
end
band = [8, 13];       % alpha band (Hz)
event = 2;            % pseudo event time in each trial (s)
duration = [-1, 1];   % two 1-s windows: before and after the event
pertnum = 5;          % perturbed filters of phase_est (more: smoother phases, longer run)

t = (0:L-1)/fs - event;
figure('Units', 'inches', 'Position', [1 1 14 5.5]); hold on
for c = 1 : 6
    plot(t, trials{1}(c, :)/std(trials{1}(c, :)) - 4*(c-1), 'k', 'LineWidth', 0.6);
end
xline(0, 'r:');
set(gca, 'YTick', -4*(5:-1:0), 'YTickLabel', arrayfun(@(c) sprintf('ch %d', c), 6:-1:1, 'UniformOutput', false));
xlabel('Time re event (s)');
title('Trial 1: six EEG channels (each scaled to unit SD); the functions compare such pairs');
grid on; box on

%% Coherence and PLV matrices
% `pw_coherence` and `pw_plv` return one channel x channel matrix per 1-s window of [-1, 1] s around
% the event, averaged over the trials. The matrices of the window before the event are shown.
coh = pw_coherence(trials, fs, event, band, duration, 'noplot');
plv = pw_plv(trials, fs, event, band, duration, pertnum, 'noplot');
coh1 = coh{1};
plv1 = plv{1};
figure('Units', 'inches', 'Position', [1 1 14 5.5]);
tiledlayout(1, 2);
Ms = {coh1, plv1}; names = {'Magnitude-squared coherence', 'Phase locking value'};
for k = 1 : 2
    nexttile
    imagesc(Ms{k}, [0 1]); axis image
    cb = colorbar; cb.Label.String = 'dimensionless (0 to 1)';
    set(gca, 'XTick', 1:6, 'YTick', 1:6);
    xlabel('Channel'); ylabel('Channel');
    title([names{k} ', 8-13 Hz, -1 to 0 s']);
end
sgtitle('Both matrices are symmetric with a unit diagonal');

%% Coherence vs PLV
% The 15 channel pairs in both windows: the PLV, which ignores the amplitudes, and the coherence,
% which weights the phase relation by them, are related but not equivalent (their correlation over
% the pairs is printed).
coh_pairs = []; plv_pairs = [];
for w = 1 : 2
    for i = 1 : 6
        for j = i+1 : 6
            coh_pairs(end+1) = coh{w}(i, j); %#ok<SAGROW>
            plv_pairs(end+1) = plv{w}(i, j); %#ok<SAGROW>
        end
    end
end
figure('Units', 'inches', 'Position', [1 1 8 5.5]);
plot(coh_pairs(1:15), plv_pairs(1:15), 'o'); hold on
plot(coh_pairs(16:end), plv_pairs(16:end), 's');
plot([0 1], [0 1], 'k:', 'LineWidth', 0.8);
xlim([0 1]); ylim([0 1]); axis square
xlabel('Magnitude-squared coherence'); ylabel('Phase locking value');
title('15 channel pairs, 8-13 Hz');
legend('-1 to 0 s', '0 to 1 s', 'Location', 'eastoutside'); grid on
c = corrcoef(coh_pairs, plv_pairs);
fprintf('correlation of coherence and PLV over the pairs: %.2f\n', c(1, 2));

%% PLV time course and its chance level
% `tc_plv` gives the PLV of channels 1 and 2 in each window, and of channel 6 against all the
% channels ('all'). The chance level is the PLV of unrelated signals with the same spectra: channel 1
% of each trial paired with channel 2 of the trial `shift` = 1, 2 or 3 trials later (trial-shuffling
% surrogates; their mean and maximum are shown). In a 1-s window an 8-13 Hz signal has only about
% ten cycles and its phase difference with another narrowband signal drifts slowly, so even
% unrelated channels have a PLV far above 0; averaging the PLVs of several trials does not remove
% this bias, as each trial's PLV is biased upwards. A PLV is meaningful only above this level (the
% numbers differ slightly between MATLAB and Python, whose perturbed filters use different random
% draws).
pair = tc_plv(trials, fs, event, band, duration, [1, 2], pertnum);
to_c6 = tc_plv(trials, fs, event, band, duration, 'all', pertnum);
chance = zeros(3, 2);
for shift = 1 : 3
    shuffled = cell(1, n_trials);
    for k = 1 : n_trials
        shuffled{k} = [trials{k}(1, :); trials{mod(k - 1 + shift, n_trials) + 1}(2, :)];
    end
    chance(shift, :) = tc_plv(shuffled, fs, event, band, duration, [1, 2], pertnum);
end
pair_chance = mean(chance, 1);
fprintf('PLV of channels 1 and 2 per window:      %s\n', mat2str(round(pair(:)', 3)));
fprintf('chance level (3 shuffles), mean and max: %s %s\n', mat2str(round(pair_chance, 3)), mat2str(round(max(chance, [], 1), 3)));

steps = {'-1 to 0 s', '0 to 1 s'};
figure('Units', 'inches', 'Position', [1 1 14 5]);
subplot(121)
b = bar(1:2, [pair(:), pair_chance(:)]); hold on
xe = b(2).XEndPoints;
errorbar(xe, pair_chance, pair_chance - min(chance, [], 1), max(chance, [], 1) - pair_chance, 'k.', 'HandleVisibility', 'off');
set(gca, 'XTick', 1:2, 'XTickLabel', steps); ylim([0 1]);
ylabel('PLV (0 to 1)'); title('tc\_plv of one pair vs its chance level');
legend('channels 1 and 2', 'chance: shuffled trials (mean, min-max)', 'Location', 'eastoutside'); grid on
subplot(122)
imagesc(to_c6, [0 1]);
cb = colorbar; cb.Label.String = 'PLV (0 to 1)';
set(gca, 'XTick', 1:2, 'XTickLabel', steps, 'YTick', 1:6);
ylabel('Channel'); title('tc\_plv ''all'': channel 6 vs every channel');
