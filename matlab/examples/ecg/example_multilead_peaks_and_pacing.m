% example_multilead_peaks_and_pacing - Multilead R-peak refinement and correction, and pacemaker spikes, on a 12-lead ECG.
%
%   The R-peaks of a 12-lead ECG refined on the multilead energy and
%   corrected (false peaks removed, missed beats found), then pacemaker
%   spikes added to the record, detected, removed and classified.
%
% Revision History:
%   2026: First release. Python twin: python/examples/ecg/example_multilead_peaks_and_pacing.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Multilead R-peak refinement and correction, and pacemaker spikes, on a 12-lead ECG
% The R-peaks of a 12-lead ECG are found on all the leads together, then corrected:
%
% * `ecg_prefilter_diagnostic`: the diagnostic pre-filter of a 12-lead ECG (high-pass for the baseline
%   wander, notch at the mains frequency when its line is found);
% * `peak_det_refine_multilead`: moves each candidate R-peak to the maximum of the multilead energy (the
%   sum over the leads of the squared ECG) and merges candidates closer than a refractory period;
% * `peak_det_reject_low_energy`: removes the candidates whose QRS-band energy is much lower than that
%   of the other beats (false detections);
% * `peak_det_gap_search`: searches the gaps longer than the usual RR interval for missed beats.
%
% Pacemaker spikes are then added to the record (narrow pulses 40 ms before each R-peak, as a ventricular
% pacemaker would give) and processed by:
%
% * `pace_spike_detect`: finds the spikes (fast, large, narrow deflections on several leads);
% * `pace_spike_remove`: replaces the samples of each spike by an interpolation;
% * `pace_spike_classify`: assigns each spike to a beat and a chamber (atrial or ventricular) from its
%   distance to the R-peak.
%
% What to look for: the false peaks added between the beats are removed, the deleted beats are found
% again (within a few ms), and the spikes are found at the samples where they were added; the removal
% leaves a residual of about 0.1 mV at the spikes. Try other positions of the
% spikes, e.g. 160 ms before the R-peaks (atrial pacing).

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data and pre-filter
% ecg_0006 is a PTB-XL record: 12 leads x 10 s at 500 Hz, stored as integers at 1000 per mV, i.e. in uV.
% The sample indexes are printed 1-based in both languages.
rec = load('ecg_0006.mat');
raw = double(rec.data); % uV
fs = double(rec.fs);
t = (0 : size(raw, 2)-1) / fs;
ints = @(v) strtrim(sprintf('%d ', v)); % sample indexes as text
[x, info] = ecg_prefilter_diagnostic(raw, fs);
disp(info.text)

%% Multilead refinement of the R-peaks
% The candidates are the consensus R-peaks of `peak_det_likelihood`; `peak_det_refine_multilead`
% searches the energy maximum within +/-100 ms of each candidate (about half a QRS complex either side)
% and merges peaks closer than 200 ms (a heart rate above 300 bpm is not physiological).
[~, ~, cand] = peak_det_likelihood(x, fs);
search_ms = 100.0; refractory_ms = 200.0; % ms
[r, energy] = peak_det_refine_multilead(x, fs, cand, search_ms=search_ms, refractory_ms=refractory_ms);
fprintf('R-peaks: %s\n', ints(r));

%% False and missed beats
% A false peak is added halfway between each pair of beats; `peak_det_reject_low_energy` removes the
% candidates with less than 2 % of the reference QRS-band energy (its default, an amplitude ratio of
% about 0.14). Then beats 3 and 6 are deleted; `peak_det_gap_search` searches the gaps longer than 1.6
% times the median RR interval (its default: a missed beat doubles an interval).
%
% The figure shows the multilead energy (the sum over the leads of the squared ECG, normalised to its
% maximum), on which these functions work: the false peaks (grey crosses) fall where the energy is low
% and are all rejected, the kept peaks sit on the energy maxima of the beats, and the two deleted beats
% (red stars) are found again on their maxima.
false_peaks = r(1:end-1) + floor(diff(r) / 2);
[kept, removed] = peak_det_reject_low_energy(x, fs, sort([r, false_peaks]), energy_frac=0.02);
fprintf('%d false peaks added, %d removed; all the beats kept: %s\n', length(false_peaks), ...
    length(removed), mat2str(isequal(kept, r)));
deleted = [3 6]; % beats 3 and 6 (1-based)
given = r; given(deleted) = [];
[found, added] = peak_det_gap_search(x, fs, given, gap_factor=1.6);
fprintf('deleted: %s  found again: %s\n', ints(r(deleted)), ints(added));
e = energy / max(energy); % normalised multilead energy
figure('Position', [100 100 1100 420]);
colororder(gcf, line_colors);
plot(t, e, 'b', 'LineWidth', 0.8); hold on
plot(t(false_peaks), e(false_peaks), 'x', 'Color', [0.4 0.4 0.4], 'MarkerSize', 10, 'LineWidth', 1.5);
plot(t(kept), e(kept), 'go', 'MarkerSize', 10);
plot(t(added), e(added), 'r*', 'MarkerSize', 14);
ylim([-0.05 1.4]);
xlabel('time (s)'); ylabel('energy (normalised)');
title('Correction of the R-peaks: false peaks rejected, missed beats found (ecg\_0006)');
legend('multilead energy (normalised)', 'false peaks (rejected)', 'kept by peak\_det\_reject\_low\_energy', ...
    'deleted beats found by peak\_det\_gap\_search', 'Location', 'north', 'NumColumns', 2);
grid on

%% Pacemaker spikes
% A spike of 3000 uV (3 mV, a typical unipolar pacing artefact on the surface ECG), one sample wide and
% of alternating polarity over the leads, is added 40 ms before each R-peak. `pace_spike_detect` finds
% them with its default thresholds; on the original record it finds none.
spikes_true = r - round(0.04 * fs); % samples: 40 ms before each R-peak
lead_sign = ones(12, 1); lead_sign(2:2:end) = -1; % polarity alternating over the leads
spike_amp = 3000.0; % uV
paced = raw;
paced(:, spikes_true) = paced(:, spikes_true) + spike_amp * lead_sign;
[spikes, amp, extent] = pace_spike_detect(paced, fs);
fprintf('added   : %s\n', ints(spikes_true));
fprintf('detected: %s\n', ints(spikes));
fprintf('spikes found in the original record: %d\n', numel(pace_spike_detect(raw, fs)));

%% Spike removal and classification
% `pace_spike_remove` interpolates over the extent of each spike given by the detector.
% `pace_spike_classify` calls a spike ventricular when it precedes an R-peak by at most 120 ms (no QRS
% onsets are given here): every beat is ventricularly paced.
%
% The figure shows, above, lead II with the spikes and the detected spike positions; below, a zoom of
% 160 ms around the second spike: after the removal the trace follows the original ECG again, except for
% a small residual over the few samples of the spike.
clean = pace_spike_remove(paced, spikes, fs, extent=extent);
fprintf('largest difference to the original record: %.1f uV\n', max(abs(clean(:) - raw(:))));
[chamber, beat_of_spike, beat_paced] = pace_spike_classify(spikes, r, fs);
fprintf('chambers   : %s\n', strjoin(unique(chamber), ', '));
fprintf('paced beats: %d of %d ventricular\n', sum(strcmp(beat_paced, 'ventricular')), length(r));
zoom = 0.08; % s: half-width of the zoom around the second spike
figure('Position', [100 100 1100 650]);
colororder(gcf, line_colors);
subplot(2, 1, 1);
plot(t, paced(2, :) / 1000, 'LineWidth', 0.8); hold on
plot(t(spikes), paced(2, spikes) / 1000, 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlim([0 3]); ylim([-3.4 1.2]); % mV: the spikes, with room for the legend above the ECG
xlabel('time (s)'); ylabel('amplitude (mV)');
title('Pacemaker spikes added 40 ms before each R-peak, and their detection');
legend('lead II with spikes', 'detected spikes (pace\_spike\_detect)', 'Location', 'north', 'NumColumns', 2);
grid on
subplot(2, 1, 2);
plot(t, paced(2, :) / 1000, 'LineWidth', 1); hold on
plot(t, clean(2, :) / 1000, 'LineWidth', 2);
plot(t, raw(2, :) / 1000, 'k:', 'LineWidth', 1.5);
xlim(t(spikes(2)) + [-zoom zoom]); ylim([-0.4 0.5]); % mV: the ECG scale (the spike goes off the scale)
xlabel('time (s)'); ylabel('amplitude (mV)');
title('Zoom on the second spike: the removal restores the ECG');
legend('with spike', 'spike removed (pace\_spike\_remove)', 'original', 'Location', 'southeast');
grid on
