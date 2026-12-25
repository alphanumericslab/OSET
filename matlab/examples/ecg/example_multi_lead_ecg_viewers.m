% example_multi_lead_ecg_viewers - Multi-lead ECG strip viewers: the
%   multichannel strip, the standard 12-lead grid, the preprocessing
%   overview with its beat waterfall and the multichannel plot.
%
% Revision History:
%   2023: First release (test_multi_lead_ecg_viewers, a function reading the
%       PTB database from the local PhysioNet folder)
%   2026: A script on the PTB sample record ecg_0008 (the
%       same database); the waterfall viewer (ecg_strip_viewer_waterfall)
%       is under development and was left out; the standard grid page,
%       which ecg_strip_viewer_standard_grid prints to LandscapePage.pdf in
%       the current folder, is printed in the temporary folder. Python twin:
%       python/examples/ecg/example_multi_lead_ecg_viewers.py
%   2026: The waterfall viewer is back (rewritten on the current OSET
%       filters), with 50 Hz mains (the PTB records were made in Germany;
%       the original used 60 Hz), and a second call on leads I and II with
%       non-default options (lead III, wavelet denoising, phase-domain
%       averaging)
%   2026: The lead I waterfall detects its R-peaks with min_peak_distance =
%       0.3 s (peak_det_likelihood took two T waves for R-peaks with the
%       default 0.2 s); the counts of both settings are printed
%   2026: Renamed from test_multi_lead_ecg_viewers (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2023
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Multi-lead ECG strip viewers: the multichannel strip, the standard 12-lead grid, the waterfall overview and a panel plot
% OSET provides two viewers of multilead ECGs in the format of clinical ECG printouts:
%
% * `ecg_strip_viewer_multichannel`: all leads stacked, over a short and a long time window;
% * `ecg_strip_viewer_standard_grid`: a page on the standard ECG paper grid (major ticks of 0.2 s and
%   0.5 mV): short strips of all leads, a long strip of a reference lead with its R-peaks, and a 1 mV /
%   0.2 s calibration pulse (the MATLAB version also prints the page to a PDF file).
%
% A third viewer, `ecg_strip_viewer_waterfall`, is a quality-check page for a preprocessing chain:
% it removes the baseline wander and the mains interference, optionally denoises the leads, finds
% the lead with the best beat signal-to-noise ratio and shows its average beat and all its beats as
% a 3-D waterfall.
%
% What to look for: the leads in the layout clinicians are used to; the calibration pulse gives the
% amplitude and time scales; in the waterfall, beats that differ from their neighbours (ectopic
% beats, artefacts, missed or false R-peaks).

clear
close all
clc

%% Data
% A PTB record (12 leads + Frank leads, 1 kHz), converted to mV with the ADC gains, 25 s, bandpass
% filtered between 0.25 and 80 Hz.
rec = load('ecg_0008.mat');
fs = rec.fs;
data = (double(rec.data) - rec.adc_zero') ./ rec.adc_gain'; % in mV
ch_names = strsplit(rec.channel_names, ',');

data = data(:, 1 : round(25.0*fs));
data = data - lp_filter_zero_phase(data, 0.25/fs);
data = lp_filter_zero_phase(data, 80.0/fs);

%% The viewers
ref_ch = 1;
t1_small = 0.0;
t2_small = 2.5;
t1_long = 0.0;
t2_long = 12.0;
ecg_strip_viewer_multichannel(data(1 : 12, :), fs, ch_names, ref_ch, t1_small, t2_small, t1_long, t2_long, 'Sample Record');
here = cd(tempdir); % the standard grid page is printed to LandscapePage.pdf
ecg_strip_viewer_standard_grid(data(1 : 12, 1 : round(t2_long * fs)), fs, ch_names, ref_ch, t1_small, t2_small, 'Sample Record');
cd(here);

%% Preprocessing overview and beat waterfall of lead I
% `ecg_strip_viewer_waterfall` runs a preprocessing chain and summarizes it on one page. With the
% default options the chain is: the baseline wander is estimated by moving medians and a moving
% average (windows of about 0.2 to 0.35 s, shorter than a beat, so that the median skips the QRS
% complexes), the mains interference is removed by a zero-phase IIR notch at f_mains, and no
% further denoising is applied. The R-peaks of the result are detected, the beats are stacked
% around their R-peaks, and the beat signal-to-noise ratio (SNR) of each lead compares the
% energy of its average beat with the energy of the beat-to-beat differences.
%
% The page shows, from top to bottom: the raw lead with its estimated baseline (the baseline
% should follow the slow drifts but not the waves), the preprocessed lead with its R-peaks, the
% heart rate, and at the bottom the average beats over all beats (left) and the beat waterfall
% (right). On this record, at about 57 beats per minute, the default windows (kept from the
% original function) are short enough for the baseline to rise a little under the T waves; try
% longer windows (the options w1 to w4, in seconds). The PTB records were made in Germany,
% where the mains frequency is 50 Hz.
%
% The R-peaks are detected by `peak_det_likelihood` on the preprocessed lead. On lead I of this
% record, whose T waves are nearly as large as its QRS complexes, its default parameters take two
% T waves for R-peaks (about 265 ms after the preceding R-peak), and these two "beats" corrupt the
% robust median beat and the waterfall. Its `min_peak_distance` (the half width, in s, of the window
% over which a candidate must be the maximum of the QRS envelope; default 0.2 s) is therefore set to
% 0.3 s: a T wave 0.2 to 0.3 s after its R-peak can no longer be a candidate, while beats down to 0.3 s
% apart (heart rates up to 200 beats per minute, far above the 57 beats per minute of this record) are
% still detected. The printed counts compare the default with this setting on the same preprocessed
% lead.
f_mains = 50.0; % Hz
wf_params = struct('peak_det_params', struct('min_peak_distance', 0.3)); % s: no T wave taken for an R-peak (see the text)
[x_denoised, baseline_reference, x_mains_cancelled, results_I] = ecg_strip_viewer_waterfall(data(1, :), fs, f_mains, 'Sample Record', wf_params);
[~, pk_default] = peak_det_likelihood(results_I.x_denoised(1, :), fs);
fprintf('R-peaks of lead I: %d with the default min_peak_distance (0.2 s), %d with 0.3 s\n', ...
    numel(pk_default), numel(results_I.peak_indexes));

%%
% The same viewer on leads I and II, with options: lead III is built as II - I (the polarity of
% lead I is checked against lead II first), the leads are denoised by wavelet shrinkage, and the
% beats are averaged in the cardiac phase domain (each beat stretched to one cycle, -pi to pi, so
% beats of different lengths line up). The title gives the lead of highest SNR and the next line
% the SNR of every lead. Try other options: 'TIKHONOV' or 'GP_FILTER' denoising, or the source
% separation option apply_source_separation. The Kalman notches ('KFNOTCH', 'KFNOTCH2') track
% slow changes of the amplitude and phase of the mains interference. By default they use the
% tuning of notch_filter_kalman and notch_filter_kalman_adaptive; the original 2006 tuning
% (kf_tuning = 'legacy-2006') makes a much wider notch that also removes part of the ECG (compare
% the R-peaks and the SNRs); the variances kf_q and kf_r set the notch width directly.
params = struct('build_lead_III', 1, 'correct_lead_I_polarity', 1, 'denoising_method', 'WAVELET', ...
    'beat_avg_method', 'PHASE');
[x_denoised_2, ~, ~, results] = ecg_strip_viewer_waterfall(data(1 : 2, :), fs, f_mains, 'Sample Record, leads I and II', params);
snr_leads = results.snr; % beat SNR of leads I, II and III (dB)

%% Panel plot of all channels
plot_multichannel_data(data, 4, 'b', fs, 'Sample Record');
