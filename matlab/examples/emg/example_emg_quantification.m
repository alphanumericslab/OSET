% example_emg_quantification - EMG quantification: drift removal, notch and
%   band-pass; rectified EMG, linear envelope, moving RMS and Teager-Kaiser
%   energy; onset detection (envelope threshold and emg_onset) with the
%   activity windows; contraction features (duration, RMS, iEMG, peak);
%   mean and median frequency in sliding windows; the comparison of the
%   trials; and the averaged rectified EMG synchronized on the onsets
%   (emg_quantification), with its maximum slope.
%
%   The original study used BioSemi BDF recordings of hand and tongue
%   movements (not public); the trials are built from the muscle artifact
%   record of the MIT-BIH Noise Stress Test Database, with a gain step that
%   marks the movement onset.
%
% Revision History:
%   2018: First release (test_EMGanalysis_main of the ERP connectivity EMG
%       analysis toolbox, on private BDF recordings)
%   2026: Renamed (snake_case); trials built from the sample record
%       noise_0003 (the BDF recordings are not available; the
%       legacy script also used undefined variables). Python twin:
%       python/examples/emg/example_emg_quantification.py
%   2026: Rewritten as a tutorial of EMG quantification (preprocessing with
%       an explicit powerline notch, amplitude measures, onset detection,
%       contraction features, spectral measures, trial comparison)
%   2026: Renamed from test_emg_quantification (the test_ prefix is reserved for the unit tests).
%
% Esmaeil Seraj and Karthiga Mahalingam, 2018
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% EMG quantification: preprocessing, amplitude measures, onset detection, contraction features, spectral measures, and the trial average synchronized on the onsets.
% Surface electromyography (EMG) records the electrical activity of the muscles: the sum of the
% action potentials of the active motor units, a noise-like signal whose amplitude grows with the
% force of the contraction and whose spectrum lies mostly between 20 and a few hundred Hz. This
% example goes through the usual quantification chain, with the functions of `oset.emg` and of the
% generic filters:
%
% 1. preprocessing: drift (baseline) removal (`baseline_sliding_window_twice`), a powerline notch
%    (`notch_filter_iir`) and a band-pass (`butterworth_filter_zero_phase`);
% 2. amplitude measures over time: the rectified signal, the linear envelope (rectified and lowpass
%    filtered), the moving RMS, and the Teager-Kaiser energy, which also weights the instantaneous
%    frequency and sharpens the onsets;
% 3. onset detection: the envelope threshold (rest mean + k SD, held for a minimum duration) and
%    `emg_onset` (the trend of the windowed standard deviation);
% 4. features of each contraction: duration, RMS, integrated EMG and peak envelope;
% 5. spectral measures: the mean and median frequencies in sliding windows (their decrease during a
%    sustained contraction is the classical sign of muscle fatigue);
% 6. the comparison of the trials, and the average of the rectified trials synchronized on their
%    onsets (`emg_quantification`).
%
% The original recordings (BioSemi BDF files of a motor task) are not public; the trials are built
% from the muscle artifact record of the MIT-BIH Noise Stress Test Database (NSTDB, 360 Hz, ADC
% units): each trial is a 10-s excerpt, attenuated 20 times before a known onset (rest) and kept
% after it (contraction), so the detected onsets can be compared with the true ones (4.0, 4.5 and
% 3.6 s). The source is a muscle-artifact noise record, not a controlled contraction, so the trials
% show no fatigue and no physiological difference between them: the example illustrates the
% measures, not a motor effect.
%
% What to look for: the envelope and the moving RMS follow the contraction; the Teager-Kaiser
% energy rises sharply at the onset; the envelope detector finds the onsets within 0.1 s and
% `emg_onset` within about 0.2 s; the median frequency fluctuates without a trend (no fatigue in this
% data). Try a smaller attenuation before the
% onset (e.g. 0.3 instead of 0.05), a lower threshold factor `k_sd`, or another envelope cut-off.
%
% References: H. J. Hermens, B. Freriks, C. Disselhorst-Klug and G. Rau, "Development of
% recommendations for SEMG sensors and sensor placement procedures" (SENIAM), Journal of
% Electromyography and Kinesiology, vol. 10, no. 5, pp. 361-374, 2000,
% doi:10.1016/s1050-6411(00)00027-4. E. A. Clancy, E. L. Morin and R. Merletti, "Sampling,
% noise-reduction and amplitude estimation issues in surface electromyography," Journal of
% Electromyography and Kinesiology, vol. 12, no. 1, pp. 1-16, 2002, doi:10.1016/s1050-6411(01)00033-5.
% X. Li, P. Zhou and A. S. Aruin, "Teager-Kaiser energy operation of surface EMG improves muscle
% activity onset detection," Annals of Biomedical Engineering, vol. 35, no. 9, pp. 1532-1538, 2007,
% doi:10.1007/s10439-007-9320-z. C. J. De Luca, "Myoelectrical manifestations of localized muscular
% fatigue in humans," Critical Reviews in Biomedical Engineering, vol. 11, no. 4, pp. 251-279, 1984.
% E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and functional
% connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.

clear
close all
clc

%% Simulated trials
% Three 10-s excerpts of the muscle noise, each with a rest period (amplitude scaled by 0.05) before
% its true onset.
ma = load('noise_0003.mat');
fs = ma.fs;
onsets_true = [4.0, 4.5, 3.6]; % seconds
raw = cell(1, 3);
t = (0:3599)/fs;
for k = 1 : 3
    seg = ma.data(1, (k-1)*3600 + 1 : k*3600); % 10-s excerpts of the muscle noise
    gain = ones(size(seg));
    gain(t < onsets_true(k)) = 0.05; % rest, then contraction
    raw{k} = gain.*seg;
end

%% Preprocessing
% The drift is removed by subtracting two cascaded moving averages of 200 samples (0.56 s), the
% powerline line by a zero-phase notch at `f0` (60 Hz for this American recording; 50 Hz in
% Europe/Asia), and the signal is band-pass filtered between 20 Hz (removes the movement artefacts
% and the residual drift, as recommended for surface EMG) and 150 Hz (below the Nyquist frequency of
% 180 Hz; surface EMG sampled at 1 kHz or more is usually band-limited to about 450 Hz). The
% spectra of trial 1 before and after: the power below 20 Hz and above 150 Hz is removed; this
% record has no powerline line, so the notch only cuts a narrow dip at 60 Hz.
f0 = 60;            % powerline frequency (Hz): 60 Hz in the Americas, 50 Hz in Europe/Asia
notch_q = 30;       % notch quality factor: -3 dB width f0 / q = 2 Hz
band = [20, 150];   % EMG band (Hz), limited by fs / 2 = 180 Hz
clean = cell(1, 3);
for k = 1 : 3
    d = raw{k} - baseline_sliding_window_twice(raw{k}, 200, 200, 'mn');
    clean{k} = butterworth_filter_zero_phase(notch_filter_iir(d, fs, f0, q=notch_q), fs, band, btype='bandpass', order=2);
end

figure('Units', 'inches', 'Position', [1 1 14 4.5]);
sigs = {raw{1}, clean{1}};
lbls = {'raw', 'drift removal + notch + 20-150 Hz band-pass'};
for k = 1 : 2
    [P, f] = pwelch(sigs{k} - mean(sigs{k}), 360, 180, 360, fs);
    semilogy(f, P, 'DisplayName', lbls{k}); hold on
end
xline(f0, 'r:', 'DisplayName', sprintf('powerline (%g Hz)', f0));
xlabel('Frequency (Hz)'); ylabel('PSD (ADC units^2/Hz)');
title('Trial 1: the band-pass removes the power below 20 Hz');
legend('Location', 'eastoutside'); grid on

%% Amplitude measures
% On the preprocessed trial 1, around its onset: the full-wave rectified EMG $|x|$; the linear
% envelope, the rectified EMG lowpass filtered at `env_fc` = 6 Hz (zero phase; the usual 3-10 Hz
% range follows the force changes of a voluntary contraction); the moving RMS over `rms_win` = 250
% ms (a common window for the RMS amplitude; centered, so it starts rising half a window before the
% onset); and the Teager-Kaiser energy $\psi[n] = x[n]^2 - x[n-1]x[n+1]$, which grows with both the
% amplitude and the frequency and marks the onset sharply.
env_fc = 6;       % linear envelope cut-off (Hz)
rms_win = 0.25;   % moving RMS window (s)
env = cell(1, 3); mrms = cell(1, 3); tke = cell(1, 3);
for k = 1 : 3
    y = clean{k};
    env{k} = butterworth_filter_zero_phase(abs(y), fs, env_fc, btype='lowpass', order=2);
    mrms{k} = sqrt(movmean(y.^2, round(rms_win*fs)));
    tke{k} = [0, y(2:end-1).^2 - y(1:end-2).*y(3:end), 0];
end

zoom = t >= onsets_true(1) - 1 & t < onsets_true(1) + 1;
figure('Units', 'inches', 'Position', [1 1 14 8]);
tiledlayout(3, 1);
ax1 = nexttile;
plot(t(zoom), clean{1}(zoom), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.6); hold on
plot(t(zoom), abs(clean{1}(zoom)), 'k', 'LineWidth', 0.6);
ylabel('ADC units'); title('Preprocessed and rectified EMG');
legend('EMG', 'rectified', 'Location', 'eastoutside');
ax2 = nexttile;
plot(t(zoom), env{1}(zoom), 'b', 'LineWidth', 1.5); hold on
plot(t(zoom), mrms{1}(zoom), 'm', 'LineWidth', 1.5);
ylabel('ADC units'); title('Amplitude estimates');
legend(sprintf('linear envelope (%g Hz)', env_fc), sprintf('moving RMS (%g ms)', rms_win*1000), 'Location', 'eastoutside');
ax3 = nexttile;
plot(t(zoom), tke{1}(zoom), 'g', 'LineWidth', 0.8);
ylabel('ADC units^2'); title('Teager-Kaiser energy'); xlabel('Time (s)');
legend('Teager-Kaiser energy', 'Location', 'eastoutside');
for a = [ax1, ax2, ax3]
    xline(a, onsets_true(1), 'k--', 'LineWidth', 0.8, 'HandleVisibility', 'off');
    grid(a, 'on');
end
linkaxes([ax1, ax2, ax3], 'x');
sgtitle('Trial 1 around its true onset (dashed): every measure rises with the contraction');

%% Onset detection and activity windows
% The envelope detector: the threshold is the mean plus `k_sd` standard deviations of the envelope
% over a rest reference period (0.5 to 2.5 s of each trial, away from the filter edges), and the
% activity windows are the runs above the threshold that last at least `min_dur` = 0.1 s (shorter
% crossings are bursts of noise). `k_sd` = 10 because the rest period of these trials is the same
% muscle noise attenuated 20 times, with bursts; on a quiet physiological baseline, about 3 is usual.
% `emg_onset` (windows of 10 samples, threshold 0.5 times the SD of the whole trial) is shown for
% comparison. Both detectors anticipate the true onsets slightly, because the smoothing spreads the
% rise of the amplitude backwards.
k_sd = 10;       % threshold factor (rest mean + k_sd * rest SD)
min_dur = 0.1;   % minimum duration of an activity window (s)
ref = [round(0.5*fs), round(2.5*fs)]; % rest reference period (samples)
n_min = round(min_dur*fs);
onset_env = zeros(1, 3);
win_start = cell(1, 3); win_stop = cell(1, 3); th = zeros(1, 3);
for k = 1 : 3
    e = env{k};
    th(k) = mean(e(ref(1)+1 : ref(2))) + k_sd*std(e(ref(1)+1 : ref(2)));
    ap = [false, e > th(k), false];
    ap(2 : ref(2)+1) = false; % search after the reference period
    starts = find(~ap(1:end-1) & ap(2:end));  % first sample of each run
    stops = find(ap(1:end-1) & ~ap(2:end));   % first sample after each run
    keep = stops - starts >= n_min;
    win_start{k} = starts(keep); win_stop{k} = stops(keep);
    onset_env(k) = (win_start{k}(1) - 1)/fs;
end
onset_sampl = zeros(1, 3); onset_time = zeros(1, 3);
for k = 1 : 3
    [onset_sampl(k), onset_time(k)] = emg_onset(clean{k}, fs, 10, k, 0.5);
end
fprintf('true onsets (s):      %s\n', mat2str(onsets_true));
fprintf('envelope onsets (s):  %s\n', mat2str(round(onset_env, 2)));
fprintf('emg_onset onsets (s): %s\n', mat2str(round(onset_time, 2)));

figure('Units', 'inches', 'Position', [1 1 14 8]);
tiledlayout(3, 1);
axs = gobjects(1, 3);
for k = 1 : 3
    axs(k) = nexttile; hold on
    yl = [min(clean{k}), max(clean{k})];
    for i = 1 : numel(win_start{k})
        x0 = (win_start{k}(i) - 1)/fs; x1 = (win_stop{k}(i) - 1)/fs;
        patch([x0 x1 x1 x0], [yl(1) yl(1) yl(2) yl(2)], [1 1 0], 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    plot(t, clean{k}, 'Color', [0.6 0.6 0.6], 'LineWidth', 0.4, 'HandleVisibility', 'off');
    plot(t, env{k}, 'b', 'LineWidth', 1.2, 'DisplayName', 'envelope');
    yline(th(k), 'b:', 'DisplayName', sprintf('threshold (rest mean + %g SD)', k_sd));
    xline(onsets_true(k), 'k--', 'DisplayName', 'true onset');
    xline(onset_env(k), 'g', 'LineWidth', 1.5, 'DisplayName', 'envelope onset');
    xline(onset_time(k), 'r', 'LineWidth', 1.5, 'DisplayName', 'emg\_onset');
    ylabel(sprintf('Trial %d (ADC units)', k)); grid on; box on
end
legend(axs(1), 'Location', 'eastoutside');
xlabel(axs(3), 'Time (s)');
linkaxes(axs, 'x');
sgtitle('Detected onsets and activity windows (shaded) of the three trials');

%% Contraction features
% For each trial, the contraction spans from the start of its first activity window to the end of
% its last one (the envelope dips briefly below the threshold during the contraction): its duration,
% the RMS of the EMG, the integrated EMG (iEMG, the integral of the rectified EMG) and the peak of the
% envelope.
features = zeros(3, 4); % duration (s), RMS, iEMG (ADC units * s), peak envelope
for k = 1 : 3
    s0 = win_start{k}(1); s1 = win_stop{k}(end);
    y = clean{k}(s0 : s1-1);
    features(k, :) = [(s1 - s0)/fs, sqrt(mean(y.^2)), sum(abs(y))/fs, max(env{k}(s0 : s1-1))];
end
fprintf('trial   duration (s)   RMS (ADC)   iEMG (ADC*s)   peak envelope (ADC)\n');
for k = 1 : 3
    fprintf('%5d   %12.2f   %9.2f   %12.2f   %19.2f\n', k, features(k, :));
end

%% Mean and median frequency
% In 1-s windows with 0.5-s steps over each contraction, the Welch spectrum (128-sample Hamming
% segments, 256-point DFT) gives the mean frequency $\mathrm{MNF} = \sum f P(f) / \sum P(f)$ and the
% median frequency MDF, which splits the power in two halves, both within the EMG band (the MDF is
% quantized by the 1.4-Hz bins of the DFT). During a
% sustained fatiguing contraction they decrease (slower conduction of the muscle fibres); here
% they fluctuate without a trend, as expected from this data.
win = fs; step = fs/2;
mnf = cell(1, 3); mdf = cell(1, 3); rms_w = cell(1, 3); t_w = cell(1, 3);
for k = 1 : 3
    s0 = win_start{k}(1); s1 = win_stop{k}(end);
    for a = s0 : step : s1 - win
        y = clean{k}(a : a + win - 1);
        [P, f] = pwelch(y, 128, 64, 256, fs);
        inb = f >= band(1) & f <= band(2);
        P = P(inb); f = f(inb);
        mnf{k}(end+1) = sum(f.*P)/sum(P);
        mdf{k}(end+1) = f(find(cumsum(P) >= sum(P)/2, 1));
        rms_w{k}(end+1) = sqrt(mean(y.^2));
        t_w{k}(end+1) = (a - 1 + win/2)/fs;
    end
end
figure('Units', 'inches', 'Position', [1 1 14 4.5]); hold on
co = get(gca, 'ColorOrder');
for k = 1 : 3
    plot(t_w{k} - onset_env(k), mdf{k}, 'o-', 'Color', co(k, :), 'DisplayName', sprintf('MDF, trial %d', k));
    plot(t_w{k} - onset_env(k), mnf{k}, 's:', 'Color', co(k, :), 'DisplayName', sprintf('MNF, trial %d', k));
end
xlabel('Time from the contraction onset (s)'); ylabel('Frequency (Hz)');
title('Median (MDF) and mean (MNF) frequency in 1-s windows: no fatigue trend in this data');
legend('Location', 'eastoutside'); grid on; box on

%% Comparison of the trials
% The RMS and the median frequency of the 1-s windows of each trial (dots) and their medians
% (bars): a compact way to compare trials or conditions.
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
vals_all = {rms_w, mdf}; lbls = {'RMS (ADC units)', 'Median frequency (Hz)'};
titles = {'Windowed RMS per trial (red: median)', 'Windowed median frequency per trial (red: median)'};
for p = 1 : 2
    subplot(1, 2, p); hold on
    vals = vals_all{p};
    for k = 1 : 3
        n = numel(vals{k});
        plot(k + linspace(-0.15, 0.15, n), vals{k}, '.', 'Color', [0.4 0.4 0.4]);
        plot([k - 0.3, k + 0.3], median(vals{k})*[1 1], 'r', 'LineWidth', 2);
    end
    set(gca, 'XTick', 1:3, 'XTickLabel', {'trial 1', 'trial 2', 'trial 3'}); xlim([0.5 3.5]);
    ylabel(lbls{p}); title(titles{p}); grid on; box on
end

%% Trial average synchronized on the onsets
% `emg_quantification` removes the ECG that may contaminate the EMG (a 1-30 Hz estimate), aligns the
% trials on their onsets (here those of `emg_onset`), and averages the rectified trials over 2 s
% after the onset; `max_slope` is the largest increase of the quantified EMG between two samples.
[emg_quant, synch_emg, ecg_estimate, time_vec] = emg_quantification(clean, fs, onset_sampl, 2);
max_slope = max(diff(emg_quant))
trig = min(onset_sampl)/fs; % the onsets on the synchronized time axis (s)
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
plot(time_vec - trig, emg_quant, 'LineWidth', 1.5);
xline(0, 'r--');
xlabel('Time from the onset (s)'); ylabel('Quantified EMG (ADC units)');
title('emg\_quantification: average rectified EMG of the three trials, aligned on their onsets');
grid on
