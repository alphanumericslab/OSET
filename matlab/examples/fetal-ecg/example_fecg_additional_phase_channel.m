% example_fecg_additional_phase_channel - ICA (JADE) of a maternal-fetal
%   recording augmented with a fetal R-peak (phase) channel, compared with
%   the ICA of the recording alone.
%
% Revision History:
%   2008: First release (testFECGExtractionWithAdditionalPhaseChannel)
%   2026: Renamed (snake_case); jade_r replaces jadeR; the fetal peaks are
%       detected on the fetal component of jade_r (component 8; the legacy
%       script used component 7 of jadeR, whose component order differs);
%       the peak search skips the first and last 10 samples (the legacy loop
%       indexed outside the signal). Python twin:
%       python/examples/fetal-ecg/example_fecg_additional_phase_channel.py
%   2026: the fetal R-peaks of peak_det_likelihood build the impulse channel; the naive
%       detector is kept for comparison.
%   2026: Renamed from test_fecg_additional_phase_channel (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% ICA (JADE) of a maternal-fetal recording augmented with a fetal R-peak (phase) channel
% ICA of maternal abdominal recordings separates the maternal ECG, the fetal ECG and noise, but the
% fetal components may be split or mixed with noise when the fetal ECG is weak. Prior knowledge can
% help: if the fetal R-peaks are known, an artificial channel with impulses at the fetal R-peaks can
% be appended to the data before ICA. This channel shares the fetal beat timing with the fetal ECG
% and guides the separation towards it; it is set to zero after the separating matrix is estimated,
% so it does not appear in the components.
%
% What to look for: the impulse channel needs every fetal R-peak, so the peaks are detected with
% `peak_det_likelihood` on the fetal independent component; a naive threshold detector (local maxima
% above a fixed level, the legacy code) is kept for comparison. On this recording the naive detector
% finds 15 of the 22 fetal beats (its RR series jumps to two and three times the fetal RR of about
% 450 ms), while `peak_det_likelihood` finds all 22 with a regular RR series. The augmented ICA is then
% compared with the original ICA (the number of the most correlated original component is given on
% each panel). Here the fetal ECG is already well separated by the ICA of the recording alone, so
% the impulse channel changes little, with either detector: each of the first 8 augmented components
% is the original component of the same number (correlation coefficients above 0.99 in magnitude),
% and the ninth one, the extra component of the augmented data, is most correlated with component 1
% (about 0.70). The prior is meant for recordings where the fetal ECG is weak; it can only help if
% its impulses are at the right beats.

clear
close all
clc

%% ICA of the recording
% The 8 channels of the DaISy maternal-fetal recording (5 abdominal and 3 thoracic channels).
rec = load('fetal_ecg_0001.mat');
data = rec.data;
fs = rec.fs;
W0 = jade_r(data);
s0 = W0*data;
N = size(data, 2);

%% The fetal R-peaks
% The fetal R-peaks are detected on the fetal independent component (component 8), first with the
% naive detector of the legacy code (local maxima above a fixed threshold `th`, within 10 samples on
% each side), then with `peak_det_likelihood`, with these settings:
%
% - `filter_type` 'WAVELET': the QRS-band wavelet details, the detector's filter for raw ECG;
% - `min_peak_distance` 0.15 s: the half window in which a candidate must be the envelope maximum;
%   fetal RR intervals stay above 0.3 s (heart rates below 200 beats per minute), so two fetal beats
%   cannot fall in one window (the default, 0.2 s, is set for adult heart rates);
% - `PEAK_SIGN` 'AUTO': the sign of an independent component is arbitrary, so the polarity of the
%   R-peaks is taken from the data.
ch = s0(8, :);
th = 3; % threshold of the naive detector (units of the component, unit variance)
naive = [];
for i = 11 : N-10
    if (th > 0 && ch(i) > th && max(ch(i-10:i+10)) == ch(i)) || (th < 0 && ch(i) < th && min(ch(i-10:i+10)) == ch(i))
        naive(end + 1) = i; %#ok<AGROW>
    end
end
params = struct('filter_type', 'WAVELET', 'min_peak_distance', 0.15, 'PEAK_SIGN', 'AUTO');
[~, ~, fpeaks] = peak_det_likelihood(ch, fs, params);
fprintf('Fetal R-peaks: naive detector %d, peak_det_likelihood %d; median RR %.0f ms\n', ...
    length(naive), length(fpeaks), 1000 * median(diff(fpeaks)) / fs);

%% Fetal R-peaks of the two detectors
% **Figure: the fetal R-peaks of the two detectors on 4 s of the fetal component (top) and their RR
% series (bottom).** The naive detector misses the fetal beats whose R-peak is below its threshold,
% and each miss doubles or triples an RR interval; `peak_det_likelihood` marks every beat, and its RR
% series is flat at the fetal rhythm.
t = (0 : N-1) / fs;
zoom = t <= 4;
green = [0.17 0.63 0.17]; red = [0.84 0.15 0.16];
figure('Position', [100 100 1400 700]);
subplot(2, 1, 1); hold on;
plot(t(zoom), ch(zoom), 'k', 'LineWidth', 0.8);
nz = naive((naive - 1) / fs <= 4); fz = fpeaks((fpeaks - 1) / fs <= 4);
plot(t(fz), ch(fz), 'o', 'Color', green, 'MarkerSize', 10);
plot(t(nz), ch(nz), 'x', 'Color', red, 'MarkerSize', 8, 'LineWidth', 2);
yline(th, ':', 'Color', red);
xlabel('time (s)'); ylabel('amplitude (unit variance)');
title('Fetal R-peaks on the fetal independent component, 0 to 4 s');
legend('fetal independent component', 'peak\_det\_likelihood', sprintf('naive (threshold %g)', th), ...
    'naive threshold', 'Location', 'southeast', 'NumColumns', 2); grid on; box on;
subplot(2, 1, 2); hold on;
plot(t(naive(2:end)), 1000 * diff(naive) / fs, 'x-', 'Color', red);
plot(t(fpeaks(2:end)), 1000 * diff(fpeaks) / fs, 'o-', 'Color', green, 'MarkerFaceColor', green);
xlabel('time (s)'); ylabel('RR interval (ms)'); title('Fetal RR series');
legend('naive', 'peak\_det\_likelihood', 'Location', 'northeast'); grid on; box on;

%% The fetal R-peak channel
% The channel has negative impulses at the fetal R-peaks. With the naive peaks, the augmented ICA is
% run as well, to compare the two channels.
%
% **Figure: the two impulse channels.** The channel from the naive peaks has gaps at the missed
% beats; the channel from `peak_det_likelihood` has one impulse per fetal beat.
phase = zeros(1, N);
phase(fpeaks) = -1;
phase_naive = zeros(1, N);
phase_naive(naive) = -1;
figure('Position', [100 100 1400 450]);
phs = {phase_naive, phase}; nms = {'naive peaks', 'peak\_det\_likelihood peaks'}; cls = {red, green};
for k = 1 : 2
    subplot(2, 1, k);
    plot(t, phs{k}, 'Color', cls{k});
    ylabel('impulse'); title(sprintf('Impulse channel, %s (%d impulses)', nms{k}, -sum(phs{k}))); grid on;
end
xlabel('time (s)');

%% ICA of the augmented data
% ICA of the augmented data; the impulse channel is removed after separation
data2 = [data ; phase];
W1 = jade_r(data2);
data2(end,:) = 0;
s3 = W1*data2;
% the same with the naive impulse channel
data2n = [data ; phase_naive];
W1n = jade_r(data2n);
data2n(end,:) = 0;
s3n = W1n*data2n;
sets = {s3, s3n}; snames = {'peak_det_likelihood', 'naive'};
for k = 1 : 2
    c = zeros(1, size(s0, 1));
    for i = 1 : size(s0, 1)
        cc = corrcoef(sets{k}(i, :), s0(i, :));
        c(i) = abs(cc(1, 2));
    end
    fprintf('Augmented ICA (%s peaks): |correlation| of components 1-8 with the original ones %.3f or more\n', snames{k}, min(c));
end

%% Results
% The components of the augmented ICA (impulse channel from peak_det_likelihood; blue, normalized),
% each with the most correlated component of the original ICA (red); the labels give the numbers of
% the new and (in parentheses) the original components.
% the most correlated component of the original ICA for each new component
match = zeros(1, size(s3, 1));
for i = 1 : size(s3, 1)
    c = zeros(1, size(s0, 1));
    for j = 1 : size(s0, 1)
        c(j) = max(xcorr(s3(i,:)/std(s3(i,:)), s0(j,:)/std(s0(j,:))));
    end
    [~, match(i)] = max(c);
end
figure
for i = 1 : size(s3, 1)
    subplot(size(s3, 1), 1, i);
    plot(t, s0(match(i),:)/std(s0(match(i),:)), 'r');
    hold on
    plot(t, s3(i,:)/std(s3(i,:)), 'b');
    ylabel(sprintf('%d (%d)', i, match(i)));
    grid
    if i < size(s3, 1), set(gca, 'XTickLabel', []); end
end
xlabel('time(s)');
