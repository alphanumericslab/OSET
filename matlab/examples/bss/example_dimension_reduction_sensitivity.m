% example_dimension_reduction_sensitivity - Sensitivity of the ECG segments (the
%   whole beat, QRS, T and P waves) to dimension reduction by PCA, ICA (JADE)
%   and periodic component analysis (PiCA): the SNR of the reconstructed
%   segments versus the number of removed dimensions, on the 15 leads of a
%   PTB record and on its 11 main principal components.
%
% Revision History:
%   2008: First release (testPCASensitivity, testICASensitivity,
%       testPiCASensitivity and their _MSE, _MSE1, _MSE2 variants)
%   2026: The nine legacy scripts are one example (snake_case): the SNR
%       (dB) of each segment is computed for the three methods, and the
%       normalized MSE (dB) is -SNR; the _MSE2 variants are the reduced
%       (11-dimensional) data. peak_det_local_search, jade_r and
%       pica replace PeakDetection, jadeR and PiCA;
%       the ICA separating matrix is computed once (the legacy loop
%       recomputed the same matrix); the eigenvectors of the reduced data
%       are sign-normalized (largest entry positive) so that MATLAB and
%       Python give the same reduced data.
%   2026: R-peaks by peak_det_likelihood; line plots per segment, the
%       segment windows on one beat, and one beat rebuilt by each method.
%       Python twin:
%       python/examples/bss/example_dimension_reduction_sensitivity.py
%   2026: Renamed from test_dimension_reduction_sensitivity (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Sensitivity of the ECG segments (beat, QRS, T, P) to dimension reduction by PCA, ICA and PiCA
% Multilead ECG channels are highly redundant, and dimension reduction (keeping only the strongest
% components) is used for compression, denoising and source separation. The ECG segments do not
% carry the same energy: the QRS complex dominates the signal power, while the P and T waves are
% much weaker. A reduction that preserves the overall signal can therefore distort the P and T
% waves considerably.
%
% This example measures the sensitivity of each ECG segment (whole beat, QRS complex, T wave and P
% wave) to the removal of dimensions by three linear decompositions:
%
% * PCA (principal component analysis): the components of smallest variance are removed first;
% * ICA (JADE): the last components returned by `jade_r` are removed first;
% * PiCA (periodic component analysis, `pica`): the least periodic components
%   (with respect to the R-peaks) are removed first.
%
% The measure is the segment-wise SNR of the reconstruction, in dB (equivalently, the normalized
% mean square error is -SNR). The analysis is repeated on the 15 leads of a PTB record and on its 11
% main principal components (which removes the exact redundancy of the standard leads).
%
% What to look for: the QRS SNR stays high long after the P and T waves are lost. PCA is the best
% possible linear reduction of the whole data (it minimizes the total mean square error for a given
% number of kept dimensions: the Eckart-Young theorem), and on this record it also gives the best
% SNR on every segment. Among the source-separation methods, PiCA
% (Sameni, Jutten and Shamsollahi, "Multichannel electrocardiogram decomposition using periodic
% component analysis", IEEE Trans. Biomed. Eng. 55(8):1935-1940, 2008,
% doi:10.1109/TBME.2008.919714), which ranks the
% components by their periodicity with the heart beat, keeps the low-energy P and T waves with
% fewer components than ICA (JADE).

clear
close all
clc

%% Data and preprocessing
% A 15-lead PTB record (12 standard leads and 3 Frank leads), 1 kHz: the baseline wander is removed
% (lowpass at 1.5 Hz subtracted), the signal is lowpass filtered at 150 Hz, and the first 10 s are
% kept. The amplitudes are in mV. The R-peaks are detected on the 15 leads together by
% `peak_det_likelihood` (the consensus peaks); `peaks` is the impulse train of the R-peaks.
rec = load('ecg_0007.mat');
fs = rec.fs;
data = rec.data;
data = data - lp_filter_zero_phase(data, 1.5/fs);
data = lp_filter_zero_phase(data, 150/fs);
data = data(:, 1:10*fs);
N = size(data, 2);
[~, ~, r_peaks] = peak_det_likelihood(data, fs); % 1-based R-peak indexes
peaks = zeros(1, N);
peaks(r_peaks) = 1;
fprintf('%d R-peaks in %.0f s\n', numel(r_peaks), N/fs);

%% ECG segment windows
% Binary masks of the whole beat, the QRS complex, the T wave and the P wave, defined by fixed
% offsets (in samples) around each R-peak.
% ECG segments around the R-peaks (in samples; MATLAB 1-based bounds converted to 0-based)
QRSstart = -60; QRSstop = 65;
Tstart = 80; Tstop = 345;
Pstart = -220; Pstop = -90;
window = zeros(4, N); % the whole beat, QRS, T and P waves
for i = find(peaks)
    window(1, max(i+Pstart,1):min(i+Tstop,N)) = 1;
    window(2, max(i+QRSstart,1):min(i+QRSstop,N)) = 1;
    window(3, max(i+Tstart,1):min(i+Tstop,N)) = 1;
    window(4, max(i+Pstart,1):max(i+Pstop,1)) = 1;
end

%%
% What to look for: one beat of lead V2 with the four segment windows shaded (the whole-beat window
% spans the P onset to the T end). The fixed offsets fit this record's beat: the P, QRS and T waves
% each fall inside their window.
lead = 8; % V2
r0 = r_peaks(floor(numel(r_peaks)/2) + 1);
seg = r0 - 300 : r0 + 449;
tt = (seg - r0)/fs*1000; % ms from the R-peak
cols = [1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157];
wins = [QRSstart QRSstop; Tstart Tstop; Pstart Pstop];
wnames = {'QRS window', 'T window', 'P window'};
figure('Position', [50 50 1400 400]); hold on
for w = 1 : 3
    patch(wins(w, [1 2 2 1]), [-1 -1 2 2], cols(w, :), 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'DisplayName', wnames{w});
end
plot(tt, data(lead, seg), 'k', 'LineWidth', 1.5, 'DisplayName', 'V2');
xline(0, 'r--', 'DisplayName', 'R-peak');
ylim([min(data(lead, seg)) max(data(lead, seg))] + [-0.1 0.1]);
xlabel('time from the R-peak (ms)'); ylabel('V2 (mV)');
title('The ECG segment windows around one beat (whole beat: P onset to T end)');
legend('Location', 'eastoutside'); grid on; box on

%% Reduced data
% The 11 main principal components of the 15 leads (eigenvectors with a deterministic sign
% convention).
% the 11 main principal components of the 15 leads (redundant standard leads)
[V, ~] = eig(cov(data'));
[~, imax] = max(abs(V));
V = V .* sign(V(sub2ind(size(V), imax, 1:size(V, 2))));
data_reduced = V'*data;
data_reduced = data_reduced(end:-1:5, :);

%% Dimension reduction and segment SNR
% For each method, the components are estimated once; then $i = 1, \dots, L$ components are set to
% zero, the data are reconstructed with the mixing matrix, and the SNR of each segment is computed.
methods = {'PCA', 'ICA', 'PiCA'};
snr_full = zeros(size(data, 1), 4, 3);
snr_reduced = zeros(size(data_reduced, 1), 4, 3);
for m = 1 : 3
    snr_full(:, :, m) = dim_reduction_snr(data, peaks, window, methods{m});
    snr_reduced(:, :, m) = dim_reduction_snr(data_reduced, peaks, window, methods{m});
end

%% Results
% What to look for: one panel per segment, the SNR of the reconstruction (dB) versus the number of
% removed dimensions, one line per method. The SNR falls as dimensions are removed, and it is lower
% for the weak P and T waves than for the QRS complex. PCA is on top (it is MSE-optimal for the
% whole data), PiCA second and ICA last.
lbl = {'Total ECG', 'QRS', 'T wave', 'P wave'};
variants = {snr_full, snr_reduced};
names = {'the 15 leads', 'the 11 main principal components'};
mcol = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173];
for v = 1 : 2
    snr = variants{v};
    I = 1 : size(snr, 1) - 1; % removing all the dimensions leaves nothing: not shown
    figure('Position', [50 50 1400 400]);
    tl = tiledlayout(1, 4, 'TileSpacing', 'compact');
    for g = 1 : 4
        nexttile; hold on
        for m = 1 : 3
            plot(I, snr(I, g, m), 'o-', 'Color', mcol(m, :), 'MarkerFaceColor', mcol(m, :), 'MarkerSize', 4);
        end
        title(lbl{g}); xlabel('dimensions removed'); grid on; box on
        if g == 1, ylabel('segment SNR (dB)'); end
        if g == 4, legend(methods, 'Location', 'northeast'); end
    end
    linkaxes(findobj(gcf, 'Type', 'axes'), 'y');
    title(tl, sprintf('Segment SNR versus the number of removed dimensions, %s', names{v}));
end

%%
% The normalized mean square error in dB is minus the SNR, so the same curves read upside down give
% the error. PiCA ranks the components by periodicity rather than by energy, which keeps the
% beat-locked P and T waves better than ICA (whose ordering of the components is arbitrary), but
% not better than PCA here.

%% One beat after removing 8 of the 15 dimensions
% What to look for: lead V2 of one beat, original (black) and rebuilt from the 7 kept components of
% each method. PCA and PiCA lie on the original beat; the ICA reconstruction keeps the QRS complex
% but adds noise to the low-amplitude P wave, ST segment and T wave.
n_removed = 8;
figure('Position', [50 50 1400 440]); hold on
plot(tt, data(lead, seg), 'k', 'LineWidth', 2.5);
lg = {'original'};
for m = 1 : 3
    [s0, A, first] = decompose(data, peaks, methods{m});
    rec_m = reconstruct(s0, A, first, n_removed);
    plot(tt, rec_m(lead, seg), 'Color', mcol(m, :), 'LineWidth', 1.2);
    lg{end+1} = sprintf('%s, %d components kept', methods{m}, 15 - n_removed); %#ok<SAGROW>
end
xlabel('time from the R-peak (ms)'); ylabel('V2 (mV)');
title(sprintf('Lead V2 rebuilt after removing %d of the 15 dimensions', n_removed));
legend(lg, 'Location', 'eastoutside'); grid on; box on

%%
% The differences between the methods show on the low-amplitude parts of the beat, where the
% removed components weigh the most relative to the signal.

function [s0, A, first] = decompose(data, peaks, method)
% Components s0, mixing matrix A and whether the components to remove come first (PCA).
switch method
    case 'PCA'
        [V, ~] = eig(cov(data'));
        s0 = V'*data; A = V; first = true; % the smallest eigenvalues first
    case 'ICA'
        W = jade_r(data);
        s0 = W*data; A = pinv(W); first = false;
    case 'PiCA'
        [s0, ~, A] = pica(data, peaks);
        first = false; % the least periodic components last
end
end

function data2 = reconstruct(s0, A, first, i)
% The data rebuilt after removing i dimensions.
s = s0;
if first
    s(1:i, :) = 0;
else
    s(end-i+1:end, :) = 0;
end
data2 = A*s;
end

function snr = dim_reduction_snr(data, peaks, window, method)
% SNR (dB) of the four segments after removing i = 1, ..., L dimensions (rows: i).
L = size(data, 1);
snr = zeros(L, 4);
[s0, A, first] = decompose(data, peaks, method);
for i = 1 : L
    data2 = reconstruct(s0, A, first, i);
    for g = 1 : 4
        I = find(window(g, :));
        d = data(:, I); d = d(:);
        d2 = data2(:, I); d2 = d2(:);
        snr(i, g) = 20*log10(std(d)/std(d - d2));
    end
end
end
