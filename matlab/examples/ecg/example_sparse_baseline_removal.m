% example_sparse_baseline_removal - Baseline wander removal under a sparsity
%   assumption: the wander as a few low-frequency sinusoids.
%
% Revision History:
%   2006: First release (testSparseBaselineRemoval)
%   2026: Renamed (snake_case); rewritten as a narrated example with a synthetic test against a
%       two-stage median filter and a lowpass baseline. Python twin:
%       python/examples/ecg/example_sparse_baseline_removal.py
%   2026: Renamed from test_sparse_baseline_removal (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2006-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Baseline wander removal under a sparsity assumption
% **The problem.** Baseline wander (respiration, electrode motion, skin impedance changes) adds a slow
% drift, mostly below 0.5 Hz, to the ECG. Removing it with a filter that also attenuates the ECG's
% own slow content shifts the ST segment, a key diagnostic level, and distorts the T wave.
%
% **The assumption and the method** (a 2006 OSET experiment by Reza Sameni, unpublished; its original
% header reads "baseline wander removal based on sparsity assumption of the BW in the frequency
% domain"). Over a record of $N$ samples, the wander is modeled as a sum of a few complex sinusoids
% $\sum_k A_k e^{j\omega_k n}$ at the DFT frequencies $k f_s/N$, $k = 1, \dots, \lceil f_{max} N/f_s
% \rceil$, and their negative-frequency twins (so that the baseline is real). The amplitudes $A_k$ are
% the least-squares fit of the differences between all pairs of samples,
% $\sum_{m,n} |(x(m) - x(n)) - \sum_k A_k (e^{j\omega_k m} - e^{j\omega_k n})|^2$, so a constant
% offset cancels out of the fit; the normal equations are solved in closed form. With frequencies on
% the DFT grid, the estimate equals keeping the same DFT bins of the signal (checked below): an ideal
% (brick-wall) lowpass of the record, which removes everything below $f_{max}$ and nothing above.
%
% **The parameter.** $f_{max}$ = 0.5 Hz: above the respiratory rates (about 0.1 to 0.4 Hz) that cause
% most of the wander and below the heart rate (above 0.5 Hz, i.e. 30 beats per minute), so that the
% ECG's spectral lines are left untouched. The record length $T = N/f_s$ sets the frequency spacing,
% $1/T$ (0.1 Hz for 10 s).
%
% **What to look for.** (1) On an abdominal recording, the estimated baseline follows the drift and
% the corrected ECG is flat. (2) On a synthetic ECG with a known ST elevation and a synthetic wander,
% the sparse estimate keeps the ST level within a few µV on average, where a two-stage median filter
% and a lowpass baseline of the same 0.5 Hz cut-off shift it by tens of µV; the price is an edge error in
% the first and last second, where wander that is not periodic over the record leaks.

clear; close all; clc;

%% The sparse baseline estimator
% The pair sums of the normal equations, in closed form over all $N^2$ pairs $(m, n)$, with the
% cosines $C$ and sines $S$ of the frequencies; with $A = \alpha + j\beta$ they read
% $E\alpha + F\beta = a$ and $E\beta - F\alpha = -b$, solved with pseudo-inverses. The baseline is
% the real part of $\sum_k A_k e^{j\omega_k n}$ (its imaginary part is at round-off level). The
% estimator is the local function sparse_baseline at the end of this script.

%% Part 1: an abdominal recording
% Channel 4 of the DaISy recording, an abdominal lead (channels 1-5 are abdominal, per the record's
% description): 10 s at 250 Hz; the record does not state the amplitude units. The legacy script
% used the same channel with $f_s$ = 500 Hz; the record's $f_s$ is used here.
rec = load('fetal_ecg_0001.mat');
data = rec.data(4, :);
fs = rec.fs;
N = length(data);
t = (0 : N - 1) / fs;
fmax = 0.5; % Hz: above the respiratory rates, below the heart rate (see the introduction)
[baseline, A, K] = sparse_baseline(data, fs, fmax);
alpha = real(A);
beta = imag(A);

% The same DFT bins of the signal, kept and transformed back
DATA = fft(data);
B = zeros(1, N);
idx = [K, N - K] + 1;
B(idx) = DATA(idx);
baseline_dft = real(ifft(B));
fprintf('%d frequencies, %.1f to %.1f Hz; relative difference to the DFT-bin baseline: %.0e\n', ...
    length(K), K(1) * fs / N, K(end) * fs / N, norm(baseline - baseline_dft) / norm(baseline_dft));

%% The estimated baseline and the corrected ECG
% **Figure: the estimated baseline and the corrected ECG.** Top: the recording and the sparse
% baseline (five sinusoids, 0.1 to 0.5 Hz), which follows the slow drift and ignores the beats.
% Bottom: the corrected ECG, whose isoelectric segments are now level. The baseline has no DC
% term, so the corrected ECG keeps the mean of the recording.
figure('Position', [100 100 1400 650]);
ax1 = subplot(2, 1, 1);
plot(t, data, 'Color', 0.4 * [1 1 1], 'LineWidth', 0.8); hold on;
plot(t, baseline, 'r', 'LineWidth', 2);
title('Recording and estimated baseline');
legend('abdominal channel 4', sprintf('sparse baseline (up to %g Hz)', fmax), 'Location', 'southeast');
ax2 = subplot(2, 1, 2);
plot(t, data - baseline, 'k', 'LineWidth', 0.8);
title('Corrected ECG (recording minus baseline)');
legend('corrected', 'Location', 'southeast');
xlabel('time (s)');
for ax = [ax1, ax2]
    ylabel(ax, 'amplitude (units not documented)'); grid(ax, 'on');
end
linkaxes([ax1, ax2]);

%% Zoom on the strongest drift
% **Figure: zoom on the strongest drift (2.5 to 5 s).** The baseline passes through the
% isoelectric segments between the maternal beats, and the correction removes the drift without
% changing the shape of the beats (the fetal beats are the small deflections between them).
z = t >= 2.5 & t <= 5;
figure('Position', [100 100 1400 450]);
plot(t(z), data(z), 'Color', 0.4 * [1 1 1]); hold on;
plot(t(z), baseline(z), 'r', 'LineWidth', 2);
plot(t(z), data(z) - baseline(z), 'k');
xlabel('time (s)'); ylabel('amplitude (units not documented)');
title('Recording, baseline and corrected ECG, 2.5 to 5 s');
legend('recording', 'sparse baseline', 'corrected', 'Location', 'southeast'); grid on;

%% Part 2: a synthetic test with a known answer
% A synthetic ECG (`ecg_gen_from_phase`, one Gaussian kernel per wave, at 69 beats per minute and
% 500 Hz, in mV) with an ST elevation of about 0.1 mV, plus a synthetic wander of three sinusoids at
% 0.11, 0.21 and 0.31 Hz (amplitudes 0.7, 0.2 and 0.3 mV; the wander of the legacy script). These
% frequencies are off the 0.1 Hz grid of the 10 s record, so the test does not favor the sparse model.
% Three baselines with the same 0.5 Hz scale are compared:
%
% - the sparse estimate;
% - a two-stage median filter of 200 and 600 ms (de Chazal et al., 2004: the first removes the QRS
%   complexes and P waves, the second the T waves);
% - a zero-phase lowpass filter at 0.5 Hz (`lp_filter_zero_phase`).
%
% The ST level of a beat is the mean from 80 to 120 ms after the R-peak minus the mean of the PR
% segment, 80 to 60 ms before it (the isoelectric reference).
fs2 = 500; % Hz
f_hr = 1.15; % heart rate (Hz), 69 beats per minute
t2 = (0 : 10 * fs2 - 1) / fs2;
phase = mod(2 * pi * f_hr * (t2 - 0.3) + pi, 2 * pi) - pi; % 0 at the R-peaks, the first at 0.3 s
gmm.alpha = [0.15, -0.1, 1.2, -0.25, 0.1, 0.35]; % P, Q, R, S, ST elevation, T (mV)
gmm.b = [0.15, 0.07, 0.07, 0.07, 0.3, 0.35]; % widths (rad)
gmm.theta = [-1.2, -0.25, 0, 0.25, 0.7, 1.6]; % centers (rad; 1 rad = 138 ms at 69 beats per minute)
ecg = ecg_gen_from_phase(gmm, phase);
wander = 0.7 * sin(2 * pi * 0.11 * t2) + 0.3 * cos(2 * pi * 0.31 * t2 + pi / 3) + 0.2 * cos(2 * pi * 0.21 * t2);
y = ecg + wander;
rpk = find(phase(1 : end - 1) < 0 & phase(2 : end) >= 0) + 1; % R-peak samples
names = {'sparse (0.5 Hz)', 'two-stage median (200, 600 ms)', 'lowpass baseline (0.5 Hz)'};
corrected = {y - sparse_baseline(y, fs2, fmax), ...
    y - baseline_sliding_window_twice(y, round(0.2 * fs2), round(0.6 * fs2), 'md'), ...
    y - lp_filter_zero_phase(y, fmax / fs2)};
beats = rpk(rpk - 1 > 0.1 * fs2 & rpk - 1 < length(y) - 0.15 * fs2); % beats with both windows inside the record
inner = t2 >= 1 & t2 <= t2(end) - 1; % the record without its first and last second
st_true = st_level(ecg, beats, fs2);
fprintf('True ST level: %.0f µV\n', 1000 * mean(st_true));
for k = 1 : 3
    c = corrected{k};
    e = (c - mean(c)) - (ecg - mean(ecg)); % error of the corrected ECG (offsets removed)
    d = 1000 * (st_level(c, beats, fs2) - st_true);
    fprintf('%-31s: RMS error %5.1f µV (without the first and last second %5.1f µV); ST level error %6.1f µV (largest %5.1f µV)\n', ...
        names{k}, 1000 * sqrt(mean(e.^2)), 1000 * sqrt(mean(e(inner).^2)), mean(d), max(abs(d)));
end

%% The error of each corrected ECG
% **Figure: the synthetic ECG with and without wander, and the error of each corrected ECG.** The
% sparse estimate (blue) is the most accurate away from the record ends; the median filter (orange)
% leaves a beat-locked error and the lowpass baseline (green) a slow error that follows the ECG's
% own low-frequency content. At the two ends, the sparse error grows: the off-grid wander is not
% periodic over the record.
figure('Position', [100 100 1400 700]);
colororder([0.12 0.47 0.71; 1 0.5 0.05; 0.17 0.63 0.17]); % the colours named in the captions
ax1 = subplot(2, 1, 1);
plot(t2, y, 'Color', 0.5 * [1 1 1]); hold on;
plot(t2, ecg, 'k');
ylabel('amplitude (mV)'); title('Synthetic ECG and synthetic baseline wander');
legend('ECG + wander', 'synthetic ECG (truth)', 'Location', 'southeast'); grid on;
ax2 = subplot(2, 1, 2); hold on;
for k = 1 : 3
    c = corrected{k};
    plot(t2, 1000 * ((c - mean(c)) - (ecg - mean(ecg))));
end
ylabel('error (µV)'); xlabel('time (s)'); title('Error of the corrected ECG (offsets removed)');
legend(names, 'Location', 'southeast'); grid on; box on;
linkaxes([ax1, ax2], 'x');

%% One beat after the three corrections
% **Figure: one beat after the three corrections (left) and the ST level error of every beat
% (right).** On the beat, the sparse correction (blue) overlays the truth, while the median filter
% and the lowpass baseline lower the ST segment and reshape the T wave. Over all the beats, the
% median filter and the lowpass baseline read a systematic ST depression of tens of µV (up to
% about 150 µV for the median filter: 0.1 mV is a common clinical threshold of ST deviation); the
% sparse error is a few µV except on the beats at the record ends.
r = beats(floor(length(beats) / 2) + 1);
w = -floor(0.25 * fs2) : floor(0.5 * fs2);
pr = r - floor(0.08 * fs2) : r - floor(0.06 * fs2);
figure('Position', [100 100 1400 500]);
colororder([0.12 0.47 0.71; 1 0.5 0.05; 0.17 0.63 0.17]); % the colours named in the captions
subplot(1, 2, 1); hold on;
patch([80 120 120 80], [-0.4 -0.4 0.6 0.6], 0.9 * [1 1 1], 'EdgeColor', 'none');
plot(1000 * w / fs2, ecg(r + w) - mean(ecg(pr)), 'k', 'LineWidth', 3);
for k = 1 : 3
    c = corrected{k};
    plot(1000 * w / fs2, c(r + w) - mean(c(pr)));
end
ylim([-0.4 0.6]);
xlabel('time from the R-peak (ms)'); ylabel('amplitude, PR segment at 0 (mV)');
title('A beat after baseline removal (R-peak cut off by the axis)');
legend([{'ST window', 'truth'}, names], 'Location', 'southeast'); grid on; box on;
subplot(1, 2, 2); hold on;
for k = 1 : 3
    plot(t2(beats), 1000 * (st_level(corrected{k}, beats, fs2) - st_true), 'o-');
end
yline(0, 'k', 'HandleVisibility', 'off');
xlabel('time of the R-peak (s)'); ylabel('ST level error (µV)'); title('ST level error of every beat');
legend(names, 'Location', 'southeast'); grid on; box on;

%% Things to try
% Another $f_{max}$ (0.3 or 0.7 Hz), a longer record (finer frequency grid), wander frequencies on
% the 0.1 Hz grid (the edge error then vanishes), or a thoracic channel (6 to 8) of the recording.

function [baseline, A, K] = sparse_baseline(x, fs, fmax)
% Baseline (real) and complex amplitudes A of the DFT-grid sinusoids up to fmax (Hz).
x = x(:)';
N = length(x);
K = 1 : ceil(N * fmax / fs);
w = 2 * pi * [K, N - K]' / N;
m = 0 : N - 1;
C = cos(w * m);
S = sin(w * m);
sC = sum(C, 2);
sS = sum(S, 2);
E = 2*N*(C*C') - 2*(sC*sC') + 2*N*(S*S') - 2*(sS*sS');
F = 2*N*(S*C') - 2*(sS*sC') - 2*N*(C*S') + 2*(sC*sS');
a = 2*N*C*x' - 2*sC*sum(x);
b = 2*N*S*x' - 2*sS*sum(x);
pE = pinv(E);
pF = pinv(F);
G = pinv(pE*F + pF*E);
A = G*(pF*a + pE*b) + 1i * (G*(pE*a - pF*b));
baseline = real(sum(A .* exp(1i * w * m), 1));
end

function lvl = st_level(x, rpk, fs)
% ST level of every beat: mean 80-120 ms after the R-peak minus the mean 80-60 ms before it.
lvl = zeros(1, length(rpk));
for i = 1 : length(rpk)
    r = rpk(i);
    lvl(i) = mean(x(r + floor(0.08 * fs) : r + floor(0.12 * fs))) - mean(x(r - floor(0.08 * fs) : r - floor(0.06 * fs)));
end
end
