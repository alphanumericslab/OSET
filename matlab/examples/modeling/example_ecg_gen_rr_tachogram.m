% example_ecg_gen_rr_tachogram - Synthetic RR tachogram with LF (Mayer-wave)
%   and HF (respiratory) heart rate variability, and an ECG that follows it.
%
% Revision History:
%   2026: First release. Python twin: python/examples/modeling/example_ecg_gen_rr_tachogram.py
%   2026: Renamed from test_ecg_gen_rr_tachogram (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Synthetic RR tachogram with LF (Mayer-wave) and HF (respiratory) heart rate variability, and an ECG that follows it
% Heart rate variability (HRV) has two main spectral components: a low-frequency (LF) peak near
% 0.1 Hz, related to the Mayer waves of the blood pressure, and a high-frequency (HF) peak at the
% breathing rate (about 0.25 Hz), the respiratory sinus arrhythmia. `ecg_gen_rr_tachogram` generates
% a series of RR intervals whose power spectrum is the sum of two Gaussian lobes at these frequencies
% (the RR model of McSharry et al., 2003, used by the ECGSYN generator): the square root of the
% spectrum is given random phases and inverted by an inverse DFT, and the series is scaled to the
% requested mean and standard deviation of the RR intervals. The tachogram is then turned into R-peak
% times, a cardiac phase (`phase_calculator`) and a synthetic ECG (`ecg_gen_from_phase`).
%
% What to look for: the RR intervals oscillate with the LF and HF rhythms; their periodogram coincides
% with the design spectrum (only the phases are random, the DFT amplitudes are those of the design),
% with peaks at 0.1 Hz and 0.25 Hz and an LF/HF power ratio of 0.5; the mean and
% standard deviation of the RR intervals are exactly the requested ones; the R-peaks of the synthetic
% ECG are spaced by the tachogram.

clear
close all
clc

%% Parameters
% The typical values of McSharry et al. (2003): mean heart rate 60 bpm with a standard deviation of
% 1 bpm, LF lobe at 0.1 Hz and HF lobe at 0.25 Hz, both 0.01 Hz wide, LF/HF power ratio 0.5. The
% tachogram is sampled at 2 Hz for 1024 samples (512 s); the bin spacing of the DFT, 2/1024 Hz, is
% well below the 0.01 Hz width of the lobes.
N = 1024;           % number of samples of the tachogram
fs_rr = 2.0;        % sampling frequency of the tachogram (Hz)
hr_mean = 60.0;     % mean heart rate (bpm)
hr_std = 1.0;       % standard deviation of the heart rate (bpm)
f_lf = 0.1; f_hf = 0.25;    % centre frequencies of the LF and HF lobes (Hz)
c_lf = 0.01; c_hf = 0.01;   % widths (standard deviations) of the LF and HF lobes (Hz)
lf_hf_ratio = 0.5;          % LF/HF power ratio

%% RR tachogram
% The random phases come from the OSET random number generator (MATLAB's `rand` stream), so the
% MATLAB and Python tachograms are identical. The requested RR mean is 60/hr_mean = 1 s and the RR
% standard deviation 60 hr_std / hr_mean^2 = 16.7 ms.
[rr, S, f] = ecg_gen_rr_tachogram(N, fs_rr, hr_mean, hr_std, f_lf, f_hf, c_lf, c_hf, lf_hf_ratio);
t_rr = (0 : N - 1) / fs_rr;
fprintf('RR mean = %.6f s (requested %.6f s), RR std = %.4f ms (requested %.4f ms)\n', ...
    mean(rr), 60 / hr_mean, 1000 * std(rr), 1000 * 60 * hr_std / hr_mean^2);

%% Periodogram and LF/HF ratio
% The one-sided periodogram of the tachogram (in s^2/Hz) is compared with the design spectrum `S`.
% The LF and HF powers are summed in the standard HRV bands, 0.04-0.15 Hz and 0.15-0.4 Hz.
P = abs(fft(rr - mean(rr))).^2 / (fs_rr * N);
P = P(1 : floor(N/2) + 1);
P(2 : ceil(N/2)) = 2 * P(2 : ceil(N/2));   % one-sided: double the bins between DC and Nyquist
lf_band = f >= 0.04 & f < 0.15;
hf_band = f >= 0.15 & f < 0.4;
lf_hf_measured = sum(P(lf_band)) / sum(P(hf_band));
fprintf('LF/HF power ratio = %.4f (design %g)\n', lf_hf_measured, lf_hf_ratio);

%% Synthetic ECG driven by the tachogram
% The R-peak times are obtained by walking along the tachogram: each beat lasts the RR interval read
% (linearly interpolated) at its own R-peak time. The R-peaks, placed on a 250 Hz grid, give the
% cardiac phase, and a sum of Gaussian kernels in the phase domain gives a single-lead ECG (in mV).
fs = 250.0;         % sampling frequency of the ECG (Hz)
t_beats = 0;
while true
    t_next = t_beats(end) + interp1(t_rr, rr, t_beats(end));
    if t_next > t_rr(end)
        break
    end
    t_beats(end + 1) = t_next; %#ok<SAGROW>
end
peak_indexes = round(t_beats * fs) + 1;
peaks = zeros(1, peak_indexes(end));
peaks(peak_indexes) = 1;
phase = phase_calculator(peaks);
params.alpha = [0.03, 0.08, -0.13, 0.85, 1.11, 0.75, 0.06, 0.1, 0.17, 0.39, 0.03];    % (mV)
params.b = [0.0906, 0.1057, 0.0453, 0.0378, 0.0332, 0.0302, 0.0378, 0.604, 0.302, 0.1812, 0.5];
params.theta = [-1.09, -0.83, -0.19, -0.07, 0, 0.06, 0.22, 1.2, 1.42, 1.68, 2.9];
ecg = ecg_gen_from_phase(params, phase);
rr_beats = diff(peak_indexes) / fs;
fprintf('%d beats; beat-to-beat RR = %.4f +- %.4f s\n', length(t_beats), mean(rr_beats), std(rr_beats));

%% Results
% The tachogram and its periodogram, against the design spectrum.
figure('Position', [100 100 900 600]);
subplot(2, 1, 1);
plot(t_rr, rr);
xlabel('time (s)'); ylabel('RR interval (s)'); title('Synthetic RR tachogram');
grid on
subplot(2, 1, 2);
plot(f, P);
hold on
plot(f, S, 'LineWidth', 2);
xlim([0 0.5]);
xlabel('frequency (Hz)'); ylabel('PSD (s^2/Hz)');
title(sprintf('LF/HF = %.3f (design %g)', lf_hf_measured, lf_hf_ratio));
legend('periodogram', 'design spectrum S', 'Location', 'eastoutside');
grid on

%%
% The synthetic ECG over the first 20 s, with its R-peaks, and a zoom on three beats. The phase
% wraps from +pi to -pi halfway between two R-peaks, during the baseline that follows the T wave;
% the phase distance to each kernel is wrapped (mod), so the wide kernel at 2.9 rad (the tail of
% the T wave) continues into the next beat and the ECG is continuous at the wrap.
t = (0 : length(ecg) - 1) / fs;
k = t < 20;
r = peak_indexes(peak_indexes <= nnz(k));
t_zoom = [t(peak_indexes(2)) - 0.4, t(peak_indexes(5)) - 0.4];   % three beats (s)
z = t >= t_zoom(1) & t < t_zoom(2);
rz = peak_indexes(t(peak_indexes) >= t_zoom(1) & t(peak_indexes) < t_zoom(2));
wraps = find(diff(phase) < 0);
wraps = wraps(t(wraps) >= t_zoom(1) & t(wraps) < t_zoom(2));
figure('Position', [100 100 1400 700]);
subplot(2, 1, 1);
patch([t_zoom(1) t_zoom(2) t_zoom(2) t_zoom(1)], [-0.3 -0.3 1.6 1.6], [0.9 0.9 0.9], 'EdgeColor', 'none');
hold on
plot(t(k), ecg(k));
plot(t(r), ecg(r), 'ro');
xlim([0 20]); ylim([-0.3 1.6]);
xlabel('time (s)'); ylabel('amplitude (mV)'); title('Synthetic ECG following the tachogram (first 20 s)');
legend('zoom below', 'synthetic ECG', 'R-peaks', 'Location', 'eastoutside');
grid on
subplot(2, 1, 2);
plot(t(z), ecg(z));
hold on
plot(t(rz), ecg(rz), 'ro');
for w = wraps
    xline(t(w), 'k:');
end
xlim(t_zoom); ylim([-0.3 1.6]);
xlabel('time (s)'); ylabel('amplitude (mV)'); title('Three beats: the ECG is continuous at the phase wraps');
legend('synthetic ECG', 'R-peaks', 'phase wrap (+pi to -pi)', 'Location', 'eastoutside');
grid on
