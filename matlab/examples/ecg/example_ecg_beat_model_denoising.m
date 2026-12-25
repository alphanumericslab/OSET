% example_ecg_beat_model_denoising - ECG denoising with beat models:
%   Gaussian processes in the time and phase domains, and wavelets.
%
% Revision History:
%   2026: First release. Python twin:
%       python/examples/ecg/example_ecg_beat_model_denoising.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% ECG denoising with beat models: Gaussian processes in the time and phase domains, and wavelets
% The ECG is quasi-periodic: its beats resemble each other. The Gaussian process (GP) denoisers use
% this: the beats, aligned on their R-peaks, give an average beat (the prior mean) and the
% beat-to-beat variance around it (the prior variance); the noise variance is estimated from the
% spread of the aligned beats (or given). Each sample is then estimated by the Gaussian
% posterior mean, a weighted mix of the noisy sample and the average beat:
%
% * `ecg_den_time_domain_gp`: the beats are aligned in time (samples after the R-peak);
% * `ecg_den_phase_domain_gp`: the beats are aligned in cardiac phase (the RR interval mapped to
%   [-pi, pi)), which follows the changes of the heart rate.
%
% `ecg_den_wavelet` is a model-free reference: wavelet shrinkage (wden) with several wavelets and
% decomposition levels, combined sample by sample by their median (a majority vote) and mean.
%
% What to look for: the GP denoisers improve the SNR by a few dB, and their noise variance estimate is
% close to the true one; with only ten beats the average beat is itself noisy, which limits their gain,
% and the gain of the time-domain GP grows with the number of beats averaged. The phase-domain GP
% places the T wave at a fixed fraction of the RR interval, which is not where it is when the RR interval
% changes: its gain saturates. The wavelet denoiser does not need the R-peaks and does best on this
% white noise. Try the median beat (BEAT_AVG_METHOD 'MEDIAN'), the noise variance estimate 'MIN' (the
% smallest STD, which underestimates the noise here) or a lower SNR.
%
% References: M. Dumitru, Q. Li, E. A. Perez Alday, A. Bahrami Rad, G. D. Clifford and R. Sameni, "A
% data-driven Gaussian process filter for electrocardiogram denoising," arXiv:2301.02607, 2023,
% doi:10.48550/arXiv.2301.02607 (the GP denoisers); R. Sameni, C. Jutten and M. B. Shamsollahi,
% "Multichannel electrocardiogram decomposition using periodic component analysis," IEEE Trans. Biomed.
% Eng., 55(8):1935-1940, 2008, doi:10.1109/TBME.2008.919714 (the cardiac phase); D. L. Donoho and I. M.
% Johnstone, "Adapting to unknown smoothness via wavelet shrinkage," J. Amer. Stat. Assoc.,
% 90(432):1200-1224, 1995, doi:10.1080/01621459.1995.10476626 (the SURE threshold of the wavelet denoiser).

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data: 10 s of lead II of a 15-lead ECG with white noise at 10 dB SNR
% Record ecg_0011 (PTB, 1000 Hz, mV), lead II: a regular rhythm, as the beat models assume. The
% baseline is removed by a zero-phase lowpass at 0.7 Hz (below the heart rate), and uniform white
% noise (rand after rng(0), the same numbers in MATLAB and Python) is scaled to an SNR of 10 dB.
% The R-peaks are detected on the noisy ECG by `peak_det_likelihood` (its default parameters).
rec = load('ecg_0011.mat');
fs = rec.fs;
duration = 10.0; % s: about ten beats, quick to run
s = rec.data(2, 1 : round(duration*fs));
s = s - lp_filter_zero_phase(s, 0.7/fs); % 0.7 Hz: below the heart rate
snr_in = 10.0; % dB
rng(0);
noise = rand(1, length(s)) - 0.5;
noise = noise * std(s)/std(noise) * 10^(-snr_in/20);
noise_var = var(noise, 1); % mV^2, the true noise variance
x = s + noise;
t = (0 : length(x) - 1)/fs;
peaks = peak_det_likelihood(x, fs);
snr = @(y) 10*log10(sum(s.^2)/sum((y(:)' - s).^2));
fprintf('%d R-peaks; input SNR %.2f dB; noise variance %.4g mV^2\n', sum(peaks), snr(x), noise_var);

%% Gaussian process denoisers
% The average beat is the mean of the aligned beats (BEAT_AVG_METHOD 'MEAN'). The noise variance
% is estimated from the standard deviations (STD) of the aligned beats over the samples (or phase
% bins) of the beat: NOISE_VAR_EST_METHOD 'PERCENTILE' with p = 50 takes their median, a robust
% estimate because the beat-to-beat variability is small over most of the beat and only adds to
% the noise near the QRS complex. The third output is the estimated noise variance (mV^2).
%
% The figure shows the intermediate step, the prior: the second output of each denoiser is the
% average beat placed at every beat (stretched to the RR interval in the phase domain). The
% posterior estimate (the output) lies between this prior and the noisy samples. The prior is
% itself slightly noisy: an average of about ten beats reduces the noise by sqrt(10) only. What to
% look for: the two priors agree on the QRS complex, but the phase-domain T wave (dashed) ends later
% than the time-domain one: averaging in phase places the T wave at a fixed fraction of the RR interval,
% while its true position follows the QRS complex more closely than the RR interval.
gp_params = struct('BEAT_AVG_METHOD', 'MEAN', 'NOISE_VAR_EST_METHOD', 'PERCENTILE', 'p', 50); % p in percent: the median STD
[y_time, prior_time, nvar_time] = ecg_den_time_domain_gp(x, peaks, gp_params);
[y_phase, prior_phase, nvar_phase] = ecg_den_phase_domain_gp(x, peaks, gp_params);
fprintf('ecg_den_time_domain_gp : output SNR %6.2f dB, estimated noise variance %.4g mV^2\n', snr(y_time), nvar_time(1));
fprintf('ecg_den_phase_domain_gp: output SNR %6.2f dB, estimated noise variance %.4g mV^2\n', snr(y_phase), nvar_phase(1));
zoom = [1.5 3.5]; % s: two beats
figure('Position', [50 50 1400 400]);
colororder(gcf, line_colors);
plot(t, x, 'Color', [0.75 0.75 0.75], 'LineWidth', 0.6); hold on;
plot(t, prior_time(:)', 'b', 'LineWidth', 1.2);
plot(t, prior_phase(:)', 'g--', 'LineWidth', 1.2);
xlim(zoom); grid on; xlabel('time (s)'); ylabel('mV');
title('The GP prior: the average beat repeated at every R-peak (the phase-domain T wave is late)');
legend('noisy ECG', 'prior mean, time domain (average beat at every beat)', 'prior mean, phase domain', ...
    'Location', 'eastoutside', 'FontSize', 8);

%% Wavelet denoiser
% The default configurations of `ecg_den_wavelet`: soft thresholding with Stein's unbiased risk
% rule ('rigrsure'), the noise level estimated at the first level ('sln'), decomposition levels 5,
% 7 and 9, and nine wavelets (27 configurations). The outputs are their sample-wise median and mean.
%
% The figure compares the three denoised ECGs with the original recording on the same two beats:
% the residual noise of the GP outputs is visible between the waves, where the prior variance (the
% beat-to-beat variability plus the noise) lets the noisy samples through; the wavelet output
% follows the original closely. The second figure shows what each output gets wrong: its error
% (output minus original recording) on the same axes for the three denoisers.
[y_wmed, y_wmean] = ecg_den_wavelet(x);
fprintf('ecg_den_wavelet (median): output SNR %6.2f dB\n', snr(y_wmed));
fprintf('ecg_den_wavelet (mean)  : output SNR %6.2f dB\n', snr(y_wmean));

names = {'time-domain GP', 'phase-domain GP', 'wavelet (median)'};
outs = {y_time, y_phase, y_wmed};
figure('Position', [50 50 1400 800]);
colororder(gcf, line_colors);
for k = 1 : numel(names)
    subplot(numel(names), 1, k);
    plot(t, x, 'Color', [0.75 0.75 0.75], 'LineWidth', 0.6); hold on;
    plot(t, s, 'k', 'LineWidth', 1);
    plot(t, outs{k}(:)', 'r', 'LineWidth', 1);
    title(sprintf('%s: output SNR %.1f dB', names{k}, snr(outs{k})));
    xlim(zoom); grid on; ylabel('mV');
    legend(sprintf('noisy (%.1f dB)', snr(x)), 'original recording', sprintf('%s (%.1f dB)', names{k}, snr(outs{k})), ...
        'Location', 'eastoutside', 'FontSize', 8);
end
xlabel('time (s)');

figure('Position', [50 50 1400 700]);
colororder(gcf, line_colors);
for k = 1 : numel(names)
    subplot(numel(names), 1, k);
    plot(t, x - s, 'Color', [0.75 0.75 0.75], 'LineWidth', 0.6); hold on;
    plot(t, outs{k}(:)' - s, 'r', 'LineWidth', 0.8);
    title(sprintf('%s: error (output - original recording), RMS %.0f uV', names{k}, 1000*sqrt(mean((outs{k}(:)' - s).^2))));
    xlim(zoom); ylim([-0.25 0.25]); grid on; ylabel('error (mV)'); % mV
    legend('input noise', sprintf('%s error', names{k}), 'Location', 'eastoutside', 'FontSize', 8);
end
xlabel('time (s)');

%%
% The GP errors are largest on the QRS complexes and, for the phase-domain GP, on the T waves (the
% misplaced T wave of its prior); the wavelet error is smallest between the waves and on the T waves,
% and peaks only at the sharpest turns of the QRS complexes.

%% More beats in the average
% The prior of a GP denoiser is an average of the beats: the more beats, the less noise in it. The two
% GP denoisers are run on the first 5 to 60 s of lead II (a new noise draw, rand after rng(0), over
% the 60 s, scaled to 10 dB on each excerpt; the R-peaks detected again on each noisy excerpt). What to
% look for: the output SNR of the time-domain GP keeps growing with the number of beats, while that of
% the phase-domain GP levels off: its error on the misplaced T waves does not average out.
durations = [5.0 10.0 20.0 30.0 45.0 60.0]; % s: excerpts of increasing length
s_all = rec.data(2, 1 : round(durations(end)*fs));
s_all = s_all - lp_filter_zero_phase(s_all, 0.7/fs);
rng(0);
noise_all = rand(1, length(s_all)) - 0.5;
n_beats = zeros(size(durations)); snr_time = n_beats; snr_phase = n_beats;
for k = 1 : numel(durations)
    n = round(durations(k)*fs);
    s_k = s_all(1 : n);
    x_k = s_k + noise_all(1 : n) * std(s_k)/std(noise_all(1 : n)) * 10^(-snr_in/20);
    pk = peak_det_likelihood(x_k, fs);
    n_beats(k) = sum(pk);
    y = ecg_den_time_domain_gp(x_k, pk, gp_params);
    snr_time(k) = 10*log10(sum(s_k.^2)/sum((y(:)' - s_k).^2));
    y = ecg_den_phase_domain_gp(x_k, pk, gp_params);
    snr_phase(k) = 10*log10(sum(s_k.^2)/sum((y(:)' - s_k).^2));
    fprintf('%3d beats: output SNR time-domain GP %5.2f dB, phase-domain GP %5.2f dB\n', n_beats(k), snr_time(k), snr_phase(k));
end
figure('Position', [50 50 800 450]);
colororder(gcf, line_colors);
plot(n_beats, snr_time, 'bo-'); hold on;
plot(n_beats, snr_phase, 'gs--');
yline(snr_in, ':', 'Color', [0.5 0.5 0.5]);
grid on; xlabel('number of beats in the excerpt'); ylabel('output SNR (dB)');
title('The time-domain GP gains with more beats; the phase-domain GP levels off');
legend('ecg_den_time_domain_gp', 'ecg_den_phase_domain_gp', 'input SNR', 'Location', 'southeast', 'Interpreter', 'none');
