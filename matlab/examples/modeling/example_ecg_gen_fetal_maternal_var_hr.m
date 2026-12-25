% example_ecg_gen_fetal_maternal_var_hr - Synthetic maternal-fetal ECG mixtures
%   with beat-wise (time-varying) maternal and fetal heart rates, and the
%   heart rates measured on the mixtures.
%
% Revision History:
%   2023: First release (test_ecg_gen_fetal_maternal_var_hr)
%   2026: Renamed (snake_case). Python twin:
%       python/examples/modeling/example_ecg_gen_fetal_maternal_var_hr.py
%   2026: Sampling rate 500 Hz (was 1000 Hz), which halves the stored
%       reference of the example
%   2026: Renamed from test_ecg_gen_fetal_maternal_var_hr (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2023
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Synthetic maternal-fetal ECG mixtures with beat-wise (time-varying) maternal and fetal heart rates
% Synthetic maternal-fetal mixtures with time-varying heart rates: the maternal and fetal VCGs are
% generated beat by beat with given heart rates (`vcg_gen_var_hr`), from the dipole model parameters
% of `datasets/ecg-parameters-dataset`, and projected onto 32 channels by random matrices whose
% column spaces are separated by at least 40 degrees (`random_mat_max_col_space_ang`). The fetal
% ECG is weak relative to the maternal ECG (SIR = -15 dB) and to the noise (SNR = -10 dB), as in
% real abdominal recordings. The sampling rate is 500 Hz, which is enough for this synthetic mixture: a
% fetal QRS complex of about 40-50 ms spans 20-25 samples.
%
% What to look for: the heart rates measured on the generated maternal and fetal components (with
% `peak_det_likelihood`) follow the specified beat-wise heart rate profiles, with their small random
% variations; the short windows show the separate maternal, fetal and noise parts of a channel, and
% the fetal beats hidden under the maternal ones.

clear
close all
clc

%% Parameters
fs = 500; % sampling rate (Hz); a fetal QRS of about 40-50 ms spans 20-25 samples
dim = 32; % number of channels
SIR = -15; % fetal signal power to maternal interference power ratio in dB
SNR = -10; % fetal signal power to noise power ratio in dB
beta = 2; % noise color

%% Beat-wise heart rates
% The maternal heart rate rises from 84 to 120 bpm and falls to 72 bpm; the fetal heart rate rises
% from 120 to 140 bpm and falls to 100 bpm; 1 bpm of random variation is added to each beat.
BPM_m = [84*ones(1,50), 84:120, 120*ones(1,20) 120:-1:72, 72*ones(1,20)]; % maternal heart rate of each beat
BPM_m = BPM_m + 1*randn(size(BPM_m));
BPM_f = [120*ones(1,50), 120:140, 140:-1:100, 100*ones(1,100)]; % fetal heart rate of each beat
BPM_f = BPM_f + 1*randn(size(BPM_f));

%% Maternal and fetal VCGs
% the x, y and z dipole models of datasets/ecg-parameters-dataset/synthetic-params
params_m = load('params_02000.mat'); % maternal VCG
params_f = load('params_02001.mat'); % fetal VCG
axes_ = {'x', 'y', 'z'};
for k = 1 : 3
    am.(axes_{k}) = params_m.params{k}.a; bm.(axes_{k}) = params_m.params{k}.b; tm.(axes_{k}) = params_m.params{k}.theta;
    af.(axes_{k}) = params_f.params{k}.a; bf.(axes_{k}) = params_f.params{k}.b; tf.(axes_{k}) = params_f.params{k}.theta;
end
DIP_m = vcg_gen_var_hr(BPM_m, fs, am, bm, tm, pi/3.1, 'MATRIX');
DIP_f = vcg_gen_var_hr(BPM_f, fs, af, bf, tf, pi/3.1, 'MATRIX');

%% Noise and mixtures
% Colored noise with a random power in each channel; the maternal and fetal components are scaled to
% the SIR and SNR.
N = min(size(DIP_m.x, 2), size(DIP_f.x, 2));

ns = zeros(dim, N);
for i = 1 : dim
    ns(i,:) = biosignal_noise_gen(1, 1, 0, N, fs, beta, mod(i, 2)); % colored noise of 2 independent dimensions
end
noise = diag(rand(dim, 1))*ns; % random noise power in each channel
[A, B] = random_mat_max_col_space_ang(40, dim, 3, 1); % minimum subspace angles of 40 degrees
xm = A*[DIP_m.x ; DIP_m.y ; DIP_m.z];
xf = B*[DIP_f.x ; DIP_f.y ; DIP_f.z];
xm = xm(:, 1:N);
xf = xf(:, 1:N);
xfpower = sum(xf(:).^2);
g_m = sqrt(xfpower/sum(xm(:).^2)/10^(SIR/10)); % maternal gain (SIR)
g_n = sqrt(xfpower/sum(noise(:).^2)/10^(SNR/10)); % noise gain (SNR)
x = g_m*xm + xf + g_n*noise;

%% Measured heart rates
% The R-peaks are detected on the first channel of the noise-free maternal and fetal components with
% `peak_det_likelihood_long_recs` (`peak_det_likelihood` in 10-s segments padded with 1 s of the
% neighbouring samples). The heart rate measured from each RR interval is compared with the
% specified beat-wise heart rate, which checks the generator. Beat k of `vcg_gen_var_hr` lasts
% round(60 fs / HR[k]) samples (the first beat only its fraction (pi - theta0) / (2 pi), since it
% starts at the phase theta0), which gives the specified heart rate at every sample.
[~, ~, Im] = peak_det_likelihood_long_recs(xm(1,:), fs, 10, 1); % consensus R-peaks (samples)
[~, ~, If] = peak_det_likelihood_long_recs(xf(1,:), fs, 10, 1);
Im = Im(:)'; If = If(:)';
mat_hr = fs*60./diff(Im); % bpm, one value per RR interval
fet_hr = fs*60./diff(If);
hr_spec_m = specified_hr(BPM_m, pi/3.1, fs, N);
hr_spec_f = specified_hr(BPM_f, pi/3.1, fs, N);
t = (0:N-1)/fs;
t_rr_m = (Im(1:end-1) + Im(2:end))/2/fs - 1/fs; % RR interval centres (s; sample 1 is t = 0)
t_rr_f = (If(1:end-1) + If(2:end))/2/fs - 1/fs;
err_m = mat_hr - hr_spec_m(round(t_rr_m*fs) + 1);
err_f = fet_hr - hr_spec_f(round(t_rr_f*fs) + 1);
fprintf('maternal: %d R-peaks for %d specified beats; measured - specified HR = %+.2f bpm (median), %.2f bpm (max)\n', ...
    length(Im), length(BPM_m), median(err_m), max(abs(err_m)));
fprintf('fetal: %d R-peaks for %d specified beats; measured - specified HR = %+.2f bpm (median), %.2f bpm (max)\n', ...
    length(If), length(BPM_f), median(err_f), max(abs(err_f)));

%% Results
% **The variable heart rates.** The specified heart rates (lines) and those measured from the RR
% intervals of the generated maternal and fetal components (dots, plotted at the centre of each RR
% interval), in bpm against time: the generated beats follow the profiles, including their 1-bpm
% beat-to-beat variations.
figure('Position', [50 50 1400 600]);
specs = {hr_spec_m, hr_spec_f}; tms = {t_rr_m, t_rr_f}; hrs = {mat_hr, fet_hr};
cols = {'b', 'r'}; names = {'maternal', 'fetal'};
for k = 1 : 2
    ax(k) = subplot(2, 1, k);
    plot(t, specs{k}, 'k', 'linewidth', 1);
    hold on
    plot(tms{k}, hrs{k}, [cols{k} '.'], 'markersize', 8);
    ylabel('heart rate (bpm)');
    title([names{k} ' heart rate']);
    legend('specified', 'measured (peak\_det\_likelihood)', 'Location', 'northeastoutside');
    grid on
end
linkaxes(ax, 'x');
xlabel('time (s)');

% **The components of one channel (4 s).** Channel 1 of the mixture and its three parts, each in
% its own panel with the same y-scale (arbitrary units of the dipole model): the maternal ECG
% (scaled to SIR = -15 dB over all channels), the fetal ECG and the colored noise (SNR = -10 dB over
% all channels, with a random gain per channel, which is small on channel 1). The fetal ECG is much
% weaker than the maternal ECG, as in real abdominal recordings; the R-peaks are marked (maternal:
% blue circles, fetal: red triangles).
win = t >= 40 & t < 44; % 4 s while the maternal heart rate rises
parts = {x(1,:), g_m*xm(1,:), xf(1,:), g_n*noise(1,:)};
pnames = {'mixture (channel 1)', 'maternal ECG', 'fetal ECG', 'noise'};
pcols = {'k', 'b', 'r', [.5 .5 .5]};
show_m = [true, true, false, false]; show_f = [true, false, true, false];
figure('Position', [50 50 1400 900]);
for k = 1 : 4
    ax4(k) = subplot(4, 1, k);
    plot(t(win), parts{k}(win), 'color', pcols{k}, 'linewidth', 1);
    hold on
    mark_peaks(t, parts{k}, win, Im, If, show_m(k), show_f(k));
    ylabel('amplitude (a.u.)');
    title(pnames{k});
    grid on
end
linkaxes(ax4, 'xy');
xlabel('time (s)');

% **Zoom on coinciding beats (2.4 s).** Around a maternal R-peak that coincides (within 20 ms) with
% a fetal R-peak: the noise-free sum of the maternal and fetal ECGs (top) and the fetal ECG alone
% (bottom, on its own scale): the fetal QRS overlaps the maternal one and is hidden in the sum.
near = Im(t(Im) > 5 & arrayfun(@(i) min(abs(If - i)), Im) < 0.02*fs);
if isempty(near)
    c0 = Im(round(length(Im)/2));
else
    c0 = near(1);
end
zoom_ = t >= t(c0) - 1.2 & t < t(c0) + 1.2;
clean = g_m*xm(1,:) + xf(1,:);
figure('Position', [50 50 1400 600]);
az(1) = subplot(2, 1, 1);
plot(t(zoom_), clean(zoom_), 'k', 'linewidth', 1);
hold on
mark_peaks(t, clean, zoom_, Im, If, true, true);
title('maternal + fetal ECG (no noise), channel 1: maternal R-peaks (o), fetal R-peaks (v)');
ylabel('amplitude (a.u.)'); grid on
az(2) = subplot(2, 1, 2);
plot(t(zoom_), xf(1, zoom_), 'r', 'linewidth', 1);
hold on
mark_peaks(t, xf(1,:), zoom_, Im, If, false, true);
title('fetal ECG alone, channel 1');
ylabel('amplitude (a.u.)'); grid on
linkaxes(az, 'x');
xlabel('time (s)');

% **Four of the 32 mixtures (4 s).** The same window on channels 1 to 4, one panel each with the
% same y-scale: the random mixing matrices give each channel its own maternal and fetal
% morphologies.
figure('Position', [50 50 1400 900]);
for k = 1 : 4
    ac(k) = subplot(4, 1, k);
    plot(t(win), x(k, win), 'k', 'linewidth', 1);
    ylabel(sprintf('ch %d (a.u.)', k));
    grid on
    if k == 1
        title('mixtures (maternal + fetal + noise)');
    end
end
linkaxes(ac, 'xy');
xlabel('time (s)');

function hr = specified_hr(bpm, theta0, fs, N)
% the specified heart rate (bpm) at each of the N samples
durations = round(60*fs./bpm);
durations(1) = round(durations(1)*(pi - theta0)/(2*pi));
hr = repelem(bpm, durations);
hr = hr(1:N);
end

function mark_peaks(t, sig, sel, Im, If, show_m, show_f)
% the maternal (o) and fetal (v) R-peaks of the window sel on the trace sig
if show_m
    k = Im(sel(Im));
    plot(t(k), sig(k), 'bo', 'markersize', 7);
end
if show_f
    k = If(sel(If));
    plot(t(k), sig(k), 'rv', 'markersize', 7);
end
end
