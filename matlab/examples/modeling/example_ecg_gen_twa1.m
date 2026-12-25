% example_ecg_gen_twa1 - Synthetic ECG with T-wave alternans: generation, measurement and the up/down STM.
%
% Revision History:
%   2023: First release.
%   2026: Tutorial on TWA: A/B T-wave amplitudes, an ECG lead in mV, respiration, NSTDB noise, measured
%       T-wave amplitudes, the up/down STM and the even/odd alternans amplitude.
%   2026: Renamed from test_ecg_gen_twa1 (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2023-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Synthetic ECG with T-wave alternans (TWA): generation, measurement and the up/down STM detector
% T-wave alternans (TWA) is a beat-to-beat (ABAB) alternation of the T-wave amplitude, a marker of
% the risk of ventricular arrhythmias. `ecg_gen_twa` generates a single-channel ECG with TWA: the
% beats are produced by the beat-wise warping generator (see `example_ecg_gen_warping`), and the T-wave
% segment of each beat is scaled by 1 + TWA_fluct_factor (state A) or 1 - TWA_fluct_factor (state B),
% the state of each beat being drawn by a two-state Markov chain with state transition matrix `STM`
% (Clifford, Nemati and Sameni, 2010). With `STM = [[0, 1], [1, 0]]` the states alternate exactly.
%
% The tutorial relates the generator to the model-based TWA study of Koscova et al. (2026), which
% uses synthetic dipole-model ECGs with TWA, respiration and real noise to test T-wave amplitude
% measurement and alternans detection:
%
% 1. a single-channel ECG of a parameter set of `datasets/ecg-parameters-dataset`, with the per-beat
%    T-wave amplitude of states A and B;
% 2. an ECG lead in mV (lead II of a VCG model), with and without TWA (`twa_off`, same beats);
% 3. a multiplicative respiratory modulation r(t) = 1 + a sin(2 pi f_r t), which also changes the
%    T-wave amplitude from beat to beat and biases naive beat-to-beat TWA estimates;
% 4. real noise of the MIT-BIH Noise Stress Test Database (NSTDB excerpts shipped with OSET) at three
%    signal-to-noise ratios, and the T-wave amplitudes measured after R-peak detection with
%    `peak_det_likelihood`, compared with the ground truth;
% 5. the up/down state transition matrix (STM) of the measured T-wave amplitudes (`amp_seq_to_stm`):
%    binarize the beat-to-beat change (up or down) and count the transitions; its off-diagonal
%    probabilities p_LH and p_HL are near 1 for TWA, and are compared with four reference sequences
%    (perfect alternation, slow sinusoid, Brownian motion and white noise);
% 6. the even/odd TWA amplitude of `t_wave_alternans_index` against the true value.
%
% What OSET implements and what the example only illustrates: OSET provides the generator
% (`ecg_gen_twa`), the noise (`biosignal_noise_gen`), the R-peak detector (`peak_det_likelihood`), the
% up/down STM (`amp_seq_to_stm`) and an even/odd alternans amplitude (`t_wave_alternans_index`). The
% respiratory modulation, the T-wave amplitude measurement (mean over a window around the T-wave peak
% minus a pre-QRS reference) and the STM scatter are written in the example. The modified moving
% average (MMA), the surrogate data analysis and the wavedet T-wave delineation of Koscova et al.
% (2026) are not used here. Note also that OSET's TWA is a multiplicative scaling of the whole T-wave
% segment, whereas Koscova et al. (2026) add an offset to the T-wave kernels.
%
% What to look for: the T-wave amplitudes of the A and B beats differ by twice the fluctuation
% factor (+/- 10% of the T-wave); respiration adds a slow beat-to-beat modulation of the same order;
% with TWA the STM sits at the corner of perfect alternation (p_LH, p_HL = 1) at 20 dB and moves
% towards the centre as the SNR decreases, while without TWA it stays near the Brownian and
% white-noise points; at 5 dB, with fewer than 50 beats, the two cases are no longer well separated
% (Koscova et al., 2026, recommend at least 30 beats and show that detection improves with more).
%
% References: Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector model for
% generating abnormal electrocardiographic rhythms. Physiological Measurement, 31(5), 595-609,
% doi:10.1088/0967-3334/31/5/001. Koscova, Z., Shah, A., Bahrami Rad, A., Li, Q., Clifford, G. D., &
% Sameni, R. (2026). A noise-robust model-based approach to T-wave amplitude measurement and
% alternans detection. IEEE Transactions on Biomedical Engineering, 73(5), 1828-1838,
% doi:10.1109/TBME.2025.3616055.

close all
clear
clc

%% Part 1: TWA on a parameter set of the ECG parameter dataset
%% Model parameters
% 70 bpm with 10% of beat-wise heart rate variations, 5% of amplitude, width and center
% variations, and an exact alternation of the T-waves; the T-wave segment starts 20 ms after the
% R-peak and is scaled by 1 +/- 0.1.
% The kernel amplitudes of `datasets/ecg-parameters-dataset` have no documented unit, so
% the ECG is plotted in the units of the parameter set.
load('params_01000');
params = params{3};
p.alpha = params.a;
p.b = params.b;
p.theta = params.theta;
p.theta0 = 0;
p.f = 70 / 60; % average heart rate (Hz)
p.f_deviations = 0.1; % beat-wise heart rate deviations
p.delta_alpha = 0.05; p.delta_theta = 0.05; p.delta_b = 0.05;
p.TWA_shape_factor = 0.1; % tanh slope of the T-wave segment window
p.T_onset = 0.02; p.T_offset = inf;
p.TWA_fluct_factor = 0.1; % T-wave fluctuation factor
p.STM = [0 1; 1 0]; % exact alternation in every beat
p.state0 = 1; % first T-wave type (1 or 2; Python: 0 or 1)
warping_order = 2; seed = 0;

%% Simulation
% 15 s at 1 kHz. The first beat follows `state0`, so it is in state B (scaled down) and the next
% beat in state A.
T = 15.0; fs = 1000; phase_bins = 300;
N = round(T * fs);

[ecg, phi] = ecg_gen_twa(N, fs, p, phase_bins, warping_order, seed);

%% Results
% The R-peaks are where the phase crosses 0 (the output starts at a random sample, so the first
% R-peak in the record may belong to either state); the T-wave peak of every beat is the largest
% absolute value between 150 ms after the R-peak and the end of the beat. The beats with a T-wave
% peak larger than the median (in absolute value) are labelled A, the others B.
time = (0 : N - 1) / fs;
r1 = find(phi(2 : end) >= 0 & phi(1 : end - 1) < 0) + 1; % R-peaks: the phase crosses 0
ends1 = [find(diff(phi) < -pi), N]; % beat ends: the phase wraps
r1 = r1(r1 + round(0.15 * fs) < ends1(end));
t_peak1 = zeros(1, length(r1));
for k = 1 : length(r1)
    seg = r1(k) + round(0.15 * fs) : ends1(find(ends1 >= r1(k), 1));
    [~, i] = max(abs(ecg(seg)));
    t_peak1(k) = seg(i);
end
t1 = ecg(t_peak1);
is_a1 = abs(t1) > median(abs(t1)); % state A: the larger T-waves
fprintf('part 1: %d beats; median T-wave peak (parameter-set units): A %.0f, B %.0f\n', ...
    length(r1), median(t1(is_a1)), median(t1(~is_a1)));
CA = [0.84 0.15 0.16]; CB = [0.12 0.47 0.71]; % colours of the A and B beats

% **Figure 1.** Four seconds of the ECG with TWA (top, A and B above the beats) and the cardiac
% phase (bottom); dashed lines: the R-peaks.
win = time >= 2 & time < 6;
figure('Position', [50 50 1400 900]);
ax = gobjects(1, 2);
ax(1) = subplot(4, 1, 1 : 3);
plot(time(win), ecg(win));
hold on
top = max(ecg(win));
for k = find(win(r1))
    if is_a1(k), txt = 'A'; col = CA; else, txt = 'B'; col = CB; end
    text(time(r1(k)), 1.1 * top, txt, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', col);
end
yl = ylim; ylim([yl(1) 1.3 * top]);
ylabel({'Amplitude', '(parameter-set units)'});
title('Synthetic ECG with T-wave alternans');
ax(2) = subplot(4, 1, 4);
plot(time(win), phi(win), 'k');
yticks([-pi 0 pi]); yticklabels({'-\pi', '0', '\pi'});
ylabel('Phase (rad)');
xlabel('Time (s)');
linkaxes(ax, 'x');
for m = 1 : 2
    axes(ax(m)); hold on; grid on
    for r = r1(win(r1))
        xline(time(r), '--', 'Color', [0.5 0.5 0.5]);
    end
end

% **Figure 2.** The T-wave peak of every beat, coloured by state (top), and three consecutive T-waves
% with their peak values (bottom; the y-axis is set to the T-wave range, so the QRS complexes are
% clipped).
figure('Position', [50 50 1400 800]);
subplot(2, 1, 1);
hold on
stem(find(is_a1), t1(is_a1), 'filled', 'Color', CA);
stem(find(~is_a1), t1(~is_a1), 'filled', 'Color', CB);
xlabel('Beat number');
ylabel({'T-wave peak', '(parameter-set units)'});
title('T-wave peak per beat');
legend('A (scaled up)', 'B (scaled down)', 'Location', 'northeastoutside');
grid on
subplot(2, 1, 2);
k0 = 4; % first beat of the zoom (Python 3)
seg = r1(k0) - round(0.1 * fs) : r1(k0 + 3) - round(0.1 * fs) - 1;
plot(time(seg), ecg(seg), 'k', 'LineWidth', 1);
hold on
lim1 = 1.6 * max(abs(t1));
for k = k0 : k0 + 2
    if is_a1(k), col = CA; else, col = CB; end
    plot(time(t_peak1(k)), t1(k), 'o', 'Color', col, 'MarkerFaceColor', col);
    text(time(t_peak1(k)) + 0.01, t1(k) + sign(t1(k)) * 0.05 * lim1, sprintf('%.0f', t1(k)), 'Color', col);
end
ylim([-lim1 lim1]);
xlabel('Time (s)');
ylabel({'Amplitude', '(parameter-set units)'});
title('Three consecutive T-waves (QRS clipped)');
grid on

%% Part 2: TWA on an ECG lead in mV
%% The lead model
% Lead II of the Dower transform of the VCG kernels shared by the modeling examples (`_dipole`;
% amplitudes in mV, widths and centres in rad): a lead of the dipole model is a sum of the kernels of
% the three axes weighted by the lead vector, so its Gaussian parameters are those of the three axes
% put together. 40 s at 500 Hz, 70 bpm, 10% heart rate and 5% kernel variations (beat-to-beat T-wave
% fluctuations that are not alternans). The T-wave segment starts 60 ms after the R-peak (after the
% QRS kernels) and is scaled by 1 +/- 0.1 with exact alternation.
THETA.x = [-1.09, -0.83, -0.19, -.07, 0, .06, 0.22, 1.2, 1.42, 1.68, 2.9];
ALPHA.x = [0.03, .08, -0.13, .85, 1.11, .75, 0.06, 0.1, 0.17, 0.39, .03];
B.x = [0.0906, 0.1057, 0.0453, 0.0378, 0.0332, 0.0302, 0.0378, 0.6040, 0.3020, 0.1812, .5];
THETA.y = [-1.1, -0.9, -0.76, -0.11, -.01, 0.065, 0.8, 1.58, 2.9];
ALPHA.y = [0.035, 0.015, -0.019, 0.32, .51, -0.32, 0.04, 0.08, .014];
B.y = [0.07, .07, 0.04, 0.055, 0.037, 0.0604, 0.450, 0.3, .5];
THETA.z = [-1.1, -0.93, -0.7, -.4, -0.15, .095, 1.05, 1.25, 1.55, 2.8];
ALPHA.z = [-0.03, -0.14, -0.035, .045, -0.4, .46, -.12, -.2, -.35, -.035];
B.z = [.03, .12, .04, .4, .045, .05, .8, .4, .2, .4];
lead_vec = [0.235 1.066 -0.132]; % lead II of the Dower transform (Dower et al., 1980, Table I)
pl.alpha = [lead_vec(1) * ALPHA.x, lead_vec(2) * ALPHA.y, lead_vec(3) * ALPHA.z];
pl.b = [B.x, B.y, B.z];
pl.theta = [THETA.x, THETA.y, THETA.z];
pl.theta0 = 0; pl.f = 70 / 60; pl.f_deviations = 0.1; pl.delta_alpha = 0.05; pl.delta_theta = 0.05;
pl.delta_b = 0.05; pl.TWA_shape_factor = 0.2; pl.T_onset = 0.06; pl.T_offset = inf;
pl.TWA_fluct_factor = 0.1; pl.STM = [0 1; 1 0]; pl.state0 = 1; pl.randomize_start = false;
fs2 = 500; T2 = 40.0; seed2 = 1;
N2 = round(T2 * fs2);
[x_twa, phi2] = ecg_gen_twa(N2, fs2, pl, phase_bins, warping_order, seed2); % with TWA (mV)
[x_off, ~] = ecg_gen_twa(N2, fs2, pl, phase_bins, warping_order, seed2, true); % same beats, no TWA (mV)
time2 = (0 : N2 - 1) / fs2;
starts = [1, find(diff(phi2) < -pi) + 1]; % first sample of every beat
ends = [starts(2 : end) - 1, N2]; % last sample of every beat
r2 = zeros(1, length(starts));
for k = 1 : length(starts)
    j = find(phi2(starts(k) : ends(k)) >= 0, 1); % true R-peaks: phase 0
    if isempty(j), j = 1; end % a beat cut by the record end before its R-peak (as numpy argmax)
    r2(k) = starts(k) - 1 + j;
end
state = mod(0 : length(r2) - 1, 2); % 0: B, 1: A (the first beat is B, the state after state0 = A)
is_a = state == 1;

%% T-wave amplitude measurement
% The T-wave amplitude of a beat is the mean of the ECG over 80 ms around the T-wave peak delay of
% the mean beat, minus the mean over the 20 ms before the QRS onset (taken 60 ms before the R-peak),
% in µV: the definition of `t_wave_alternans_index`. The last beat, cut by the end of the record, is
% left out.
pre = round(0.1 * fs2); post = round(0.6 * fs2);
full = find(r2 - pre >= 1 & r2 + post - 1 <= N2);
seg_t = (-pre : post - 1) / fs2;
mean_beat = zeros(1, pre + post);
for r = r2(full)
    mean_beat = mean_beat + x_off(r - pre : r + post - 1) / length(full);
end
t_mask = seg_t >= 0.15;
t_idx = find(t_mask);
[~, i] = max(abs(mean_beat(t_mask)));
d_t = round(seg_t(t_idx(i)) * fs2); % T-peak delay (samples)
hw = round(0.04 * fs2); q_off = round(0.06 * fs2); ref_len = round(0.02 * fs2);
t_amplitudes = @(x, peaks) arrayfun(@(r) 1000 * (mean(x(r + d_t - hw : r + d_t + hw)) - ...
    mean(x(r - q_off - ref_len : r - q_off - 1))), peaks); % T-wave amplitude (µV) of x (mV) at the R-peaks

usable = r2 - q_off - ref_len >= 1 & ends < N2; % complete beats (the last beat is cut by the record end)
ok2 = r2(usable); st = state(usable);
ta_true = t_amplitudes(x_twa, ok2);
ta_off = t_amplitudes(x_off, ok2);
fprintf('part 2: %d beats, T-wave peak %.0f ms after the R-peak; mean T-wave amplitude A %.0f uV, B %.0f uV, without TWA %.0f uV\n', ...
    length(ok2), 1000 * d_t / fs2, mean(ta_true(st == 1)), mean(ta_true(st == 0)), mean(ta_off));

% **Figure 3.** The ST-T segments of the A and B beats aligned at the R-peak (top, µV; the y-axis
% is set to the T-wave range, so the QRS complexes are clipped) and the difference of their means
% (bottom): the TWA waveform, zero before the T-wave onset.
segs = zeros(length(full), pre + post);
for k = 1 : length(full)
    segs(k, :) = 1000 * x_twa(r2(full(k)) - pre : r2(full(k)) + post - 1);
end
lab = is_a(full);
mean_a = mean(segs(lab, :), 1); mean_b = mean(segs(~lab, :), 1);
lim2 = 1.5 * max(abs(mean_a(t_mask)));
figure('Position', [50 50 1400 800]);
ax = gobjects(1, 2);
ax(1) = subplot(2, 1, 1);
hold on
for k = 1 : length(full)
    if lab(k), col = [CA 0.4]; else, col = [CB 0.4]; end
    plot(seg_t, segs(k, :), 'Color', col, 'LineWidth', 0.5, 'HandleVisibility', 'off');
end
plot(seg_t, mean_a, 'Color', CA, 'LineWidth', 2.5);
plot(seg_t, mean_b, 'Color', CB, 'LineWidth', 2.5);
ylim([-0.3 * lim2 lim2]);
ylabel('Lead II (\muV)');
title('A and B beats aligned at the R-peak (QRS clipped)');
legend(sprintf('A beats (mean of %d)', sum(lab)), sprintf('B beats (mean of %d)', sum(~lab)), 'Location', 'northeastoutside');
grid on
ax(2) = subplot(2, 1, 2);
plot(seg_t, mean_a - mean_b, 'k');
ylabel('A - B (\muV)');
xlabel('Time from the R-peak (s)');
title('TWA waveform: difference of the A and B means');
grid on
linkaxes(ax, 'x');

%% Respiration
% A multiplicative respiratory modulation r(t) = 1 + a sin(2 pi f_r t), with a = 0.1 (the value of
% Koscova et al., 2026) and f_r = 0.25 Hz (15 breaths per minute), scales the whole ECG.
a_resp = 0.1; f_resp = 0.25;
resp = 1 + a_resp * sin(2 * pi * f_resp * time2);
x_twa_r = resp .* x_twa; x_off_r = resp .* x_off;
ta_true_r = t_amplitudes(x_twa_r, ok2);
ta_off_r = t_amplitudes(x_off_r, ok2);

% **Figure 4.** The T-wave amplitude per beat (µV) without TWA and with TWA, without (top) and with
% respiration (bottom), coloured by state. With respiration the T-wave amplitude also follows r(t),
% with a beat-to-beat change of the same order as the alternans, so the difference of consecutive
% beats is no longer a measure of TWA.
bn = 1 : length(ok2);
figure('Position', [50 50 1400 800]);
ax = gobjects(1, 2);
tas = {ta_true, ta_true_r}; toffs = {ta_off, ta_off_r};
names = {'without respiration', 'with respiration r(t) = 1 + 0.1 sin(2\pi 0.25 t)'};
for m = 1 : 2
    ax(m) = subplot(2, 1, m);
    hold on
    plot(bn, toffs{m}, 'k.-', 'LineWidth', 0.8);
    plot(bn, tas{m}, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    plot(bn(st == 1), tas{m}(st == 1), 'o', 'Color', CA, 'MarkerFaceColor', CA);
    plot(bn(st == 0), tas{m}(st == 0), 'o', 'Color', CB, 'MarkerFaceColor', CB);
    ylabel('T-wave amplitude (\muV)');
    title(['T-wave amplitude per beat, ' names{m}]);
    legend('No TWA', 'TWA, A beats', 'TWA, B beats', 'Location', 'northeastoutside');
    grid on
end
xlabel('Beat number');
linkaxes(ax, 'xy');

%% Noise
% The NSTDB mixture of baseline wander, electrode motion and muscle artifact (`biosignal_noise_gen`
% mode 5, weights 1, 1, 1), scaled to the power of the clean ECG at 20, 10 and 5 dB SNR, is added to
% the ECG with TWA and respiration and to the ECG without TWA (same noise). The 30-s NSTDB excerpts
% are extended by reflection to the 40 s of the record.
snrs = [20, 10, 5];
noise = biosignal_noise_gen(5, 1.0, 0, N2, fs2, [1, 1, 1], 1); % unit power noise
noise = noise(:)';
power = mean(x_twa_r.^2);
noisy = cell(1, 3); noisy_off = cell(1, 3);
for m = 1 : 3
    noisy{m} = x_twa_r + sqrt(power / 10^(snrs(m) / 10)) * noise;
    noisy_off{m} = x_off_r + sqrt(power / 10^(snrs(m) / 10)) * noise;
end

% **Figure 5.** Four seconds of the ECG with TWA and respiration, clean and at the three SNRs (same
% y-scale, mV).
win2 = time2 >= 10 & time2 < 14;
figure('Position', [50 50 1400 1000]);
ax = gobjects(1, 4);
ax(1) = subplot(4, 1, 1);
plot(time2(win2), x_twa_r(win2));
title('Clean');
for m = 1 : 3
    ax(m + 1) = subplot(4, 1, m + 1);
    plot(time2(win2), noisy{m}(win2));
    title(sprintf('SNR = %d dB (NSTDB noise mixture)', snrs(m)));
end
for m = 1 : 4
    ylabel(ax(m), 'Lead II (mV)');
    grid(ax(m), 'on');
end
xlabel(ax(4), 'Time (s)');
linkaxes(ax, 'xy');

%% Measured T-wave amplitudes
% The R-peaks of every noisy ECG are detected with `peak_det_likelihood`, and the T-wave amplitudes
% are measured at the detected R-peaks with the same definition as the ground truth.
meas_det = cell(1, 3); meas = cell(1, 3); meas_off = cell(1, 3);
for m = 1 : 3
    det = find(peak_det_likelihood(noisy{m}, fs2));
    det = det(det - q_off - ref_len >= 1 & det + d_t + hw <= N2);
    meas_det{m} = det;
    meas{m} = t_amplitudes(noisy{m}, det);
    det_off = find(peak_det_likelihood(noisy_off{m}, fs2));
    det_off = det_off(det_off - q_off - ref_len >= 1 & det_off + d_t + hw <= N2);
    meas_off{m} = t_amplitudes(noisy_off{m}, det_off);
    fprintf('SNR %d dB: %d R-peaks detected for %d beats\n', snrs(m), length(det), length(ok2));
end

% **Figure 6.** The measured T-wave amplitudes (dots, coloured by the state of the nearest true
% beat) and the ground truth (line), at the three SNRs.
figure('Position', [50 50 1400 1000]);
ax = gobjects(1, 3);
for m = 1 : 3
    ax(m) = subplot(3, 1, m);
    hold on
    det = meas_det{m}; ta = meas{m};
    near = zeros(size(det));
    for k = 1 : length(det)
        [~, near(k)] = min(abs(ok2 - det(k)));
    end
    plot(bn, ta_true_r, 'k-', 'LineWidth', 1);
    plot(near(st(near) == 1), ta(st(near) == 1), 'o', 'Color', CA, 'MarkerFaceColor', CA);
    plot(near(st(near) == 0), ta(st(near) == 0), 'o', 'Color', CB, 'MarkerFaceColor', CB);
    ylabel('T-wave amplitude (\muV)');
    title(sprintf('SNR = %d dB', snrs(m)));
    grid on
end
legend(ax(1), 'Ground truth', 'Measured, A beats', 'Measured, B beats', 'Location', 'northeastoutside');
xlabel(ax(3), 'Beat number');
linkaxes(ax, 'xy');

%% The up/down state transition matrix
% `amp_seq_to_stm` counts the transitions between the up (H) and down (L) changes of consecutive
% T-wave amplitudes; the rows of the counts are normalized to the probabilities p_LL, p_LH, p_HL and
% p_HH. Four reference sequences of 200 values show the corners of the (p_LH, p_HL) plane: a perfect
% alternation (1, 1), a slow sinusoid of 20 beats per period (0, 0, up to the 2 turns per period),
% a Brownian motion (0.5, 0.5) and white noise (2/3, 2/3); the random ones use uniform draws after
% `rng(2)`, identical in MATLAB and Python.
rng(2);
n_ref = 200;
ref_names = {'Perfect alternation', 'Slow sinusoid', 'Brownian motion', 'White noise'};
refs = {mod(1 : n_ref, 2), sin(2 * pi * (0 : n_ref - 1) / 20), cumsum(rand(1, n_ref) - 0.5), rand(1, n_ref)};
theory = [1 1; 0 0; 0.5 0.5; 2/3 2/3];
pt_names = {'truth, TWA', 'truth, no TWA'};
pt_seqs = {ta_true_r, ta_off_r};
pt_level = [0 0]; % 0: ground truth, else the SNR (dB)
for m = 1 : 3
    pt_names = [pt_names, {sprintf('%d dB, TWA', snrs(m)), sprintf('%d dB, no TWA', snrs(m))}]; %#ok<AGROW>
    pt_seqs = [pt_seqs, meas(m), meas_off(m)]; %#ok<AGROW>
    pt_level = [pt_level, snrs(m), snrs(m)]; %#ok<AGROW>
end
all_names = [ref_names, pt_names]; all_seqs = [refs, pt_seqs];
pv = zeros(length(all_seqs), 2);
for m = 1 : length(all_seqs)
    stm = amp_seq_to_stm(all_seqs{m});
    pv(m, :) = [stm(1, 2) / sum(stm(1, :)), stm(2, 1) / sum(stm(2, :))];
    fprintf('%s: p_LH = %.2f, p_HL = %.2f\n', all_names{m}, pv(m, 1), pv(m, 2));
end

% **Figure 7.** The (p_LH, p_HL) plane: the theoretical points of the reference sequences (crosses)
% and their values on 200 samples (open circles), and the measured T-wave sequences with TWA (red)
% and without TWA (blue); darker markers for higher SNRs.
ref_cols = [0.58 0.40 0.74; 0.55 0.34 0.29; 0.89 0.47 0.76; 0.5 0.5 0.5];
figure('Position', [50 50 1400 700]);
hold on
h = gobjects(1, 0);
for k = 1 : 4
    plot(theory(k, 1), theory(k, 2), 'x', 'Color', ref_cols(k, :), 'MarkerSize', 12, 'LineWidth', 2);
    h(end + 1) = plot(pv(k, 1), pv(k, 2), 'o', 'Color', ref_cols(k, :), 'MarkerSize', 10); %#ok<AGROW>
end
shade = containers.Map({0, 20, 10, 5}, {1.0, 0.85, 0.6, 0.35});
for m = 1 : length(pt_names)
    if contains(pt_names{m}, 'no TWA'), col = CB; else, col = CA; end
    col = 1 - shade(pt_level(m)) * (1 - col);
    if pt_level(m) == 0, mk = 's'; else, mk = 'o'; end
    h(end + 1) = plot(pv(4 + m, 1), pv(4 + m, 2), mk, 'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 9); %#ok<AGROW>
end
xlim([-0.05 1.05]); ylim([-0.05 1.05]);
axis square
xlabel('p_{LH} (probability of an up change after a down change)');
ylabel('p_{HL} (probability of a down change after an up change)');
title('Up/down STM of T-wave amplitude sequences');
legend(h, [strcat(ref_names, ' (x: theory)'), pt_names], 'Location', 'eastoutside');
grid on

%% Even/odd alternans amplitude
% `t_wave_alternans_index` returns half the difference between the mean T-wave amplitudes of the
% even and the odd beats (the same T window and reference as above). The true value is half the
% mean A - B difference of the clean ECG with respiration.
true_twa = 0.5 * abs(mean(ta_true_r(st == 1)) - mean(ta_true_r(st == 0)));
fprintf('true TWA amplitude: %.1f uV\n', true_twa);
for m = 1 : 3
    det = meas_det{m};
    [amp, share, nb] = t_wave_alternans_index(noisy{m}, fs2, det - q_off, det + d_t - hw, det + d_t + hw);
    fprintf('SNR %d dB: even/odd TWA amplitude %.1f uV, alternation share %.2f (%d beats)\n', ...
        snrs(m), 1000 * amp(1), share(1), nb);
end
