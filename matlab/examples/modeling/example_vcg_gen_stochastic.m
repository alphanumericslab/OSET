% example_vcg_gen_stochastic - Multichannel synthetic ECG from a stochastic
%   dipole (VCG) model with beat-to-beat variations, projected on body
%   surface electrodes, with additive random-walk noise.
%
%   References: R. Sameni, G. D. Clifford, C. Jutten and M. B. Shamsollahi,
%   "Multichannel ECG and noise modeling: application to maternal and fetal
%   ECG signals," EURASIP J. Adv. Signal Process., 2007, 043407,
%   https://doi.org/10.1155/2007/43407; P. E. McSharry, G. D. Clifford,
%   L. Tarassenko and L. A. Smith, "A dynamical model for generating
%   synthetic electrocardiogram signals," IEEE Trans. Biomed. Eng., 50(3),
%   289-294, 2003, https://doi.org/10.1109/TBME.2003.808805; G. D.
%   Clifford, S. Nemati and R. Sameni, "An artificial vector model for
%   generating abnormal electrocardiographic rhythms," Physiol. Meas.,
%   31(5), 595-609, 2010, https://doi.org/10.1088/0967-3334/31/5/001
%
% Revision History:
%   2023: First release (testStochasticECGDipoleGenerator)
%   2026: Renamed (snake_case); vcg_gen_stochastic, rotation_matrix_3d and
%       peak_det_local_search replace DipoleGeneratorStochastic, Rotate3D
%       and PeakDetection; the unused noise color and T-wave factors were
%       removed. Python twin: python/examples/modeling/example_vcg_gen_stochastic.py
%   2026: Random-walk noise at a real SNR (20 dB; it was 500 dB under a
%       title promising colored noise); R peaks by peak_det_likelihood,
%       checked against the true R times of the generator phase; stacked
%       leads, a 4-s zoom, an RR tachogram in seconds and ten beats
%       overlaid against vcg_gen_direct_sum. The R markers of the legacy
%       figure were on lead 2 while the tallest traces were lead 6 (no bug).
%   2026: Renamed from test_vcg_gen_stochastic (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2023
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Multichannel synthetic ECG from a stochastic dipole (VCG) model on body surface electrodes
% Multichannel synthetic ECG with beat-to-beat variations: `vcg_gen_stochastic` generates a VCG
% (the cardiac dipole) whose Gaussian kernel parameters (amplitudes, widths and centers) are drawn
% again at every beat, each multiplied by a random factor uniform in 1 +/- 5% (a deviation of 10%),
% and whose heart rate is drawn likewise with a deviation of 50% (a factor uniform in 1 +/- 25%).
% The VCG is projected on eight body surface leads by the lead field of a dipole in an infinite
% homogeneous medium, and random-walk (Brownian, 1/f^2) noise is added at an SNR of 20 dB. The model
% is the three-dimensional extension (Sameni et al. 2007, https://doi.org/10.1155/2007/43407) of the
% dynamical ECG model of McSharry et al. (2003, https://doi.org/10.1109/TBME.2003.808805), with the
% beat-wise random parameters of Clifford, Nemati and Sameni (2010,
% https://doi.org/10.1088/0967-3334/31/5/001).
%
% The dipole amplitudes (the kernel amplitudes alpha) are in arbitrary units, so the leads are in
% arbitrary units too (scaled by 1000 in the figures).
%
% What to look for: the leads see the same dipole from different directions (different amplitudes
% and polarities); the RR intervals spread between the bounds set by the heart rate deviation; and,
% beat by beat, the waves of one lead change in amplitude, width and position, while the
% deterministic generator `vcg_gen_direct_sum` repeats the same beat. Try smaller heart rate
% deviations.

clear
close all
clc

%% Parameters
% 20 s at 500 Hz, a mean heart rate of 45 bpm (0.75 Hz) and random-walk noise at an SNR of 20 dB.
% The beat-wise deviations are fractions: a deviation d draws a factor uniform in 1 +/- d/2.
N = 10000; % number of samples
fs = 500; % sampling frequency (Hz)
snr = 20; % signal-to-noise ratio (dB)
F = 45/60; % mean heart rate (Hz)
teta0 = -pi/3; % initial phase (rad)
F_deviations = 0.5; % beat-wise heart rate deviation (fraction)
amp_deviations = 0.1; % beat-wise kernel amplitude deviation (fraction)
width_deviations = 0.1; % beat-wise kernel width deviation (fraction)
center_deviations = 0.1; % beat-wise kernel center deviation (fraction)
heartlocation = [-25 7 20]; % heart location with respect to the navel
ElecPos = [-10 5 15 ; -10 11 24 ; -10 0 23 ; -5 7 -7 ; -5 -1 -5 ; -10 10 18; -10 0 15; -10 10 15];
ElecNeg = [-10 5 24 ; -35 10 25 ; -10 10 24 ; 0 0 0 ; 0 0 0 ; -35 10 18; -10 10 15; -10 10 24];
NumCh = size(ElecPos, 1);
k = 1; % dipole attenuation parameter
tetai.x  = [-1.09  -0.83   -0.19     -.07  0 .06        0.22    1.2 1.42 1.68 2.9];
alphai.x = [0.03   .08    -0.13    .85 1.11 .75     0.06   0.1  0.17 0.39 .03];
bi.x     = [0.0906    0.1057    0.0453    0.0378    0.0332    0.0302    0.0378    0.6040 0.3020  0.1812 .5];
tetai.y  = [-1.1  -0.9 -0.76       -0.11   -.01       0.065  0.8 1.58 2.9];
alphai.y = [0.035 0.015 -0.019     0.32    .51     -0.32    0.04   0.08 .014];
bi.y     = [0.07  .07  0.04        0.055    0.037    0.0604  0.450  0.3 .5];
tetai.z  = [-1.1  -0.93 -0.7      -.4     -0.15    .095    1.05 1.25 1.55 2.8];
alphai.z = [-0.03 -0.14 -0.035    .045     -0.4    .46    -.12 -.2 -.35 -.035];
bi.z     = [.03  .12  .04         .4    .045       .05    .8 .4 .2 .4];
% the lead field of the dipole at the electrodes (channels x 3)
H = zeros(NumCh, 3);
for i = 1 : NumCh
    for j = 1 : 3
        H(i,j) = k*((ElecPos(i,j)-heartlocation(j))/sqrt(sum((ElecPos(i,:)-heartlocation).^2))^3 - (ElecNeg(i,j)-heartlocation(j))/sqrt(sum((ElecNeg(i,:)-heartlocation).^2))^3);
    end
end

%% Leads, dipole and synthesis
% The noise-free leads are s0 = H VCG; the noisy leads s add the random-walk noise. For comparison,
% `vcg_gen_direct_sum` generates the deterministic dipole of the same kernels at the constant mean
% heart rate.
noise = cumsum(randn(NumCh, N), 2); % random walk (1/f^2 noise)
[DIP, phi] = vcg_gen_stochastic(N, fs, F, F_deviations, alphai, amp_deviations, bi, width_deviations, tetai, center_deviations, teta0);
VCG = rotation_matrix_3d(0, 0, 0)*[DIP.x ; DIP.y ; DIP.z];
s0 = H*VCG;
s = s0 + (sqrt(sum(s0.^2, 2))./sqrt(sum(noise.^2, 2))/sqrt(10^(snr/10))).*noise;
[DIP_det, phi_det] = vcg_gen_direct_sum(N, fs, F, alphai, bi, tetai, teta0);
s0_det = H*[DIP_det.x ; DIP_det.y ; DIP_det.z];
t = (0 : N-1)/fs;

%% The eight leads
% What to look for: one dipole, eight views. Leads 2 and 6 are large with a positive R wave, leads
% 3 and 7 have a negative QRS and T wave, and leads 4 and 5 are about seventy times smaller than lead
% 6 (their electrodes are far from the heart). The noise is scaled to 20 dB below
% the power of each lead: a slow wander hardly visible at this scale (see the zoom below).
plot_multichannel_data(1000*s, NumCh, 'k', fs, 'Eight leads of one stochastic dipole, random-walk noise at 20 dB SNR (a.u. x 1000)');
% Each panel is one lead (arbitrary units x 1000; the panel number is the lead). The beats are
% irregularly spaced: the heart rate changes at every beat.

%% R peaks of lead 2
% The R peaks of the noisy lead 2 are detected with `peak_det_likelihood`; the true R times are
% known from the generator, where the phase crosses 0 (the R kernels are centered at phase 0).
% What to look for: the detected peaks (circles) on the true R times (crosses), and the noise as a
% slow offset between the noisy and the noise-free lead.
ref_ch = 2; % lead 2
[~, ~, r_det] = peak_det_likelihood(s(ref_ch, :), fs);
r_true = find(phi(1:end-1) < 0 & phi(2:end) >= 0) + 1; % upward zero crossings of the phase
zoom = t >= 4 & t < 8;
figure('Units', 'inches', 'Position', [1 1 14 3.5]);
hold on
plot(t(zoom), 1000*s0(ref_ch, zoom), 'color', 0.6*[1 1 1], 'linewidth', 3);
plot(t(zoom), 1000*s(ref_ch, zoom), 'k', 'linewidth', 1);
kk = r_det(zoom(r_det));
plot(t(kk), 1000*s(ref_ch, kk), 'o', 'color', [0.84 0.15 0.16], 'markersize', 10, 'linewidth', 2);
kk = r_true(zoom(r_true));
plot(t(kk), 1000*s0(ref_ch, kk), 'x', 'color', [0.12 0.47 0.71], 'markersize', 10, 'linewidth', 2);
grid on
xlabel('Time (s)');
ylabel('Lead 2 (a.u. x 1000)');
title('A 4-s zoom of lead 2: the detected R peaks fall on the true R times');
legend({'noise-free lead 2', 'noisy lead 2 (SNR 20 dB)', 'R peaks (peak\_det\_likelihood)', 'true R (phase = 0)'}, 'Location', 'eastoutside');
fprintf('%d R peaks detected, %d true R peaks\n', numel(r_det), numel(r_true));
if numel(r_det) == numel(r_true)
    fprintf('largest R timing error: %.0f ms\n', 1000*max(abs(r_det - r_true))/fs);
end
% The detector finds every beat, within 2 ms of the true R times: the maximum of the lead moves a
% little with the noise and with the random widths of the kernels around phase 0. The random walk
% shows as a slowly changing offset between the noisy and the noise-free lead.

%% RR intervals
% The heart rate of each beat is F times a factor uniform in [0.75, 1.25], so each beat lasts between
% 1/(1.25 F) = 1.07 s and 1/(0.75 F) = 1.78 s. An RR interval spans the second half of one beat and
% the first half of the next (R is at the middle of the beat, phase 0), so it stays within the same
% bounds. What to look for: the RR intervals jump from beat to beat within the bounds (dashed). Their
% expected value is ln(1.25/0.75)/(0.5 F) = 1.36 s, a little above 1/F = 1.33 s (dotted), since the
% mean of 1/factor is larger than 1; with about 15 beats the sample mean can fall on either side.
rr_det = diff(r_det)/fs;
rr_true = diff(r_true)/fs;
figure('Units', 'inches', 'Position', [1 1 14 3.5]);
hold on
plot(1 : numel(rr_true), rr_true, 's-', 'color', 0.6*[1 1 1], 'markersize', 9, 'linewidth', 3);
plot(1 : numel(rr_det), rr_det, 'o-', 'color', [0.84 0.15 0.16], 'markerfacecolor', [0.84 0.15 0.16]);
yline(1/(1.25*F), 'k--');
yline(1/(0.75*F), 'k--');
yline(1/F, 'k:');
grid on
xlabel('Beat number');
ylabel('RR interval (s)');
title('RR tachogram: a heart rate deviation of 50% spreads the RR intervals between 1.07 and 1.78 s');
legend({'true (generator phase)', 'detected (peak\_det\_likelihood)', '', '', '1/F (mean heart rate)'}, 'Location', 'eastoutside');
fprintf('RR intervals = %.3f +- %.3f s (detected), %.3f +- %.3f s (true)\n', mean(rr_det), std(rr_det), mean(rr_true), std(rr_true));
% The detected and true RR intervals agree to a few milliseconds.

%% Beat-to-beat morphology
% Ten beats of the noise-free lead 2 are overlaid against the cardiac phase returned by the
% generators (one beat spans -pi to pi), so the different beat durations do not matter. What to look
% for: the stochastic beats (thin lines) differ in the height, width and position of their waves,
% around the single repeated beat of `vcg_gen_direct_sum` (thick line).
starts = find(diff(phi) < 0) + 1; % the phase wraps from pi to -pi: a new beat
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
hold on
hs = gobjects(0);
for j = 1 : min(10, numel(starts) - 1)
    b = starts(j) : starts(j+1) - 1;
    hs(end+1) = plot(phi(b), 1000*s0(ref_ch, b), 'linewidth', 1); %#ok<SAGROW>
end
starts_det = find(diff(phi_det) < 0) + 1;
b = starts_det(1) : starts_det(2) - 1;
hd = plot(phi_det(b), 1000*s0_det(ref_ch, b), 'k', 'linewidth', 3);
grid on
xlim([-pi, pi]);
xlabel('Cardiac phase (rad)');
ylabel('Lead 2 (a.u. x 1000)');
title('Ten beats of lead 2: the waves vary from beat to beat around the deterministic beat');
legend([hs(1), hd], {'stochastic beats', 'vcg\_gen\_direct\_sum'}, 'Location', 'eastoutside');
% The T wave (phase about 1.2 to 2 rad) changes the most: in height and in position, since the
% center deviations are relative to the kernel centers and the T kernels sit far from phase 0. The R
% peak changes mostly in height (by a few percent): its main kernels are centered at or near phase
% 0, which a relative deviation barely moves. The P wave (phase about -0.9 rad) shifts slightly. The beats
% also overlap at the start and end of the beat (phase -pi and pi) only approximately:
% `vcg_gen_stochastic` integrates the derivative of the Gaussian sum, so a change of the kernels at
% the start of a beat can leave a small offset (see the notes of its help).
