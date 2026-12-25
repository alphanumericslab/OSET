% example_fecg_mecg_dipole_mixtures - Synthetic maternal-fetal ECG mixtures:
%   maternal and fetal dipoles (VCG) projected by random matrices with
%   constrained column-subspace angles, real ECG noises, ICA (JADE) of the
%   mixtures and the fetal subspace rebuilt from the ranked components.
%
%   Scenario 1: 8 channels, maternal-fetal subspace angles of at most 5
%       degrees, noise mixtures of 8 independent dimensions.
%   Scenario 2: 8 channels, fetal ECG at -30 dB below the maternal ECG, a
%       3-dimensional real noise and white noise.
%   Scenario 3: 10 channels, the synthetic VCG parameter sets
%       (params_02000.mat, params_02001.mat), minimum subspace angles of 40 degrees, ICA of
%       the raw and the highpass filtered mixtures.
%
% Revision History:
%   2006: First release (testSyntheticMaternalFetalECGGeneration1,
%       testSyntheticMaternalFetalECGGeneration2 and
%       test_ecg_gen_fetal_maternal2)
%   2026: The three legacy scripts are one example (snake_case);
%       vcg_gen_direct_sum, random_mat_max_col_space_ang, biosignal_noise_gen,
%       jade_r and plot_multichannel_data replace DipoleGenerator2,
%       RandomMatrices, NoiseGenerator, jadeR and PlotECG. Python twin:
%       python/examples/modeling/example_fecg_mecg_dipole_mixtures.py
%   2026: Narrated for teaching: the true maternal, fetal and noise parts
%       of a channel, the ICs ranked by their fit residual to the fetal
%       dipole (fetal ICs in red), the MSE versus k of all the scenarios,
%       a white-noise sweep showing why scenario 2 fails (it is kept as a
%       failure case), the MSE of scenario 3 (raw and highpass), short
%       time windows, units (a.u.) and references.
%   2026: Renamed from test_fecg_mecg_dipole_mixtures (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2006
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% Synthetic maternal-fetal mixtures for the evaluation of fetal ECG extraction (Sameni et al., 2007;
% Sameni & Clifford, 2010): maternal and fetal VCGs (`vcg_gen_direct_sum`) are projected on the
% channels by random matrices with a prescribed minimum angle between their column spaces
% (`random_mat_max_col_space_ang`), and real noise records of the MIT-BIH Noise Stress Test Database
% (baseline wander, electrode movement, muscle artifacts; Moody et al., 1984) are added at given
% signal-to-interference and signal-to-noise ratios. ICA (JADE; Cardoso & Souloumiac, 1993) is
% applied to each mixture; the independent components (ICs) are ranked by their similarity to the
% true fetal dipole, and the fetal ECG is rebuilt from the k best-ranked ICs. The normalized MSE of
% the rebuilt fetal ECG versus k measures how well ICA isolated the fetal subspace: MSE < 1 means the
% estimate is better than no estimate at all (MSE = 1 for a zero estimate).
%
% Units: the dipole parameters of these legacy models have no physical unit, and the mixtures are
% scaled to the requested power ratios, so all amplitudes are in arbitrary units (a.u.).
%
% Three scenarios: (1) 8 channels with real noise, fetal ECG 10 dB below the maternal ECG; (2) 8
% channels, fetal ECG 30 dB below the maternal ECG, a three-source structured noise and white noise;
% (3) 10 channels with the VCG parameter sets of `datasets/ecg-parameters-dataset`, with and without
% a highpass filter.
%
% What to look for: the fetal beats (2.4 Hz) among the maternal beats (1 Hz) in the mixtures; in
% scenario 1 two or three ICs carry the fetal ECG and the MSE is lowest around k = 3 (the dimension of
% the fetal dipole); in scenario 2 ICA fails (the MSE never goes below 1), and a sweep shows that the
% white noise is what defeats it; in scenario 3 the outcome depends on the random mixing, and the
% highpass filter gives cleaner fetal ICs.
%
% Python and MATLAB draw the same uniform random numbers but different Gaussian ones, so the two
% versions of this example give different realizations of the mixing matrices and of the white noise:
% the printed numbers and the figures differ in detail, not in their conclusions. The titles of the
% figures of the ICs give the number of fetal ICs found in each realization.
%
% References: R. Sameni, G. D. Clifford, C. Jutten and M. B. Shamsollahi, "Multichannel ECG and noise
% modeling: application to maternal and fetal ECG signals," EURASIP J. Adv. Signal Process.,
% 2007:043407, doi:10.1155/2007/43407. R. Sameni and G. D. Clifford, "A review of fetal ECG signal
% processing issues and promising directions," Open Pacing Electrophysiol. Ther. J., 3:4-20, 2010,
% doi:10.2174/1876536X01003010004. J.-F. Cardoso and A. Souloumiac, "Blind beamforming for
% non-Gaussian signals," IEE Proc. F, 140(6):362-370, 1993, doi:10.1049/ip-f-2.1993.0054. G. B. Moody,
% W. E. Muldrow and R. G. Mark, "A noise stress test for arrhythmia detectors," Computers in
% Cardiology, 11:381-384, 1984 (https://physionet.org/content/nstdb/1.0.0/).

clear
close all
clc

%% Maternal and fetal dipole models
% The maternal heart rate is 1 Hz (60 bpm) and the fetal heart rate 2.4 Hz (144 bpm). The function
% `mixture_and_ica` scales the maternal ECG and the noises to the requested power ratios (dB,
% relative to the power of the fetal ECG over all channels), runs JADE, ranks the ICs by the
% residual e of their least-squares fit by the true fetal dipole (the ICs have unit variance: e
% close to 0 for a fetal IC, about 1 for an IC unrelated to the fetus, above 1 when the IC also has a
% nonzero mean), and rebuilds the fetal ECG of the channels from the k best-ranked ICs,
% k = 1, ..., channels. The ICs with e < `e_fetal` = 0.5 (at least half explained by the fetal
% dipole) are called fetal ICs and drawn in red.
e_fetal = 0.5; % fit residual below which an IC is called fetal (drawn in red)
% maternal and fetal dipole (VCG) models
F_m = 1.001; % maternal heart rate (Hz)
teta0_m = pi/3.1;
tetai_m.x  = [-1.09  -0.83   -0.19     -.07  0 .06        0.22    1.2 1.42 1.68];
alphai_m.x = [0.03   .08    -0.13    .85 1.11 .75     0.06   0.1  0.17 0.39];
bi_m.x     = [0.0906    0.1057    0.0453    0.0378    0.0332    0.0302    0.0378    0.6040 0.3020    0.1812];
tetai_m.y  = [-1.1  -0.9 -0.76       -0.11   -.01       0.065  0.8      1.58];
alphai_m.y = [0.035 0.015 -0.019     0.32    .51     -0.32    0.04   0.08];
bi_m.y     = [0.07  .07  0.04        0.055    0.037    0.0604  0.450  0.3];
tetai_m.z  = [-1.1  -0.93 -0.7      -.4     -0.15    .095    1.05 1.25 1.55];
alphai_m.z = [-0.03 -0.14 -0.035    .045     -0.4    .46    -.12 -.2 -.35];
bi_m.z     = [.03  .12  .04         .4    .045       .05    .8 .4 .2];
F_f = 2.4; % fetal heart rate (Hz)
teta0_f = -pi/2;
tetai_f.x  = [-0.7    -0.17    0       0.18     1.4];
alphai_f.x = [0.07     -0.11   1.3     0.07   0.275];
bi_f.x     = [.1       .03     .045     0.02    0.3];
tetai_f.y  = [-0.9     -0.08   0       0.05        1.3];
alphai_f.y = [0.04     0.3     .45     -0.35       0.05];
bi_f.y     = [.1       .05      .03    .04         .3];
tetai_f.z  = [-0.8      -.3     -0.1        .06     1.35];
alphai_f.z = [-0.14    .03     -0.4        .46     -0.1];
bi_f.z     = [.1       .4      .03         .03     .3];
w = [1, 1, 1]; % weights of the baseline wander, electrode movement and muscle artifact noises

%% Scenario 1: real noise
% 8 channels; the fetal ECG is 10 dB below the maternal ECG (SIR -10 dB) and 30 dB above the real
% noise (SNR 30 dB); the minimum angle between the maternal and fetal subspaces is 5 degrees.
% Scenario 1
fs = 500; N = 10000; dim = 8;
noise = zeros(dim, N);
for i = 1 : dim
    noise(i,:) = biosignal_noise_gen(5, 1, 0, N, fs, w, mod(i, 8)*1000);
end
noise = diag(rand(dim, 1))*noise;
DIP_m = vcg_gen_direct_sum(N, fs, F_m, alphai_m, bi_m, tetai_m, teta0_m);
DIP_f = vcg_gen_direct_sum(N, fs, F_f, alphai_f, bi_f, tetai_f, teta0_f);
[A, B] = random_mat_max_col_space_ang(5, dim, 3, 0);
[x1, xm1, xf1, xn1, s1, I1, e1, MSE1] = mixture_and_ica(A, B, DIP_m, DIP_f, {noise}, [-10, 30]);
fs1 = fs;

%% The mixtures
% The 8 channels of scenario 1, first 5 s.
%
% What to look for: the maternal beats (one per second, with wide T waves) and the narrow fetal QRS
% complexes (2.4 per second), visible in every channel at this SIR.
plot_multichannel_data(x1, 8, 'b', fs1, 'Scenario 1: the 8 mixtures (a.u.) are dominated by the maternal ECG', [0 5]);

% *The maternal ECG is 10 dB stronger than the fetal ECG over all channels, mostly through its wide
% QRS complexes and T waves; the fetal QRS complexes are narrow spikes of comparable height.*
%
%% What one channel is made of
% The channel with the largest fetal-to-maternal power ratio, over 3 s: the mixture and its three
% parts (maternal ECG, fetal ECG, noise), which are known in a simulation.
%
% What to look for: the fetal beats (red) ride on the maternal ECG (blue); where a fetal and a
% maternal beat coincide the mixture is their sum; the noise (gray) is small
% (30 dB below the fetal ECG).
[~, ch] = max(sum(xf1.^2, 2)./sum(xm1.^2, 2));
sir_ch = 10*log10(sum(xf1(ch, :).^2)/sum(xm1(ch, :).^2));
fprintf('channel %d: fetal-to-maternal power ratio %.1f dB\n', ch, sir_ch);
t1 = (0 : N-1)/fs1;
win = t1 <= 3;
figure('Position', [50 50 1400 450]);
plot(t1(win), x1(ch, win), 'k', 'LineWidth', 2.2); hold on
plot(t1(win), xm1(ch, win), 'b', 'LineWidth', 1);
plot(t1(win), xf1(ch, win), 'r', 'LineWidth', 1);
plot(t1(win), xn1(ch, win), 'Color', [0.5 0.5 0.5], 'LineWidth', 1);
xlim([0 3]);
xlabel('Time (s)');
ylabel('amplitude (a.u.)');
grid on
legend('mixture', 'maternal ECG', 'fetal ECG', 'noise', 'Location', 'northeastoutside');
title(sprintf('Scenario 1, channel %d: the mixture is the sum of the maternal ECG, the fetal ECG and the noise', ch));

% *In a simulation the ground truth is known, which is what makes these mixtures useful to benchmark
% fetal ECG extraction: any estimate can be compared with the red trace.*
%
%% The independent components, ranked by their similarity to the fetal dipole
% The 8 ICs of scenario 1 over 2 s, sorted by the residual e of their fit by the true fetal dipole
% (rank 1: the most fetal-like, e on the right); the fetal ICs (e < 0.5) are in red. The sign and
% scale of an IC are arbitrary.
%
% What to look for: two or three fetal ICs (the fetal dipole has three dimensions, but its weakest
% one may be spread over several ICs) with the fetal beats (2.4 per second) and no maternal beat; the
% gray ICs are maternal (one beat per second) or noise.
fprintf('scenario 1: e of the ranked ICs: %s\n', sprintf('%.3f ', e1(I1)));
plot_ranked_ics(s1, I1, e1, e_fetal, fs1, [0 2], 'Scenario 1, ranked ICs');

% *ICA has gathered the fetal ECG in a few ICs, without the maternal beats; the remaining ICs are
% maternal or noise.*
%
%% Scenario 2: structured noise
% 8 channels; the fetal ECG (a modified fetal dipole, with weaker x and z coordinates) is 30 dB below
% the maternal ECG (SIR -30 dB), 20 dB below a structured noise made of three real noise sources
% (baseline wander, electrode movement, muscle artifacts) mixed into the 8 channels (SNR -20 dB), and
% 5 dB above a white noise (SNR 5 dB) independent in each channel.
% Scenario 2
fs = 400; N = 4000;
alphai_f2 = alphai_f;
alphai_f2.x(5) = 0.03;
alphai_f2.z([1 5]) = -0.01;
v = zeros(3, N);
v(1,:) = biosignal_noise_gen(5, 1, 0, N, fs, [1, 0, 0], 1);
v(2,:) = biosignal_noise_gen(5, 1, 0, N, fs, [0, 1, 0], 1);
v(3,:) = biosignal_noise_gen(5, 1, 0, N, fs, [0, 0, 1], 1);
noise = randn(dim, 3)*v;
noise2 = randn(dim, N);
DIP_m = vcg_gen_direct_sum(N, fs, F_m, alphai_m, bi_m, tetai_m, teta0_m);
DIP_f = vcg_gen_direct_sum(N, fs, F_f, alphai_f2, bi_f, tetai_f, teta0_f);
A = [];
while isempty(A)
    [A, B] = random_mat_max_col_space_ang(10, dim, 3, 0);
end
[x2, xm2, xf2, xn2, s2, I2, e2, MSE2] = mixture_and_ica(A, B, DIP_m, DIP_f, {noise, noise2}, [-30, -20, 5]);
fs2 = fs;

%% The noise sources and the mixtures
% The three real noise sources (unit power, before mixing) and the 8 mixtures, first 5 s.
%
% What to look for: the slow baseline wander, the electrode movement and the broadband muscle
% artifact; in the mixtures the maternal ECG and the noise, but no visible fetal beat.
plot_multichannel_data(v, 3, 'm', fs2, 'Scenario 2: the three real noise sources (a.u.): baseline wander, electrode movement, muscle artifact', [0 5]);
plot_multichannel_data(x2, 8, 'b', fs2, 'Scenario 2: the 8 mixtures (a.u.): maternal ECG and noise, the fetal ECG is 30 dB below', [0 5]);

% *The fetal ECG cannot be seen in any channel: it is 1000 times weaker than the maternal ECG in
% power.*
%
%% The independent components
% The 8 ICs of scenario 2 over 2 s, ranked as in scenario 1.
%
% What to look for: no fetal IC (no red trace): e is close to 1 for all ICs; the best-ranked IC at
% most shows faint fetal spikes buried in white noise, the others are maternal or noise.
fprintf('scenario 2: e of the ranked ICs: %s\n', sprintf('%.3f ', e2(I2)));
plot_ranked_ics(s2, I2, e2, e_fetal, fs2, [0 2], 'Scenario 2, ranked ICs');

% *ICA fails in scenario 2: the fetal ECG is spread over ICs dominated by the white noise.*
%
%% Why scenario 2 fails: the white noise
% The same scenario 2 (same mixing matrices and noise records), with the white noise at increasing
% SNRs (5 to 40 dB, relative to the fetal ECG) and without it; the smallest MSE over k for each.
%
% What to look for: the smallest MSE goes below 1 once the white noise is 10 to 15 dB or more below
% the fetal ECG, and approaches its value without white noise (about 0.3) at 35-40 dB; without the
% white noise, neither the maternal ECG 30 dB above the fetal ECG nor the structured noise 20 dB above
% it prevents a partial separation.
snr_white = [5 10 15 20 25 30 35 40];
min_mse = zeros(size(snr_white));
for k = 1 : length(snr_white)
    [~, ~, ~, ~, ~, ~, ~, m] = mixture_and_ica(A, B, DIP_m, DIP_f, {noise, noise2}, [-30, -20, snr_white(k)]);
    min_mse(k) = min(m);
end
[~, ~, ~, ~, ~, ~, ~, m] = mixture_and_ica(A, B, DIP_m, DIP_f, {noise}, [-30, -20]);
min_mse_no_white = min(m);
fprintf('scenario 2, white-noise SNR (dB): %s\n  min MSE over k: %s\n  without the white noise: %.3f\n', ...
    sprintf('%d ', snr_white), sprintf('%.3f ', min_mse), min_mse_no_white);
figure('Position', [50 50 1000 450]);
semilogy(snr_white, min_mse, 'ko-'); hold on
yline(min_mse_no_white, 'g--');
yline(1, 'r:');
xlabel('SNR of the white noise relative to the fetal ECG (dB)');
ylabel('smallest normalized MSE over k');
grid on
legend('with white noise', 'without white noise', 'MSE = 1 (zero estimate)', 'Location', 'northeastoutside');
title('Scenario 2: the white noise, not the maternal ECG, defeats ICA');

% *ICA (JADE) assumes as many sources as channels and no additive noise; the white noise, independent
% in all 8 channels, breaks this model, and at the level of scenario 2 (5 dB) the weak fetal ECG is
% lost in it. Scenario 2 is kept as a failure case; its fetal ECG is recoverable only with a much
% smaller white noise. Even then the smallest MSE (about 0.3) is far from that of scenario 1.*
%
%% Scenario 3: the parameter sets of the ECG parameters dataset
% 10 channels; maternal and fetal dipoles from `datasets/ecg-parameters-dataset`; the fetal ECG is
% 10 dB below the maternal ECG and 20 dB below the real noise (SNR -20 dB); minimum angle of 40
% degrees between the maternal and fetal subspaces. ICA is applied to the raw mixtures and to the
% highpass filtered mixtures (a zero-phase lowpass at 0.7 Hz subtracted, which removes the baseline
% wander); the ICs of the highpass mixtures are ranked against the highpass filtered fetal dipole.
% Scenario 3: the VCG parameter sets of datasets/ecg-parameters-dataset
fs = 500; N = 10000; dim = 10;
% the x, y and z dipole models of datasets/ecg-parameters-dataset/synthetic-params
params_m = load('params_02000.mat'); % maternal VCG
params_f = load('params_02001.mat'); % fetal VCG
axes_ = {'x', 'y', 'z'};
for k = 1 : 3
    am.(axes_{k}) = params_m.params{k}.a; bm.(axes_{k}) = params_m.params{k}.b; tm.(axes_{k}) = params_m.params{k}.theta;
    af.(axes_{k}) = params_f.params{k}.a; bf.(axes_{k}) = params_f.params{k}.b; tf.(axes_{k}) = params_f.params{k}.theta;
end
noise = zeros(dim, N);
for i = 1 : dim
    noise(i,:) = biosignal_noise_gen(5, 1, 0, N, fs, w, mod(i, 8)*1000);
end
noise = diag(rand(dim, 1))*noise;
DIP_m = vcg_gen_direct_sum(N, fs, F_m, am, bm, tm, pi/3.1);
DIP_f = vcg_gen_direct_sum(N, fs, F_f, af, bf, tf, pi/3.1);
[A, B] = random_mat_max_col_space_ang(40, dim, 3, 1);
[x3, xm3, xf3, xn3, s3, I3, e3, MSE3] = mixture_and_ica(A, B, DIP_m, DIP_f, {noise}, [-10, -20]);
fs3 = fs;
y3 = x3 - lp_filter_zero_phase(x3, .7/fs3);
ref3 = [DIP_f.x ; DIP_f.y ; DIP_f.z];
[s3_highpass, I3h, e3h, MSE3h] = ica_rank(y3, xf3 - lp_filter_zero_phase(xf3, .7/fs3), ...
    ref3 - lp_filter_zero_phase(ref3, .7/fs3));

%% The mixtures and the independent components
% The 10 mixtures (first 5 s), and the ranked ICs of the raw and of the highpass mixtures (2 s).
%
% What to look for: the noise dominates the raw mixtures (fetal and maternal beats are barely
% visible); the best-ranked ICs show the fetal QRS complexes, with a smaller residual e (less noise)
% after the highpass filter; how many of them pass `e_fetal` depends on the realization (see the
% titles).
plot_multichannel_data(x3, 10, 'b', fs3, 'Scenario 3: the 10 mixtures (a.u.) are dominated by the noise', [0 5]);
fprintf('scenario 3: e of the ranked ICs, raw: %s\n  highpass: %s\n', sprintf('%.3f ', e3(I3)), sprintf('%.3f ', e3h(I3h)));
plot_ranked_ics(s3, I3, e3, e_fetal, fs3, [0 2], 'Scenario 3, ranked ICs of the raw mixtures');
plot_ranked_ics(s3_highpass, I3h, e3h, e_fetal, fs3, [0 2], 'Scenario 3, ranked ICs of the highpass mixtures');

% *The noise of scenario 3 is 20 dB above the fetal ECG and different in each of the 10 channels
% (10 noise sources plus 6 cardiac ones in 10 channels: more sources than channels), so whether ICA
% isolates the fetal ECG depends on the random mixing matrices and noise gains. Removing the baseline
% wander before ICA lowers the noise and gives cleaner fetal ICs; the MSE below tells how much of the
% fetal ECG they hold.*
%
%% Results: the MSE of the rebuilt fetal ECG versus the number of ICs
% The normalized MSE of the fetal ECG rebuilt from the k best-ranked ICs, k = 1, ..., channels, for
% the four separations (log scale); the dotted line marks k = 3 (the dimension of the fetal dipole)
% and the dashed line MSE = 1 (the MSE of a zero estimate).
%
% What to look for: scenario 1 drops to its minimum around k = 3 (possibly a plateau over a few k)
% and then rises: each further IC adds a maternal or noise component to the estimate, and with all
% k = 8 ICs the "estimate" is the whole mixture, whose MSE is the power of the maternal ECG plus the
% noise relative to the fetal ECG (10^(10/10) + 10^(-30/10), about 10). Scenario 2 stays above 1 for every k; scenario 3 depends on
% the realization, and its highpass curve lies below its raw curve.
names = {'scenario 1', 'scenario 2', 'scenario 3, raw', 'scenario 3, highpass'};
MSEs = {MSE1, MSE2, MSE3, MSE3h};
for k = 1 : 4
    [mmin, kmin] = min(MSEs{k});
    fprintf('%s: MSE = %s, minimum %.3f at k = %d\n', names{k}, sprintf('%.3f ', MSEs{k}), mmin, kmin);
end
figure('Position', [50 50 1200 500]);
styles = {'bo-', 'rs-', 'g^-', 'mv--'};
lbls = {'scenario 1 (8 channels, SIR -10 dB)', 'scenario 2 (8 channels, SIR -30 dB)', ...
    'scenario 3, raw (10 channels)', 'scenario 3, highpass (10 channels)'};
for k = 1 : 4
    semilogy(1 : length(MSEs{k}), MSEs{k}, styles{k}); hold on
end
xline(3, 'k:');
yline(1, 'k--');
xlabel('number k of best-ranked ICs used');
ylabel('normalized MSE of the rebuilt fetal ECG');
grid on
legend([lbls, {'k = 3 (fetal dipole dimension)', 'MSE = 1 (zero estimate)'}], 'Location', 'northeastoutside');
[m1min, k1min] = min(MSE1);
title(sprintf('Scenario 1 rebuilds the fetal ECG best (minimum MSE %.3f at k = %d); scenario 2 never goes below 1', m1min, k1min));

% *The MSE curve is a direct measure of how well ICA isolated the fetal subspace: a clear minimum
% below 1 near k = 3 (scenario 1) means a few ICs hold the fetal ECG and little else; a curve at or
% above 1 (scenario 2) means the separation failed, which a fetal ECG extraction method must
% then solve by other means (e.g. maternal ECG cancellation before ICA, or more channels).*
%

function [s0, I, e, MSE] = ica_rank(x, xf, ref)
% JADE of the mixture x; the ICs ranked by the residual e of their
% least-squares fit by the reference dipole ref (most fetal-like first),
% and the normalized MSE of the fetal part xf of the channels rebuilt from
% the k best-ranked ICs (k = 1, ..., channels)
W = jade_r(x);
Ainv = pinv(W);
s0 = W*x;
wopt = (s0*ref')*pinv(ref*ref');
e = mean((s0 - wopt*ref).^2, 2);
[~, I] = sort(e);
MSE = zeros(size(x, 1), 1);
for k = 1 : size(x, 1)
    y = Ainv(:, I(1:k))*s0(I(1:k), :);
    MSE(k) = sum(sum((xf - y).^2))/sum(sum(xf.^2));
end
end

function [x, xm, xf, xn, s0, I, e, MSE] = mixture_and_ica(A, B, DIP_m, DIP_f, noises, ratios)
% The mixture at the given SIR and SNRs (dB, relative to the fetal power),
% its maternal, fetal and noise parts, and the outputs of ica_rank
xm = A*[DIP_m.x ; DIP_m.y ; DIP_m.z];
xf = B*[DIP_f.x ; DIP_f.y ; DIP_f.z];
ref = [DIP_f.x ; DIP_f.y ; DIP_f.z];
xfpower = sum(xf(:).^2);
xm = sqrt(xfpower/sum(xm(:).^2)/10^(ratios(1)/10))*xm;
xn = zeros(size(xf));
for k = 1 : length(noises)
    xn = xn + sqrt(xfpower/sum(noises{k}(:).^2)/10^(ratios(k+1)/10))*noises{k};
end
x = xm + xf + xn;
[s0, I, e, MSE] = ica_rank(x, xf, ref);
end

function plot_ranked_ics(s, I, e, e_max, fs, tw, ttl)
% The ICs s in the order I (most fetal-like first) over the time window tw
% (s); the ICs with a fit residual e < e_max (the fetal ICs) in red, the
% others in gray; each panel labelled with its rank, IC number and e; the
% number of fetal ICs is added to the title
t = (0 : size(s, 2)-1)/fs;
keep = t >= tw(1) & t <= tw(2);
n = length(I);
figure('Position', [50 50 1400 130*n + 100]);
tl = tiledlayout(n, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for r = 1 : n
    i = I(r);
    ax = nexttile;
    if e(i) < e_max
        c = 'r';
    else
        c = [0.45 0.45 0.45];
    end
    plot(t(keep), s(i, keep), 'Color', c, 'LineWidth', 1);
    xlim(tw);
    grid on
    ylabel(sprintf('rank %d\nIC %d', r, i), 'Rotation', 0, 'HorizontalAlignment', 'right', 'FontSize', 9);
    text(1.005, 0.5, sprintf('e = %.2f', e(i)), 'Units', 'normalized', 'FontSize', 9);
    if r < n
        set(ax, 'XTickLabel', []);
    end
end
xlabel(tl, 'Time (s)');
title(tl, sprintf('%s: %d fetal IC(s) in red (e < %g)', ttl, sum(e < e_max), e_max));
end
