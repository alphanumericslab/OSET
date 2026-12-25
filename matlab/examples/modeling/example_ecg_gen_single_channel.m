% example_ecg_gen_single_channel - Single-channel synthetic ECG from a
%   Gaussian mixture model over a shifted ECG phase.
%
% Revision History:
%   2006: First release (Open Source ECG Toolbox, version 1.0)
%   2026: Narrated example: the phase and its shift, the five kernels drawn
%       separately, and the effect of the T-wave amplitude. Python twin:
%       python/examples/modeling/example_ecg_gen_single_channel.py
%   2026: Renamed from test_ecg_gen_single_channel (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2006
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Single-channel synthetic ECG from a Gaussian mixture model over a shifted ECG phase
% The simplest synthetic ECG: a sum of Gaussian kernels in the cardiac phase domain,
% $s(\theta) = \sum_i \alpha_i \exp(-(\theta - \theta_i)^2 / 2b_i^2)$, evaluated along a phase signal
% (`ecg_gen_gmm`); this is the morphology part of the dynamical ECG model of McSharry et al. (2003).
% The phase is built from an impulse train at 1 Hz (`phase_calculator`) and shifted by $\pi$
% (`phase_shifter`), and five kernels model the P, Q, R, S and T waves (amplitudes $\alpha_i$ in mV,
% widths $b_i$ and centres $\theta_i$ in radians).
%
% What to look for: each kernel produces one wave of the ECG; a kernel that overlaps a larger one
% (here Q under R) only reshapes it; the phase shift moves the beats in time; changing one amplitude
% changes one wave only.
%
% Reference: P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for
% generating synthetic electrocardiogram signals," IEEE Trans. Biomed. Eng., 50(3):289-294, 2003,
% doi:10.1109/TBME.2003.808805.

clc
clear
close all
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741];

%% Phase
% A 3-s phase signal at 1000 Hz: an impulse train at 1 Hz, starting at the 10th sample, gives a
% phase that is 0 at each impulse (`phase_calculator`). `phase_shifter` adds $\pi$ and wraps the
% result to $[-\pi, \pi)$, so the shifted phase is 0 half a cycle after each impulse: the R wave,
% whose kernel is centred at $\theta = 0$, falls at about 0.5, 1.5 and 2.5 s instead of on the
% impulses. A shift of $\pi$ places whole beats in the middle of the window, with the phase wrap
% (the cut between two beats) in the diastole.
N = 3000;
fs = 1000;
t = (0 : N-1) / fs;
f = 1; % impulse-train frequency (Hz)

peaks = zeros(1, N);
peaks(10 : round(fs/f) : N) = 1;
phase = phase_calculator(peaks);
teta = pi; % phase shift (rad)
pphase = phase_shifter(phase, teta);
r_samples = find(pphase(1:end-1) < 0 & pphase(2:end) >= 0) + 1; % upward zero crossings of pphase
fprintf('impulses at %s s; shifted phase 0 at %s s\n', mat2str(t(peaks == 1)), mat2str(round(t(r_samples), 3)));

% What to look for: the original phase (blue) is 0 at the impulses (black dotted lines); the shifted
% phase (red) is 0 half a cycle later (red dots), where the R waves will be.
figure('Units', 'inches', 'Position', [1 1 14 3.5]);
h1 = plot([t(peaks == 1); t(peaks == 1)], [-pi; pi]*ones(1, sum(peaks)), 'k:', 'LineWidth', 2); hold on;
h2 = plot(t, phase, 'b', 'LineWidth', 1);
h3 = plot(t, pphase, 'r', 'LineWidth', 1.5);
h4 = plot(t(r_samples), pphase(r_samples), 'ro', 'MarkerFaceColor', 'r');
xlabel('Time (s)'); ylabel('Phase (rad)');
yticks([-pi 0 pi]); yticklabels({'-pi', '0', 'pi'});
title('A shift of pi moves the phase origin, and so the R waves, half a cycle later');
xlim([0 t(end)]); grid on;
legend([h1(1) h2 h3 h4], {'impulses (phase 0)', 'phase', 'phase shifted by pi', 'shifted phase = 0 (R waves)'}, 'Location', 'eastoutside');

%% Gaussian kernels
% Five kernels, example inputs: P at -90 degrees, Q at -10, R at 0, S at 15 and T at 100 (one beat
% is 360 degrees, so at 1 Hz one degree is 2.8 ms).
names = {'P', 'Q', 'R', 'S', 'T'};
alphai = [0.1 -0.2 1 -0.3 0.05]; % mV
bi = [0.3 0.2 0.2 0.2 0.5]; % rad
tetai = pi*[-90 -10 0 15 100]/180; % rad
theta_grid = linspace(-pi, pi, 1001);
fprintf('%-5s %10s %8s %11s\n', 'wave', 'alpha (mV)', 'b (rad)', 'theta (rad)');
for k = 1 : 5
    fprintf('%-5s %10.2f %8.2f %11.3f\n', names{k}, alphai(k), bi(k), tetai(k));
end

% What to look for: each kernel (dashed) is one wave; their sum (thick grey) is the beat. The Q kernel
% is as wide as the R kernel and centred only 0.17 rad before it, so the Q wave does not show as a
% separate dip: it only lowers the left flank of the R wave. The S kernel, deeper and further from
% R, does show. Narrower Q and R kernels (smaller $b$) would separate them.
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
plot(theta_grid, ecg_gen_gmm(theta_grid, 0, alphai, bi, tetai), 'Color', [0.6 0.6 0.6], 'LineWidth', 4); hold on;
lbl = {'sum: one beat'};
for k = 1 : 5
    plot(theta_grid, ecg_gen_gmm(theta_grid, 0, alphai(k), bi(k), tetai(k)), '--', 'Color', line_colors(k, :), 'LineWidth', 1.5);
    lbl{end+1} = ['kernel ', names{k}]; %#ok<SAGROW>
    text(tetai(k), alphai(k) + 0.04*sign(alphai(k)), names{k}, 'HorizontalAlignment', 'center');
end
xlabel('Cardiac phase (rad)'); ylabel('Amplitude (mV)');
title('Each Gaussian kernel shapes one wave; the Q kernel is hidden under the R kernel');
xlim([-pi pi]); ylim([-0.4 1.15]); grid on;
legend(lbl, 'Location', 'eastoutside');

%% The synthetic ECG
% The sum of the kernels evaluated along the shifted phase.
ecg = ecg_gen_gmm(pphase, 0, alphai, bi, tetai);
fprintf('R-wave peak %.2f mV (R kernel amplitude %.2f mV)\n', max(ecg(r_samples)), alphai(3));

% What to look for: three identical beats, with the R waves at the zeros of the shifted phase
% (red dots) and the beat boundaries (the phase wrap) on the impulses. The R waves peak at about
% 0.74 mV, not at the 1 mV of the R kernel: the overlapping negative Q and S kernels subtract from it.
figure('Units', 'inches', 'Position', [1 1 14 3.5]);
h1 = plot(t, ecg, 'k', 'LineWidth', 1.5); hold on;
h2 = plot(t(r_samples), ecg(r_samples), 'ro', 'MarkerFaceColor', 'r');
h3 = plot([t(peaks == 1); t(peaks == 1)], [-0.4; 1.1]*ones(1, sum(peaks)), ':', 'Color', [0.5 0.5 0.5]);
xlabel('Time (s)'); ylabel('Amplitude (mV)');
title('Synthetic ECG: one beat per cycle, R waves half a cycle after the impulses');
xlim([0 t(end)]); grid on;
legend([h1 h2 h3(1)], {'synthetic ECG', 'R waves (shifted phase = 0)', 'impulses (phase wrap)'}, 'Location', 'eastoutside');

%% Changing one kernel
% The T-wave amplitude (the last kernel) is raised from 0.05 to 0.3 mV; the other parameters are
% unchanged.
alphai_t = alphai;
alphai_t(5) = 0.3; % mV
ecg_t = ecg_gen_gmm(pphase, 0, alphai_t, bi, tetai);

% What to look for: on one beat, the T wave grows; the P wave and the QRS complex are the same in
% both traces (the wide T kernel also lifts the end of the S wave a little).
figure('Units', 'inches', 'Position', [1 1 14 4]);
plot(t, ecg, 'k', 'LineWidth', 1.5); hold on;
plot(t, ecg_t, 'r--', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('Amplitude (mV)');
title('Changing one kernel amplitude changes one wave: the T wave');
xlim(t(r_samples(1)) + [-0.45 0.5]); grid on;
legend({'T amplitude 0.05 mV', 'T amplitude 0.3 mV'}, 'Location', 'eastoutside');

% Try changing a centre $\theta_i$ (it moves a wave in time) or a width $b_i$ (it widens or narrows
% a wave), or a phase shift other than pi.
