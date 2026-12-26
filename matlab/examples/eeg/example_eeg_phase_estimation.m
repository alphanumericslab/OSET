% example_eeg_phase_estimation - Accuracy of the three EEG phase estimators of
%   OSET (conventional, zero-pole perturbation Z-PPP and transfer function
%   perturbation TFP): a synthetic alpha rhythm with a known phase, the
%   phase and frequency errors versus the SNR, and the agreement of the
%   estimators on a real EEG (Bonn database, set Z).
%
% Revision History:
%   2017: First release (Test_Phase_Ex_Trad, Test_Phase_Ex_ZPPP and
%       Test_Phase_Ex_TFP of the EEG phase analysis toolbox)
%   2026: The three legacy scripts are one example (snake_case) on the
%       sample record eeg_0002 (legacy Z001.txt). The Trad filters use
%       a 4 Hz stop band (WS = 4, which keeps the filters short); ZPPP uses 20
%       perturbations (100 in the legacy script).
%       Python twin: python/examples/eeg/example_eeg_phase_estimation.py
%   2026: Rewritten as a comparison of the estimators: a synthetic rhythm
%       with a known phase (error time courses, distributions, error versus
%       SNR, in and out of the low-amplitude epochs) and the agreement of
%       the estimators on the real EEG; the three estimators keep the same
%       band (WS = 2 Hz; TFP bandwidth 12 Hz null-to-null); the references
%       are cited in full.
%   2026: Renamed from test_eeg_phase_estimation (the test_ prefix is reserved for the unit tests).
%
% Esmaeil Seraj and Reza Sameni, 2017
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% The instantaneous phase of an EEG rhythm is the angle of the analytic signal
% $x_a(t) = x(t) + j\mathcal{H}\{x(t)\}$ ($\mathcal{H}$: Hilbert transform) of the rhythm after a
% narrowband filter. The angle is well defined only where the instantaneous envelope $|x_a(t)|$ is
% large compared with the background activity that passes the filter: in the low-amplitude analytic
% signal (LAAS) epochs, a small perturbation moves $x_a(t)$ around the origin and the phase jumps
% [1, 2]. OSET provides three estimators (the EEG phase analysis toolbox of Seraj and Sameni):
%
% * `phase_est_trad`, the conventional estimator: one linear-phase FIR filter per 1-Hz band and the
%   analytic signal of each band;
% * `phase_est_zppp`, zero-pole perturbation (Z-PPP) [1]: the phase is averaged over an ensemble of
%   zero-phase elliptic IIR filters whose zeros and poles are slightly and randomly perturbed;
% * `phase_est_tfp`, transfer function perturbation (TFP) [2]: the phase is averaged over band-pass
%   filters with randomly perturbed center frequency and bandwidth, with a tiny narrowband dither.
%
% The perturbation methods treat the phase as a Monte Carlo estimate: a phase value that changes
% with an imperceptible change of the filter is not a property of the EEG.
%
% This example measures the accuracy of the three estimators on a synthetic alpha rhythm whose
% phase is known (the error at every sample, its distribution and its dependence on the SNR), then
% compares them on a real EEG, where the true phase is unknown.
%
% What to look for: all three estimators follow the true phase where the envelope is large, and
% their errors concentrate in the LAAS epochs. Z-PPP gives the most accurate instantaneous
% frequency at every SNR, but its averaged phase can keep an offset of a fraction of a cycle after a
% LAAS epoch (Figure 2); with its default (very small) perturbations, TFP is close to the
% conventional estimator. On the real EEG, the frequencies of the three estimators agree where the
% envelope is large. Try fewer perturbed filters (`pertnum`) or a narrower band (`WS`, `bw`).
%
% References:
%
% 1. E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
%    brain-computer interface systems," Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017.
%    https://doi.org/10.1088/1361-6579/aa5bba
% 2. R. Sameni and E. Seraj, "A robust statistical framework for instantaneous electroencephalogram
%    phase and frequency estimation and analysis," Physiological Measurement, vol. 38, no. 12,
%    pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1

clear
close all
clc

%% A synthetic alpha rhythm with a known phase
% 40 s at 173.61 Hz (the sampling rate of the Bonn EEG used below). The rhythm has a frequency
% that drifts slowly around 10 Hz ($\pm$0.3 Hz, inside the passband of the filters) and an envelope
% between 2 and 20 µV with a period of about 8.3 s, so that it has a LAAS epoch every 8.3 s. The
% true phase is the integral of the frequency. The background is white noise (uniform, `rand`, identical in
% MATLAB and Python), scaled to a given SNR: the power of the rhythm over the power of the noise in
% the whole band 0-86.8 Hz. The narrowband filters keep about 2 Hz of the noise band, so the SNR
% inside the band is about 16 dB higher.
fs = 173.61;                         % sampling frequency (Hz), as the Bonn EEG
T = 40.0;                            % duration (s)
t = (0 : round(T*fs) - 1)/fs;
f_true = 10 + 0.3*sin(2*pi*0.05*t);  % instantaneous frequency (Hz)
phi_true = 2*pi*cumsum(f_true)/fs;   % true phase (rad)
env_true = 11 + 9*cos(2*pi*0.12*t);  % envelope (uV): 2 to 20 uV
alpha = env_true.*cos(phi_true);     % the rhythm (uV)
rng(0);
noise = rand(1, length(t)) - 0.5;
noise = noise/std(noise);            % unit-variance white noise

%% The three estimators at 10 Hz
% The three estimators keep about the same band, 10 $\pm$ 1 to 1.3 Hz at -3 dB:
% `phase_est_trad` and `phase_est_zppp` with a stopband edge `WS` = 2 Hz (passband edge 10 $\pm$ 1 Hz,
% stopband beyond 10 $\pm$ 2 Hz; row 10 of their outputs is the 10 Hz band), and `phase_est_tfp`
% with `bw` = 12 Hz. The bandwidth of `phase_est_tfp` is the null-to-null width of its cascade of
% six moving averages (`bp_filter_complex_ma`), whose -3 dB band is only about a tenth of it: a
% 2 Hz bandwidth would keep 10 $\pm$ 0.2 Hz and attenuate the frequency drift of the rhythm. Z-PPP
% and TFP average 20 perturbed filters (more filters give smoother averages and take longer). The
% phase error is wrapped to $(-\pi, \pi]$; the first and last 5 s, affected by the filter
% transients and edge effects (the FIR filter of `phase_est_trad` is about 470 taps, 2.7 s, long),
% are excluded from the statistics. The circular mean of an error $\epsilon$ is
% $\arg \overline{e^{j\epsilon}}$, and its circular standard deviation
% $\sqrt{-2 \ln |\overline{e^{j\epsilon}}|}$ (rad).
f0 = 10; WS = 2.0; bw = 12.0; pertnum = 20; % band, stopband edge, TFP null-to-null bandwidth (Hz); filters
guard = 5.0;                         % filter transients excluded at each end (s)
keep = t >= guard & t <= T - guard;  % steady state
methods = {'Trad', 'Z-PPP', 'TFP'};
colors = [0.85 0.43 0.07; 0.12 0.47 0.71; 0.17 0.63 0.17];

snr0 = 0.0;                          % SNR of the detailed analysis (dB)
x = noisy(alpha, noise, snr0);
ph = estimate(x, fs, f0, WS, bw, pertnum, 1);
err = wrap(ph - phi_true);           % phase errors (rad), rows: methods
err_trad = err(1, :); err_zppp = err(2, :); err_tfp = err(3, :);
fprintf('SNR = %g dB (whole band); circular mean and SD of the phase error over %g s:\n', snr0, T - 2*guard);
for k = 1 : 3
    [m, sd] = circ_mean_sd(err(k, keep));
    fprintf('  %-5s: mean %+.3f rad, SD %.3f rad\n', methods{k}, m, sd);
end

%% Figure 1: the estimated phases and frequencies around a LAAS epoch
% Four seconds around the envelope minimum at t = 12.5 s: the noisy signal with the rhythm and its
% envelope (top); the phase relative to the 10 Hz carrier, $\phi(t) - 2\pi f_0 t$ wrapped, which
% shows the slow phase variations that the 40 cycles of the raw phase would hide (middle); and the
% instantaneous frequency, the derivative of the phase (bottom). Where the envelope is large the
% estimates follow the truth. Around the envelope minimum the conventional estimate slips by a
% fraction of a cycle and its frequency has a large spike; the averaged estimates have a smaller
% frequency excursion, but their phase can keep an offset after the epoch (Figure 2).
win = t >= 10.5 & t <= 14.5;
carrier = 2*pi*f0*t;
IF = diff(ph, 1, 2)*fs/(2*pi);       % instantaneous frequency (Hz) of each estimate
t_if = t(2:end);
figure('Units', 'inches', 'Position', [1 1 14 7.8]);
tiledlayout(3, 1, 'TileSpacing', 'compact');
ax1 = nexttile; hold on
plot(t(win), x(win), 'Color', [0.7 0.7 0.7]);
plot(t(win), alpha(win), 'k');
plot(t(win), env_true(win), 'r--');
ylabel('Amplitude (\muV)');
title(sprintf('Synthetic 10 Hz rhythm in white noise (SNR %g dB): the envelope minimum is a LAAS epoch', snr0));
legend('EEG = rhythm + noise', 'rhythm', 'envelope', 'Location', 'eastoutside'); grid on
ax2 = nexttile; hold on
plot(t(win), wrap(phi_true(win) - carrier(win)), 'k', 'LineWidth', 3);
for k = 1 : 3
    plot(t(win), wrap(ph(k, win) - carrier(win)), '.', 'Color', colors(k, :), 'MarkerSize', 6);
end
ylim([-pi pi]); ylabel('Phase - 2\pi f0 t (rad)');
title('Instantaneous phase relative to the 10 Hz carrier (wrapped)');
legend(['true', methods], 'Location', 'eastoutside'); grid on
ax3 = nexttile; hold on
w1 = win(2:end);
f_true1 = f_true(2:end);
plot(t_if(w1), f_true1(w1), 'k', 'LineWidth', 3);
for k = 1 : 3
    plot(t_if(w1), IF(k, w1), 'Color', colors(k, :));
end
ylim([f0 - 5, f0 + 5]); ylabel('Frequency (Hz)'); xlabel('Time (s)');
title('Instantaneous frequency (clipped to 5-15 Hz)');
legend(['true', methods], 'Location', 'eastoutside'); grid on
linkaxes([ax1 ax2 ax3], 'x');

%% Figure 2: the phase error over the whole signal
% The phase error of each estimator (wrapped) over the 40 s, with the LAAS epochs shaded (the 10% of
% the steady-state samples of lowest true envelope). The conventional error grows only inside the
% LAAS epochs and returns to about 0 rad after them. The Z-PPP and TFP phases are averages of the
% unwrapped phases of their ensembles: when some of the N filters slip by $2\pi$ in a LAAS epoch,
% the average keeps an offset of $2\pi k/N$ after it, visible as steps of the error. The
% instantaneous frequency is not affected by these offsets (Figure 4).
laas = keep & env_true <= prctile(env_true(keep), 10);
figure('Units', 'inches', 'Position', [1 1 14 7.8]);
tiledlayout(3, 1, 'TileSpacing', 'compact');
for k = 1 : 3
    nexttile; hold on
    plot(t, err(k, :), 'Color', colors(k, :));
    ylim([-pi pi]); ylabel('Error (rad)'); grid on
    shade(laas, t);
    title(sprintf('%s: phase error (estimated - true, wrapped); LAAS epochs shaded', methods{k}));
end
xlabel('Time (s)');

%% Figure 3: the distribution of the phase errors
% Histograms of the phase errors of the steady state (30 s, log scale), with their circular mean
% and standard deviation. The conventional errors are centered on 0 rad, with tails from the LAAS
% epochs; the offsets of the averaged phases shift and widen their distributions.
edges = linspace(-pi, pi, 73);       % 5-degree bins
figure('Units', 'inches', 'Position', [1 1 14 3.8]);
tiledlayout(1, 3, 'TileSpacing', 'compact');
for k = 1 : 3
    [m, sd] = circ_mean_sd(err(k, keep));
    nexttile
    histogram(err(k, keep), edges, 'FaceColor', colors(k, :), 'EdgeColor', 'none');
    set(gca, 'YScale', 'log'); xlim([-pi pi]); grid on
    xlabel('Phase error (rad)');
    title(sprintf('%s: mean %+.3f, SD %.3f rad', methods{k}, m, sd));
    if k == 1, ylabel('Number of samples'); end
end
sgtitle(sprintf('Phase error distributions at SNR = %g dB', snr0));

%% Figure 4: the phase and frequency errors versus the SNR
% The same rhythm and noise realization at SNRs from -10 to 20 dB, over the steady state: the
% circular SD of the phase error (left), and the RMS error of the instantaneous frequency over all
% samples (middle) and over the LAAS samples only (right: the 10% of samples of lowest true
% envelope). All errors decrease with the SNR, and in the LAAS epochs the frequency errors are
% several times larger than elsewhere: phase values there need a statistical test before they are
% interpreted [2]. Z-PPP has the smallest frequency errors at every SNR, by up to a factor of two at
% low SNR, but the largest phase errors, because of the offsets of Figure 2. TFP, with
% its default perturbations (1e-6 Hz on the center frequency, 0.1 Hz on a 12 Hz bandwidth), is only
% slightly more accurate than the conventional estimator.
snrs = [-10 -5 0 5 10 20];           % SNRs (dB)
csd_all = zeros(3, length(snrs));    % circular SD of the phase error (rad), rows: methods
rms_if = zeros(3, length(snrs));     % RMS error of the instantaneous frequency (Hz)
rms_if_laas = zeros(3, length(snrs));
k_if = keep(2:end); l_if = laas(2:end);
for i = 1 : length(snrs)
    p = estimate(noisy(alpha, noise, snrs(i)), fs, f0, WS, bw, pertnum, 1);
    e = wrap(p - phi_true);
    e_if = diff(p, 1, 2)*fs/(2*pi) - f_true(2:end);
    for k = 1 : 3
        [~, csd_all(k, i)] = circ_mean_sd(e(k, keep));
        rms_if(k, i) = sqrt(mean(e_if(k, k_if).^2));
        rms_if_laas(k, i) = sqrt(mean(e_if(k, l_if).^2));
    end
end
fprintf('LAAS samples: true envelope below %.1f uV\n', prctile(env_true(keep), 10));
fprintf('  SNR (dB):              %s\n', sprintf(' %6g', snrs));
names = {'phase error SD (rad)', 'IF RMS error (Hz)', 'IF RMS error, LAAS'};
tables = {csd_all, rms_if, rms_if_laas};
for j = 1 : 3
    for k = 1 : 3
        fprintf('  %-20s %-5s%s\n', names{j}, methods{k}, sprintf(' %6.3f', tables{j}(k, :)));
    end
end
titles = {'Phase error, all samples', 'Frequency error, all samples', 'Frequency error, LAAS samples'};
ylabels = {'Circular SD (rad)', 'RMS error (Hz)', 'RMS error (Hz)'};
figure('Units', 'inches', 'Position', [1 1 14 4]);
tiledlayout(1, 3, 'TileSpacing', 'compact');
for j = 1 : 3
    nexttile
    for k = 1 : 3
        semilogy(snrs, tables{j}(k, :), 'o-', 'Color', colors(k, :)); hold on
    end
    xlabel('SNR (dB, whole band)'); ylabel(ylabels{j}); title(titles{j});
    legend(methods, 'Location', 'eastoutside'); grid on
end

%% Figure 5: a real EEG and its alpha peak
% Segment Z001 of the Bonn database (set Z: surface EEG of a healthy volunteer, eyes open, 23.6 s at
% 173.61 Hz, in µV). Its power spectral density (Welch, 2.9-s windows) has an alpha peak around
% 11 Hz, the band analyzed below with the same three estimators (the 11 Hz band is the strongest of
% the 1-Hz bands between 8 and 13 Hz).
rec = load('eeg_0002.mat');          % Bonn EEG database, set Z, segment Z001
sig = rec.data(1, :);
fs_eeg = rec.fs;
t_eeg = (0 : length(sig) - 1)/fs_eeg;
f_eeg = 11;                          % the alpha peak (Hz)
[P, ff] = pwelch(sig, 512, 256, 1024, fs_eeg);
figure('Units', 'inches', 'Position', [1 1 8 4]);
patch([f_eeg - 1, f_eeg + 1, f_eeg + 1, f_eeg - 1], [-100 -100 100 100], [0.12 0.47 0.71], ...
    'FaceAlpha', 0.2, 'EdgeColor', 'none'); hold on
plot(ff, 10*log10(P), 'k');
xlim([0 40]); ylim([min(10*log10(P(ff <= 40))) - 3, max(10*log10(P)) + 3]);
xlabel('Frequency (Hz)'); ylabel('PSD (dB re 1 \muV^2/Hz)');
title('Bonn EEG Z001: power spectral density and its alpha peak');
legend(sprintf('analyzed band (%d \\pm 1 Hz)', f_eeg), 'Location', 'eastoutside'); grid on

%% Figure 6: the agreement of the estimators on the real EEG
% There is no true phase here, so the estimators are compared with each other, in the 11 Hz band:
% the envelope (Z-PPP, top), the instantaneous frequencies of the three estimators (middle) and the
% phase differences Trad - Z-PPP and TFP - Z-PPP (wrapped, bottom). The LAAS epochs (envelope below
% its 25th percentile over the steady state: this EEG has many envelope dips) are shaded. The three
% frequencies agree where the envelope is large; at the envelope dips the conventional and TFP
% frequencies have spikes of several Hz, which Z-PPP smooths out. The phase differences change by
% steps at these dips and stay nearly constant between them: on a real EEG, a phase value right
% after a LAAS epoch depends on the estimator.
[ph_r, env_r] = estimate(sig, fs_eeg, f_eeg, WS, bw, pertnum, 2); % phases (rad) and envelope (uV) of the 11 Hz band
IF_r = diff(ph_r, 1, 2)*fs_eeg/(2*pi);
dph_trad = wrap(ph_r(1, :) - ph_r(2, :)); dph_tfp = wrap(ph_r(3, :) - ph_r(2, :));
keep_r = t_eeg >= guard & t_eeg <= t_eeg(end) - guard;
laas_r = keep_r & env_r <= prctile(env_r(keep_r), 25);
high_r = keep_r & ~laas_r;
fprintf('Bonn Z001, %d Hz band; LAAS: envelope below %.1f uV\n', f_eeg, prctile(env_r(keep_r), 25));
for k = [1 3]
    d = IF_r(k, :) - IF_r(2, :);
    fprintf('  IF %-5s - Z-PPP: RMS %.3f Hz outside the LAAS epochs, %.3f Hz in them\n', methods{k}, ...
        sqrt(mean(d(high_r(2:end)).^2)), sqrt(mean(d(laas_r(2:end)).^2)));
end
figure('Units', 'inches', 'Position', [1 1 14 7.8]);
tiledlayout(3, 1, 'TileSpacing', 'compact');
ax1 = nexttile; hold on
plot(t_eeg, env_r, 'k'); ylabel('Envelope (\muV)'); grid on
shade(laas_r, t_eeg);
title(sprintf('Bonn EEG Z001, %d Hz band: envelope (Z-PPP); LAAS epochs shaded', f_eeg));
ax2 = nexttile; hold on
h = gobjects(1, 3);
for k = 1 : 3
    h(k) = plot(t_eeg(2:end), IF_r(k, :), 'Color', colors(k, :));
end
ylim([f_eeg - 5, f_eeg + 5]); ylabel('Frequency (Hz)'); grid on
shade(laas_r, t_eeg);
title('Instantaneous frequency of the three estimators (clipped)');
legend(h, methods, 'Location', 'eastoutside');
ax3 = nexttile; hold on
h1 = plot(t_eeg, dph_trad, 'Color', colors(1, :));
h2 = plot(t_eeg, dph_tfp, 'Color', colors(3, :));
ylim([-pi pi]); ylabel('Phase difference (rad)'); xlabel('Time (s)'); grid on
shade(laas_r, t_eeg);
title('Differences between the estimated phases (wrapped)');
legend([h1 h2], {'Trad - Z-PPP', 'TFP - Z-PPP'}, 'Location', 'eastoutside');
linkaxes([ax1 ax2 ax3], 'x');


%% Local functions
function x = noisy(alpha, noise, snr_db)
% The rhythm alpha (uV) in the unit-variance noise scaled to the SNR snr_db (dB).
x = alpha + std(alpha)/10^(snr_db/20)*noise;
end

function [ph, env] = estimate(x, fs, f0, WS, bw, pertnum, seed)
% Unwrapped phases (rad, rows: Trad, Z-PPP, TFP) and the Z-PPP envelope of x at f0 Hz.
rng(seed); % the perturbed filters of Z-PPP and TFP draw random numbers
ph_trad = phase_est_trad(x, fs, WS, f0, []);
[ph_zppp, ~, amp_zppp] = phase_est_zppp(x, fs, WS, f0, [], pertnum);
ph_tfp = phase_est_tfp(x, fs, f0, bw, [], [], [], pertnum);
ph = [ph_trad(f0, :); ph_zppp(f0, :); ph_tfp(:)'];
env = amp_zppp(f0, :);
end

function p = wrap(p)
% Phase wrapped to (-pi, pi] (rad).
p = angle(exp(1j*p));
end

function [m, sd] = circ_mean_sd(e)
% Circular mean and standard deviation (rad) of the angles e.
z = mean(exp(1j*e));
m = angle(z);
sd = sqrt(-2*log(abs(z)));
end

function shade(mask, tt)
% Shade the runs of the logical mask on the time axis tt (s) of the current axes.
d = diff([0, double(mask(:)'), 0]);
s0 = find(d == 1); s1 = find(d == -1) - 1;
yl = ylim(gca); % call after plotting and setting the y limits
for i = 1 : length(s0)
    h = patch([tt(s0(i)) tt(s1(i)) tt(s1(i)) tt(s0(i))], [yl(1) yl(1) yl(2) yl(2)], 'r', ...
        'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    uistack(h, 'bottom');
end
ylim(yl);
end
