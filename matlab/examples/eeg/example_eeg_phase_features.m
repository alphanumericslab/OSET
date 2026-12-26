% example_eeg_phase_features - Robust EEG phase: the low-amplitude analytic
%   signal (LAAS) epochs, the zero-pole perturbation (Z-PPP) of the band
%   filters and the phase features (instantaneous frequency, phase shift
%   and locking events, phase locking value) on the Bonn EEG and on two
%   channels of a multichannel EEG.
%
% Revision History:
%   2017: First release (Test_Phase_Features, Test_Phase_Features_SingleCh
%       and Test_Phase_Features_MultiCh of the EEG phase analysis toolbox)
%   2026: The three legacy scripts are one example (snake_case) on the
%       sample record eeg_0002 (legacy Z001.txt, Z002.txt,
%       Z001_phase.mat and Z002_phase.mat); the Trad and ZPPP filters use a
%       4 Hz stop band (WS = 4, which keeps the filters short) and ZPPP uses
%       20 perturbations. Python
%       twin: python/examples/eeg/example_eeg_phase_features.py
%   2026: Rewritten as an illustration of the method of Seraj and Sameni
%       (2017): the LAAS epochs, the perturbed prototype filters and their
%       ensemble of frequencies, the sensitivity to the filter width, all
%       the bands from 1 to 30 Hz with and without nonstationary noise, and
%       the phase locking value of two channels (Fz and Pz of
%       eeg_ecg_0002); WS = 1 Hz; the references are cited in full.
%   2026: Renamed from test_eeg_phase_features (the test_ prefix is reserved for the unit tests).
%
% Esmaeil Seraj and Reza Sameni, 2017
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% Phase-based EEG features (the instantaneous frequency, phase differences between channels, phase
% shift and phase locking events, the phase locking value) all start from the analytic signal of a
% narrowband EEG component. Seraj and Sameni [1] showed that many of the phase jumps reported in
% EEG studies have no cerebral origin: they occur where the instantaneous envelope of the band is
% low, the low-amplitude analytic signal (LAAS) epochs, where the analytic signal passes close to
% the origin and its angle is dominated by the background activity and by the details of the
% filter. The statistical framework of [2] explains why: at a low envelope, the phase of a rhythm
% in background noise tends to a uniform distribution.
%
% The remedy proposed in [1] is a Monte Carlo estimate, the zero-pole perturbation method (Z-PPP,
% `phase_est_zppp`): the band is extracted with a zero-phase elliptic IIR lowpass prototype applied
% to the frequency-shifted EEG, the zeros and poles of the prototype are moved slightly and at
% random to build an ensemble of filters that are all acceptable designs, and the phase is averaged
% over the ensemble. A phase value that changes from one acceptable filter to another is not a
% property of the EEG; the spread of the ensemble measures this uncertainty.
%
% This example reproduces the main steps of that analysis with OSET on a Bonn EEG segment:
%
% 1. the EEG, its envelope and its instantaneous frequency around the alpha peak, with the LAAS
%    epochs (Figure 1), and the analytic signal in the complex plane (Figure 2);
% 2. the perturbed prototype filters (Figure 3) and the ensemble of instantaneous frequencies that
%    they give (Figure 4);
% 3. conventional versus Z-PPP frequencies for three filter widths (Figure 5), over all the bands
%    from 1 to 30 Hz (Figure 6) and with added nonstationary EEG-like noise (Figure 7);
% 4. the phase locking value of two EEG channels (Fz and Pz of another recording) in sliding
%    windows, from the conventional and the Z-PPP phase differences (Figure 8).
%
% The functions shown are `phase_est_trad` (conventional), `phase_est_zppp` (Z-PPP),
% `phase_features` (features of a phase sequence), `phase_features_single_ch` (estimation and
% features of one signal) and `phase_features_multi_ch` (of two signals), with `eeg_gen_ar` for the
% noise.
%
% What to look for: the frequency jumps of the conventional estimate coincide with the LAAS epochs;
% the members of the Z-PPP ensemble disagree there and agree elsewhere; the Z-PPP frequency is far
% less sensitive to the filter width and to additive noise; the conventional phase locking value
% drops at the envelope dips of the channels. Try another threshold `Th`, band `f0` or
% number of perturbed filters.
%
% References:
%
% 1. E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
%    brain-computer interface systems," Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017.
%    https://doi.org/10.1088/1361-6579/aa5bba
% 2. R. Sameni and E. Seraj, "A robust statistical framework for instantaneous electroencephalogram
%    phase and frequency estimation and analysis," Physiological Measurement, vol. 38, no. 12,
%    pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1
% 3. R. G. Andrzejak et al., "Indications of nonlinear deterministic and finite-dimensional
%    structures in time series of brain electrical activity: dependence on recording region and
%    brain state," Physical Review E, vol. 64, 061907, 2001 (the Bonn EEG database).
%    https://doi.org/10.1103/PhysRevE.64.061907

clear
close all
clc

%% Data and parameters
% Segment Z001 of the Bonn database [3] (set Z: surface EEG of a healthy volunteer, eyes open,
% 23.6 s at 173.61 Hz, in µV). The band of interest is the alpha peak of its spectrum, at 11 Hz (see
% example_eeg_phase_estimation). The conventional and the Z-PPP estimators use `WS` = 1 Hz: the band
% 11 $\pm$ 0.5 Hz is kept and the stopband starts at 11 $\pm$ 1 Hz. A phase shift event is a sample
% where the second difference of the phase exceeds `Th` = 0.02 rad per sample (a jump of the
% instantaneous frequency of 0.55 Hz from one sample to the next at this sampling rate). The LAAS
% epochs are where the envelope of the band is below its 20th percentile. The first and last 3 s
% (filter transients) are shaded in the plots and left out of the statistics.
rec = load('eeg_0002.mat');          % Bonn EEG database, set Z, segment Z001 (uV)
x = rec.data(1, :);
fs = rec.fs;
N = length(x);
t = (0 : N - 1)/fs;
f0 = 11;             % band of interest (Hz): the alpha peak
WS = 1.0;            % stopband edge of the band filters (Hz): passband f0 +/- WS/2
Th = 0.02;           % phase shift event threshold (rad per sample)
laas_prctile = 20;   % LAAS epochs: envelope below this percentile
guard = 3.0;         % filter transients at each end (s)
keep = t >= guard & t <= t(end) - guard;

%% Figure 1: the instantaneous frequency jumps in the LAAS epochs
% The conventional estimate of the 11 Hz band (`phase_est_trad`): the EEG (top), the envelope of the
% band with the LAAS epochs shaded in red (second), the instantaneous frequency computed from the
% phase by `phase_features` (third) and its phase shift events (bottom). The large frequency jumps
% and most of the phase shift events fall in the LAAS epochs.
[ph_trad, ~, amp_trad] = phase_est_trad(x, fs, WS, f0, []);
phase_conv = ph_trad(f0, :); env_conv = amp_trad(f0, :);   % the band at f0 Hz
[IF_conv, PR_conv, PS_conv, PL_conv] = phase_features(phase_conv, fs, Th);
laas_th = prctile(env_conv(keep), laas_prctile);
laas = keep & env_conv <= laas_th;
events = keep & PS_conv > 0;
fprintf('LAAS epochs: envelope below %.1f uV, %.0f%% of the time; they hold %.0f%% of the %d phase shift events\n', ...
    laas_th, 100*sum(laas)/sum(keep), 100*sum(events & laas)/sum(events), sum(events));
fprintf('instantaneous frequency: SD %.2f Hz outside the LAAS epochs, %.2f Hz in them\n', ...
    std(IF_conv(keep & ~laas)), std(IF_conv(laas)));
figure('Units', 'inches', 'Position', [1 1 14 10]);
tl = tiledlayout(4, 1, 'TileSpacing', 'compact');
ax1 = nexttile; plot(t, x, 'k', 'LineWidth', 0.6);
ylabel('EEG (\muV)'); title('Bonn EEG Z001 (set Z, eyes open)');
ax2 = nexttile; hold on
plot(t, env_conv, 'k');
yline(laas_th, 'r--', 'LineWidth', 1);
ylabel('Envelope (\muV)');
title(sprintf('Envelope of the %d Hz band (conventional estimate); LAAS epochs shaded in red', f0));
legend('envelope', sprintf('%dth percentile', laas_prctile), 'Location', 'eastoutside');
ax3 = nexttile; plot(t, IF_conv, 'k');
ylim([f0 - 6, f0 + 6]); ylabel('Frequency (Hz)'); title('Instantaneous frequency (clipped)');
ax4 = nexttile; plot(t, PS_conv, 'k');
ylabel('Event (0/1)'); xlabel('Time (s)');
title(sprintf('Phase shift events (|second difference of the phase| \\geq %g rad per sample)', Th));
for a = [ax1 ax2 ax3 ax4]
    shade_edges(a, t, guard);
    shade(a, laas, t);
    grid(a, 'on');
end
linkaxes([ax1 ax2 ax3 ax4], 'x'); xlim(ax1, [t(1) t(end)]);

%% Figure 2: the analytic signal at a high and at a low envelope
% The analytic signal of the 11 Hz band in the complex plane (polar coordinates: the angle is the
% instantaneous phase, the radius the envelope in µV), over 0.4 s around the largest envelope
% (left) and around the smallest envelope (right) of the steady state; one marker per sample. At a
% high envelope the analytic signal turns regularly around the origin, by about 23 degrees per
% sample (360 x 11 / 173.61); at a low envelope it passes close to the origin, where a small change
% of the signal makes a large change of the angle: this is where the phase jumps.
half = round(0.2*fs);
env_k = env_conv; env_k(~keep) = -inf; [~, i_hi] = max(env_k);
env_k = env_conv; env_k(~keep) = inf;  [~, i_lo] = min(env_k);
figure('Units', 'inches', 'Position', [1 1 11 5.2]);
tiledlayout(1, 2);
idx = [i_hi, i_lo]; names = {'largest', 'smallest'};
for k = 1 : 2
    seg = idx(k) - half : idx(k) + half;
    nexttile;
    polarplot(phase_conv(seg), env_conv(seg), '-o', 'MarkerSize', 3);
    title(sprintf('Around the %s envelope (t = %.2f s); radius: envelope (\\muV)', names{k}, t(idx(k))));
end

%% Figure 3: the zero-pole perturbation of the prototype filter
% `phase_est_zppp` designs one elliptic lowpass prototype (passband edge WS/2 = 0.5 Hz with
% 0.1 dB ripple, stopband from WS = 1 Hz with 70 dB attenuation) and applies it, forward and
% backward, to the EEG shifted from 11 Hz to 0 Hz. The function `zppp_filters` below rebuilds its
% ensemble with the rule documented in its help: every pair of complex poles moves by a quarter of
% its distance to the unit circle in a random direction (the filters stay stable), every pair of
% zeros rotates on the unit circle by a quarter of its angular distance to the passband edge, and
% the gain keeps the DC gain of the design. The magnitude (left) and phase (middle) responses of
% 100 perturbed prototypes (gray) and of the design (black) differ by little, mostly in the
% transition band; the zero-pole plot (right) zooms on z = 1, where the poles cluster (the band is
% narrow: 0.5 Hz is 0.006 of the sampling rate). Filtering forward and backward squares the
% magnitude response and cancels the phase response.
pertnum = 100;
rng(1);
[fz, fp, fk] = zppp_filters(WS, fs, pertnum, 0.25);
f_resp = linspace(0, 2*WS, 801);     % frequencies (Hz) of the prototype responses
figure('Units', 'inches', 'Position', [1 1 14 4.4]);
tiledlayout(1, 3, 'TileSpacing', 'compact');
ax1 = nexttile; hold on; ax2 = nexttile; hold on; ax3 = nexttile; hold on
for j = pertnum + 1 : -1 : 1         % the design (j = 1) last, on top
    [sos, g] = zp2sos(fz(j, :).', fp(j, :).', fk(j));
    h = freqz(sos, f_resp, fs)*g;
    if j == 1, c = 'k'; lw = 2; ms = 5; else, c = [0.7 0.7 0.7]; lw = 0.6; ms = 3; end
    plot(ax1, f_resp, 20*log10(max(abs(h), 1e-12)), 'Color', c, 'LineWidth', lw);
    plot(ax2, f_resp, unwrap(angle(h)), 'Color', c, 'LineWidth', lw);
    plot(ax3, real(fp(j, :)), imag(fp(j, :)), 'x', 'Color', c, 'MarkerSize', 2*ms);
    plot(ax3, real(fz(j, :)), imag(fz(j, :)), 'o', 'Color', c, 'MarkerSize', 2*ms);
end
ylim(ax1, [-100 5]); xlabel(ax1, 'Frequency (Hz)'); ylabel(ax1, 'Magnitude (dB)');
title(ax1, 'Prototype magnitude responses');
xlabel(ax2, 'Frequency (Hz)'); ylabel(ax2, 'Phase (rad)'); title(ax2, 'Prototype phase responses (one pass)');
theta_c = linspace(-0.08, 0.08, 200);
hc = plot(ax3, cos(theta_c), sin(theta_c), 'b:', 'LineWidth', 1);
legend(hc, 'unit circle', 'FontSize', 8, 'Location', 'eastoutside');
xlim(ax3, [0.985 1.002]); ylim(ax3, [-0.04 0.04]);
xlabel(ax3, 'Real part'); ylabel(ax3, 'Imaginary part'); title(ax3, 'Zeros (o), poles (x) near z = 1');
grid(ax1, 'on'); grid(ax2, 'on'); grid(ax3, 'on');

%% Figure 4: the ensemble of instantaneous frequencies
% Each of the 101 filters gives an analytic signal of the 11 Hz band (shift to 0 Hz, zero-phase
% filtering, shift back) and an instantaneous frequency (gray, top). The Z-PPP estimate is the
% frequency of the ensemble average of the unwrapped phases (black); the standard deviation of the
% ensemble at each sample (bottom) is close to zero where the envelope is large and peaks in the LAAS
% epochs (shaded): there, filters that are equally valid give different frequencies. The ensemble
% average is the output of `phase_est_zppp` with the same random draws (the difference is printed).
n = 0 : N - 1;
phases = zeros(pertnum + 1, N);
for j = 1 : pertnum + 1
    [sos, g] = zp2sos(fz(j, :).', fp(j, :).', fk(j));
    xs = exp(-1j*2*pi*f0/fs*n).*x;                       % the band shifted to 0 Hz
    y = filtfilt(sos, g, xs);                            % zero-phase lowpass
    xa = 2*exp(1j*2*pi*f0/fs*n).*y;                      % analytic signal of the band
    phases(j, :) = unwrap(atan2(imag(xa), real(xa)));
end
IF_ens = diff(phases, 1, 2)*fs/(2*pi);                   % Hz, N - 1 samples
IF_mean = diff(mean(phases, 1))*fs/(2*pi);
IF_sd = std(IF_ens, 0, 1);
rng(1);
ph_check = phase_est_zppp(x, fs, WS, f0, [], pertnum);
fprintf('max |ensemble average - phase_est_zppp| = %.1e rad\n', max(abs(mean(phases, 1) - ph_check(f0, :))));
k1 = keep(2:end); l1 = laas(2:end);
fprintf('SD of the ensemble frequencies: median %.3f Hz outside the LAAS epochs, %.3f Hz in them\n', ...
    median(IF_sd(k1 & ~l1)), median(IF_sd(l1)));
figure('Units', 'inches', 'Position', [1 1 14 5.6]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile; hold on
plot(t(2:end), IF_ens, 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5);
plot(t(2:end), IF_mean, 'k', 'LineWidth', 1.5);
ylim([f0 - 4, f0 + 4]); ylabel('Frequency (Hz)');
title(sprintf('Instantaneous frequency of the %d filters (gray) and of the ensemble average phase (black)', pertnum + 1));
ax2 = nexttile;
semilogy(t(2:end), IF_sd, 'k');
ylabel('SD (Hz)'); xlabel('Time (s)');
title('Standard deviation of the ensemble frequencies at each sample; LAAS epochs shaded');
for a = [ax1 ax2]
    shade_edges(a, t, guard);
    shade(a, laas, t);
    grid(a, 'on');
end
linkaxes([ax1 ax2], 'x'); xlim(ax1, [t(1) t(end)]);

%% Figure 5: the sensitivity to the filter width
% The instantaneous frequency of the 11 Hz band by the conventional estimator (gray) and by Z-PPP
% with 20 perturbed filters (black), from `phase_features_single_ch`, for three filter widths: `WS`
% = 1, 0.5 and 2 Hz (passbands of $\pm$0.5, $\pm$0.25 and $\pm$1 Hz). The conventional frequency
% changes with the filter: its spikes appear at different times and with different sizes for each
% width, and they are fewer for the narrowest band, whose envelope varies more slowly (at the cost
% of 5.4 s of FIR transients at each end). For every width, Z-PPP divides the spread of the
% frequency by about 1.5 to 3 (printed below). The paper [1] used 0.5, 0.2 and 1 Hz bandwidths on a
% longer EEG; a 0.2 Hz band needs more than the 23.6 s of this segment to settle.
WS_set = [1.0, 0.5, 2.0];
IF_trad_ws = zeros(3, N); IF_zppp_ws = zeros(3, N);
for i = 1 : 3
    IF_trad_ws(i, :) = phase_features_single_ch('Trad', x, fs, f0, WS_set(i), [], [], Th);
    rng(2);
    IF_zppp_ws(i, :) = phase_features_single_ch('ZPPP', x, fs, f0, WS_set(i), [], 20, Th);
end
figure('Units', 'inches', 'Position', [1 1 14 7.8]);
tiledlayout(3, 1, 'TileSpacing', 'compact');
axs = gobjects(1, 3);
for i = 1 : 3
    w = WS_set(i);
    g = t >= 2.7/w & t <= t(end) - 2.7/w;   % outside the FIR transients
    fprintf('WS = %g Hz: SD of the instantaneous frequency %.2f Hz (conventional), %.2f Hz (Z-PPP), from %.1f to %.1f s\n', ...
        w, std(IF_trad_ws(i, g)), std(IF_zppp_ws(i, g)), 2.7/w, t(end) - 2.7/w);
    axs(i) = nexttile; hold on
    plot(t, IF_trad_ws(i, :), 'Color', [0.6 0.6 0.6]);
    plot(t, IF_zppp_ws(i, :), 'k', 'LineWidth', 1.5);
    ylim([f0 - 6, f0 + 6]); ylabel('Frequency (Hz)');
    title(sprintf('WS = %g Hz (passband %d \\pm %g Hz)', w, f0, w/2));
    legend('conventional', 'Z-PPP', 'Location', 'eastoutside'); grid on
end
xlabel('Time (s)');
linkaxes(axs, 'x'); xlim(axs(1), [t(1) t(end)]);

%% Figure 6: all the bands from 1 to 30 Hz
% The deviation of the instantaneous frequency from the center of each 1-Hz band, $f(t) - k$ (Hz,
% left), and the envelope (µV, right), for the conventional estimator (top) and for Z-PPP with 20
% perturbed filters (bottom), `WS` = 1 Hz; the dashed lines mark the 3-s filter transients at both
% ends (where the Z-PPP envelope has a large start-up transient). Between them, the conventional
% deviations are speckled with jumps wherever the envelope of a band is low (most often in the weak
% bands above the alpha peak), and Z-PPP removes most of them. The envelope maps are nearly the
% same: the perturbations change the phase estimate, not the energy of the bands.
max_f = 30;
bands = (1 : max_f)';
[~, fr_trad, am_trad] = phase_est_trad(x, fs, WS, max_f, []);
rng(3);
[~, fr_zppp, am_zppp] = phase_est_zppp(x, fs, WS, max_f, [], 20);
dev_trad = fr_trad - bands; dev_zppp = fr_zppp - bands;
fprintf('|f(t) - k| > 1 Hz: %.1f%% of the band-samples (conventional), %.1f%% (Z-PPP)\n', ...
    big(dev_trad, keep), big(dev_zppp, keep));
am_k = am_trad(:, keep);
vmax = prctile(am_k(:), 99);
devs = {dev_trad, dev_zppp}; ams = {am_trad, am_zppp}; names = {'conventional', 'Z-PPP'};
figure('Units', 'inches', 'Position', [1 1 14 7.2]);
tiledlayout(2, 2, 'TileSpacing', 'compact');
for r = 1 : 2
    nexttile;
    imagesc(t, bands, devs{r}, [-3 3]); axis xy
    colormap(gca, redblue_map()); cb = colorbar; cb.Label.String = 'Deviation (Hz)';
    title(sprintf('%s: instantaneous frequency - band center', names{r})); ylabel('Band (Hz)');
    xline([guard, t(end) - guard], 'k--');
    if r == 2, xlabel('Time (s)'); end
    nexttile;
    imagesc(t, bands, ams{r}, [0 vmax]); axis xy
    colormap(gca, parula); cb = colorbar; cb.Label.String = 'Envelope (\muV)';
    title(sprintf('%s: envelope', names{r}));
    xline([guard, t(end) - guard], 'k--');
    if r == 2, xlabel('Time (s)'); end
end

%% Figure 7: robustness to additive nonstationary noise
% A surrogate EEG is synthesized from segment Z002 with `eeg_gen_ar` (AR models of order 20 fitted on
% consecutive 2-s windows, driven by white noise, with the power of Z002 tracked window by window:
% a nonstationary noise with an EEG-like spectrum, independent of Z001). It is added to the first
% 22 s of Z001 at SNRs of 10 and 0 dB (power of Z001 over power of the noise). The maps show how much
% the noise changes the instantaneous frequency of every band, $f_{noisy}(t) - f(t)$ (Hz), for each
% estimator with respect to its own noise-free estimate. The conventional estimate changes by more
% than 1 Hz in several times more band-samples than Z-PPP (printed in the titles). The surrogate
% draws from `randn`, so its realization differs between MATLAB and Python (the statistics are the
% same).
rng(4);
surrogate = eeg_gen_ar(rec.data(2, :), fs, 22, 2, 20, 'track-power');   % 11 windows of 2 s (uV)
Ns = length(surrogate);
xs22 = x(1:Ns); ts = t(1:Ns);
keep_s = ts >= guard & ts <= ts(end) - guard;
[~, fr_c_trad] = phase_est_trad(xs22, fs, WS, max_f, []);               % noise-free references
rng(5);
[~, fr_c_zppp] = phase_est_zppp(xs22, fs, WS, max_f, [], 20);
snr_set = [10.0, 0.0];
noisy_big = zeros(2, 2);   % % of band-samples changed by more than 1 Hz (rows: conventional, Z-PPP)
figure('Units', 'inches', 'Position', [1 1 14 7.2]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact');
for c = 1 : 2
    snr = snr_set(c);
    xn = xs22 + surrogate*sqrt(mean(xs22.^2)/mean(surrogate.^2))/10^(snr/20);
    [~, fr_n] = phase_est_trad(xn, fs, WS, max_f, []);
    d_trad = fr_n - fr_c_trad;
    rng(5);
    [~, fr_n] = phase_est_zppp(xn, fs, WS, max_f, [], 20);
    d_zppp = fr_n - fr_c_zppp;
    devs = {d_trad, d_zppp};
    for r = 1 : 2
        noisy_big(r, c) = big(devs{r}, keep_s);
        nexttile(tl, (r - 1)*2 + c);
        imagesc(ts, bands, devs{r}, [-3 3]); axis xy
        colormap(gca, redblue_map()); cb = colorbar; cb.Label.String = 'Change of the frequency (Hz)';
        title(sprintf('%s, SNR %g dB: %.1f%% changed by > 1 Hz', names{r}, snr, noisy_big(r, c)));
        xline([guard, ts(end) - guard], 'k--');
        if c == 1, ylabel('Band (Hz)'); end
        if r == 2, xlabel('Time (s)'); end
    end
end
fprintf('instantaneous frequencies changed by the noise by more than 1 Hz (%% of the band-samples), SNR 10 and 0 dB:\n');
fprintf('  conventional: %.1f%%, %.1f%%; Z-PPP: %.1f%%, %.1f%%\n', noisy_big(1, 1), noisy_big(1, 2), noisy_big(2, 1), noisy_big(2, 2));

%% Figure 8: phase features of two channels and their phase locking value
% Channels Fz and Pz of the sample record eeg_ecg_0002 (a 22-channel EEG, 60 s at 250 Hz; its
% amplitude unit is not documented, so the envelopes are in arbitrary units), in the 12 Hz band (the
% alpha/mu peak of the central channels), with `WS` = 1 Hz. `phase_features_multi_ch` returns the
% phase difference of the two channels (and its phase shift events); the phase locking value (PLV) is
% the modulus of the average of $e^{j \Delta\phi}$ over sliding windows of 250 ms. Two signals
% filtered in the same 1-Hz band are nearly locked over 250 ms whatever their origin, so the PLV is
% close to 1 most of the time and what matters are its drops. The plot shows 10 s: the envelopes of
% the two channels with the dips of either channel shaded (top) and the PLV from the conventional
% and from the Z-PPP phases (bottom). The conventional PLV drops at the envelope dips, where the
% phase difference jumps; the Z-PPP PLV stays close to 1 through most of them. As in [1], these
% drops of the conventional PLV would be read as desynchronizations, although they only follow the
% envelope.
rec2 = load('eeg_ecg_0002.mat');
fs2 = rec2.fs;
ch_names = strsplit(rec2.channel_names, ',');
ch_a = rec2.data(strcmp(ch_names, 'Fz'), :);
ch_b = rec2.data(strcmp(ch_names, 'Pz'), :);
f_mu = 12;                                     % the alpha/mu band (Hz)
t2 = (0 : length(ch_a) - 1)/fs2;
w_plv = 2*round(0.125*fs2) + 1;                % 250-ms PLV windows, centered (odd number of samples)
[~, ~, amp_a] = phase_est_trad(ch_a, fs2, WS, f_mu, []); env_a = amp_a(f_mu, :);
[~, ~, amp_b] = phase_est_trad(ch_b, fs2, WS, f_mu, []); env_b = amp_b(f_mu, :);
[~, ~, ~, ~, PD_trad] = phase_features_multi_ch('Trad', ch_a, ch_b, fs2, f_mu, WS, [], [], Th);
rng(6);
[~, ~, ~, ~, PD_zppp] = phase_features_multi_ch('ZPPP', ch_a, ch_b, fs2, f_mu, WS, [], 20, Th);
plv_trad = plv(PD_trad, w_plv); plv_zppp = plv(PD_zppp, w_plv);
seg2 = t2 >= 30 & t2 < 40;                     % the 10 s shown
env_min = min(env_a, env_b);                   % the lower envelope of the two channels
low2 = seg2 & env_min <= prctile(env_min(seg2), laas_prctile);
fprintf('Fz-Pz, %d Hz, 30-40 s: median PLV %.2f (conventional), %.2f (Z-PPP); at the envelope dips %.2f and %.2f\n', ...
    f_mu, median(plv_trad(seg2)), median(plv_zppp(seg2)), median(plv_trad(low2)), median(plv_zppp(low2)));
ts2 = t2(seg2); lows = low2(seg2);
figure('Units', 'inches', 'Position', [1 1 14 5.6]);
tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile; hold on
plot(ts2, env_a(seg2)); plot(ts2, env_b(seg2));
ylabel('Envelope (a.u.)');
title(sprintf('Envelopes of the %d Hz band (conventional); dips of either channel shaded', f_mu));
legend('Fz', 'Pz', 'FontSize', 8, 'Location', 'eastoutside');
ax2 = nexttile; hold on
plot(ts2, plv_trad(seg2), 'Color', [0.58 0.40 0.74]);
plot(ts2, plv_zppp(seg2), 'Color', [0.12 0.47 0.71], 'LineWidth', 2);
ylim([0 1.05]); ylabel('PLV'); xlabel('Time (s)');
title('Phase locking value of Fz and Pz in 250-ms sliding windows');
legend('conventional', 'Z-PPP', 'FontSize', 8, 'Location', 'eastoutside');
for a = [ax1 ax2]
    shade(a, lows, ts2);
    grid(a, 'on');
end
linkaxes([ax1 ax2], 'x'); xlim(ax1, [ts2(1) ts2(end)]);

function [s, e] = runs(mask)
% Start and end indexes of the runs of true of a logical vector
d = diff([0, double(mask(:).'), 0]);
s = find(d == 1); e = find(d == -1) - 1;
end

function shade(a, mask, tt)
% Shade the runs of mask on the time axis tt (s) of the axes a, behind the curves
[s, e] = runs(mask);
yl = ylim(a);
for k = 1 : length(s)
    h = patch(a, tt([s(k) e(k) e(k) s(k)]), yl([1 1 2 2]), 'r', 'FaceAlpha', 0.15, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
    uistack(h, 'bottom');
end
ylim(a, yl);
end

function shade_edges(a, tt, guard)
% Shade the filter transients at both ends of the time axis tt (s)
yl = ylim(a);
for xs = [tt(1), guard; tt(end) - guard, tt(end)]'
    h = patch(a, xs([1 2 2 1]), yl([1 1 2 2]), [0.85 0.85 0.85], 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');
    uistack(h, 'bottom');
end
ylim(a, yl);
end

function [fz, fp, fk] = zppp_filters(WS, fs, pertnum, pert_size)
% The zeros, poles and gains (one filter per row, row 1: the design) of the prototype of
% phase_est_zppp and of pertnum perturbed ones (the rule and the order of its random draws)
[order, cutoff] = ellipord(WS/2/(fs/2), WS/(fs/2), 0.1, 70);
[z, p, k] = ellip(order, 0.1, 70, cutoff);
z = cplxpair(z); p = cplxpair(p);
dc_gain = real(k*prod(1 - z)/prod(1 - p));
theta_pass = pi*cutoff;
fz = repmat(z.', pertnum + 1, 1); fp = repmat(p.', pertnum + 1, 1); fk = repmat(k, pertnum + 1, 1);
for kk = 2 : pertnum + 1
    new_p = p; ii = 1;
    while ii <= length(p)
        r = pert_size*(1 - abs(p(ii)));
        if imag(p(ii)) ~= 0
            new_p(ii) = p(ii) + r*exp(1j*2*pi*rand);
            new_p(ii + 1) = conj(new_p(ii));
            ii = ii + 2;
        else
            new_p(ii) = p(ii) + r*sign(rand - 0.5);
            ii = ii + 1;
        end
    end
    new_z = z; ii = 1;
    while ii <= length(z)
        if imag(z(ii)) ~= 0
            theta = abs(angle(z(ii)));
            theta = theta + pert_size*(theta - theta_pass)*sign(rand - 0.5);
            new_z(ii) = abs(z(ii))*exp(-1j*theta);
            new_z(ii + 1) = conj(new_z(ii));
            ii = ii + 2;
        else
            ii = ii + 1;
        end
    end
    fp(kk, :) = new_p.'; fz(kk, :) = new_z.';
    fk(kk) = dc_gain*real(prod(1 - new_p)/prod(1 - new_z));
end
end

function v = big(d, keep)
% Percentage of the band-samples (in keep) with |frequency deviation| > 1 Hz
dk = d(:, keep);
v = 100*mean(abs(dk(:)) > 1);
end

function v = plv(pd, w)
% Phase locking value of the phase difference pd (rad) in sliding windows of w samples
v = abs(movmean(cos(pd), w) + 1j*movmean(sin(pd), w));
end

function c = redblue_map()
% Diverging colormap (64 levels): dark blue (negative), white (zero), dark red (positive)
n = 32;
lo = [0.02 0.19 0.38]; hi = [0.40 0.00 0.12]; w = [1 1 1];
c = [lo + (w - lo).*linspace(0, 1, n)'; w + (hi - w).*linspace(0, 1, n)'];
end
