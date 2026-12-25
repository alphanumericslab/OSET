% example_notch_filter_kalman - The Kalman notch filter: a tutorial on
%   power-line interference cancellation, from the state-space model to
%   real recordings.
%
% Revision History:
%   2007: First release (testKFNotch)
%   2026: Renamed (snake_case); notch_filter_kalman replaces KFNotch.
%       Rewritten as a tutorial on R. Sameni, AISP 2012
%       (https://doi.org/10.1109/AISP.2012.6313817): the steady-state
%       equivalent notch checked against the Kalman filter, the notch width
%       versus gamma = q/r, an ECG with an amplitude-modulated interference
%       against a fixed IIR notch, the adaptive gamma on a step of the
%       interference, cascaded notches for harmonics and a real EEG. Python
%       twin: python/examples/generic/example_notch_filter_kalman.py
%   2026: Renamed from test_notch_filter_kalman (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2007
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% The Kalman notch filter: a tutorial on power-line interference cancellation, from the state-space model to real recordings.
% **The model.** Any sampled sinusoid of frequency $f_0$, whatever its amplitude and phase, obeys the
% second-order recursion $x_{n+1} + x_{n-1} = 2\cos(\omega_0)\, x_n$, with $\omega_0 = 2\pi f_0/f_s$.
% The Kalman notch filter (R. Sameni, "A linear Kalman notch filter for power-line interference
% cancellation", AISP 2012, pp. 604-610, https://doi.org/10.1109/AISP.2012.6313817) takes this
% recursion as the state model of the power-line interference (PLI), with a small model error $w_n$
% that lets the amplitude and phase drift:
% $$X_{n+1} = A X_n + b\, w_n, \quad y_n = h^T X_n + v_n, \quad
% A = \begin{bmatrix} 2\cos\omega_0 & -1 \\ 1 & 0 \end{bmatrix}, \quad b = h = \begin{bmatrix} 1 \\ 0 \end{bmatrix},$$
% where $X_n = [x_n, x_{n-1}]^T$ holds two samples of the interference and the recorded signal
% $y_n$ is the interference plus the signal of interest $v_n$ (the ECG or EEG), which plays the role
% of the observation noise. The filter estimates the interference and subtracts it. Because the
% recursion holds for every amplitude and phase, neither needs to be known or estimated separately:
% they are carried by the state, which the filter sets from the first samples (through the initial
% state $X_0$ and its covariance $P_0$) and keeps updating.
%
% **The equivalent notch.** The model has its eigenvalues $e^{\pm j\omega_0}$ on the unit circle
% (marginally stable) but is controllable and observable, so the Kalman gain converges. Once it has
% converged, the filter is a linear time-invariant second-order notch, whose shape depends only on
% $\gamma = q/r$, the ratio of the model error variance $q$ and the signal variance $r$, and on
% $f_0/f_s$. A small $\gamma$ trusts the sinusoid model: narrow notch, slow tracking. A large
% $\gamma$ gives a wide notch that follows fast amplitude changes.
%
% In OSET, `notch_filter_kalman_ar` implements this model (Q = q, R = r), with the Kalman filter
% (causal) and the Rauch-Tung-Striebel smoother (non-causal) outputs; `notch_filter_kalman_adaptive`
% adapts q to the innovations; `notch_filter_kalman` is the same filter with a rotation state model.
% This tutorial checks the equivalent notch numerically, shows how $\gamma$ sets the notch width,
% and applies the filter to an ECG with an amplitude-modulated interference, to a step change of the
% interference, to harmonics and to a real EEG. All P0, X0, Q and R values are set here. The ECG
% filtering pipeline (ecg/example_ecg_kalman_notch) uses the same conventions, and
% generic/example_notch_kalman_filters compares the Kalman notch with other notch filters of OSET.
% The stability of the filter is studied in generic/example_notch_filter_kalman_stability.

clear
close all
clc

%% 1. The steady-state gain and the equivalent notch
% With a fixed R (gamma = 1 in the function), the Kalman gain does not depend on the data, only on
% Q/R, f0/fs and P0. It is obtained by running `notch_filter_kalman_ar` on an impulse at sample
% 15000 of a zero signal, with Q = $\gamma$, R = 1, P0 = I and X0 = 0. The zero initial state makes
% the output the impulse response of the filter, and the gain has converged long before the
% impulse. With the converged gain $K = [k_1, k_2]^T$, the filter output
% $y_n - h^T\hat X_n$ (the signal minus the a posteriori interference estimate) is
% $$G(z) = \alpha\,\frac{1 - 2\cos\omega_0\, z^{-1} + z^{-2}}{1 + (2 k_1\cos\omega_0 - k_2 -
% 2\cos\omega_0)\, z^{-1} + \alpha\, z^{-2}},\qquad \alpha = 1 - k_1 = \frac{1}{\tilde p + 1},$$
% with $\tilde p = p_1/r$ the steady-state a priori variance of the interference sample relative to
% r. The zeros are fixed at $e^{\pm j\omega_0}$; the poles, of radius $\sqrt{\alpha}$, approach
% them as $\gamma$ (and $\tilde p$) decreases.
fs = 1000; f0 = 50; % Hz
w0 = 2*pi*f0/fs;
n_conv = 20000; i_imp = 15001; % samples of the gain run, position of the impulse
gammas = [1e-7 1e-6 1e-5 1e-4 1e-3 1e-2];
colors = [0.267 0.005 0.329; 0.262 0.242 0.521; 0.179 0.434 0.557; 0.12 0.604 0.541; 0.304 0.765 0.42; 0.741 0.873 0.15];
Kss = zeros(2, length(gammas)); g_kf = cell(1, length(gammas));
for j = 1 : length(gammas)
    [Kss(:, j), g_kf{j}] = steady_state(gammas(j), f0, fs, n_conv, i_imp);
    [b, a] = notch_coefficients(Kss(:, j), f0, fs);
    d = zeros(1, length(g_kf{j})); d(1) = 1;
    dif = max(abs(filter(b, a, d) - g_kf{j}));
    fprintf('gamma = %.0e: K = [%.5f, %.5f], p~ = %.5f, pole radius %.5f; |KF impulse response - closed form| <= %.1e\n', ...
        gammas(j), Kss(1, j), Kss(2, j), Kss(1, j)/(1 - Kss(1, j)), sqrt(1 - Kss(1, j)), dif);
end

%% Figure 1: poles and zeros of the equivalent notch
% What to look for: the zeros (circles) sit on the unit circle at $\pm$50 Hz for every $\gamma$; the
% poles (crosses) lie on the same radial line, inside the circle, and move toward the zeros as
% $\gamma$ decreases (radius from 0.86 at $\gamma$ = 1e-2 to 0.9995 at 1e-7): the closer the
% poles, the narrower the notch.
figure('Units', 'inches', 'Position', [1 1 14 6]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
th = linspace(0, 2*pi, 721);
z = roots([1, -2*cos(w0), 1]);
for panel = 1 : 2
    nexttile; hold on
    plot(cos(th), sin(th), 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
    for j = 1 : length(gammas)
        [~, a] = notch_coefficients(Kss(:, j), f0, fs);
        p = roots(a);
        plot(real(p), imag(p), 'x', 'Color', colors(j, :), 'MarkerSize', 9, 'LineWidth', 2, 'DisplayName', sprintf('poles, \\gamma = %.0e', gammas(j)));
    end
    plot(real(z), imag(z), 'ko', 'MarkerSize', 11, 'LineWidth', 1.5, 'DisplayName', 'zeros (all \gamma)');
    axis equal; grid on; box on; xlabel('Real part');
    if panel == 1
        ylabel('Imaginary part'); title('z-plane'); xlim([-1.1 1.1]); ylim([-1.1 1.1]);
    else
        xlim(cos(w0) + [-0.12 0.02]); ylim(sin(w0) + [-0.08 0.05]);
        title('Zoom near e^{j\omega_0} (50 Hz)');
        legend('Location', 'eastoutside');
    end
end
title(tl, 'Figure 1. Poles and zeros of the steady-state Kalman notch (f0 = 50 Hz, fs = 1 kHz) for six values of \gamma = q/r');

%% Figure 2: the steady-state magnitude responses, Kalman filter against the closed form
% What to look for: the closed-form responses (lines) and the measured response of the converged
% Kalman filter (dots: the DFT of its impulse response) coincide for every $\gamma$. The impulse
% responses agree to 1e-10 or better (printed above), so after its convergence the Kalman notch is
% exactly this second-order IIR notch. The notch widens with $\gamma$, and for large $\gamma$ the
% pass band near the notch is attenuated a little: $|G| = \alpha$ far from $f_0$ falls below 1 as
% $\tilde p$ grows.
f_plot = linspace(0, 100, 2001);
figure('Units', 'inches', 'Position', [1 1 14 6]); hold on
for j = 1 : length(gammas)
    [b, a] = notch_coefficients(Kss(:, j), f0, fs);
    G = freqz(b, a, f_plot, fs);
    G_kf = freqz(g_kf{j}, 1, f_plot(1 : 50 : end), fs);
    plot(f_plot, 20*log10(abs(G) + 1e-12), 'Color', colors(j, :), 'LineWidth', 1.5, 'DisplayName', sprintf('\\gamma = %.0e', gammas(j)));
    plot(f_plot(1 : 50 : end), 20*log10(abs(G_kf) + 1e-12), 'o', 'Color', colors(j, :), 'MarkerFaceColor', colors(j, :), 'MarkerSize', 3, 'HandleVisibility', 'off');
end
plot(NaN, NaN, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 3, 'DisplayName', 'Kalman filter (DFT of its impulse response)');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)'); ylim([-40 2]); grid on; box on
legend('Location', 'eastoutside');
title('Figure 2. Steady-state magnitude response of the Kalman notch: closed form (lines) and Kalman filter (dots)');

%% 2. Choosing $\gamma$ for a notch width
% The -3 dB width of the notch is measured on the closed-form response (0.001 Hz grid) for
% $\gamma$ from 1e-7 to 1e-2 and three sampling frequencies (f0 = 50 Hz).
fs_list = [250 500 1000];
widths = zeros(length(fs_list), length(gammas));
for i = 1 : length(fs_list)
    for j = 1 : length(gammas)
        widths(i, j) = notch_width(steady_state(gammas(j), f0, fs_list(i), n_conv, i_imp), f0, fs_list(i));
    end
    g_1hz = 10^interp1(log10(widths(i, :)), log10(gammas), 0);
    fprintf('fs = %g Hz: -3 dB width (Hz) per gamma:', fs_list(i));
    fprintf(' %.0e: %.3f', [gammas; widths(i, :)]);
    fprintf(' -> 1 Hz for gamma = %.1e\n', g_1hz);
end

%% Figure 3: the notch width versus $\gamma$
% What to look for: the width grows about as $\sqrt{\gamma}$ (a factor of 3.2 per decade of
% $\gamma$). For the same $\gamma$ it is larger at a higher sampling frequency, because $\gamma$
% is a per-sample ratio. The same width therefore needs a $\gamma$ about 10 times smaller for every
% doubling of fs. For a 1 Hz notch, $\gamma$ is 5.4e-4, 5.3e-5 and 3.7e-6 at 250, 500 and
% 1000 Hz. To choose $\gamma$ for a target width, read it from the curve of your sampling
% frequency.
figure('Units', 'inches', 'Position', [1 1 10 6]);
for i = 1 : length(fs_list)
    loglog(gammas, widths(i, :), 'o-', 'DisplayName', sprintf('fs = %g Hz', fs_list(i))); hold on
end
yline(1, ':', 'Color', [0.4 0.4 0.4], 'DisplayName', '1 Hz');
xlabel('\gamma = q/r'); ylabel('-3 dB notch width (Hz)'); grid on
legend('Location', 'northwest');
title('Figure 3. Width of the steady-state Kalman notch versus \gamma (f0 = 50 Hz)');

%% 3. An ECG with an amplitude-modulated interference
% Lead II of a PTB record (20 s, 1 kHz, mV, baseline removed with a 0.5 Hz lowpass) is the clean
% ECG. A 60 Hz interference is added, with an amplitude modulated at 0.2 Hz between 0.02 and
% 0.18 mV: $(0.1 + 0.08 \sin 2\pi 0.2 t)\sin(2\pi 60 t + 0.4)$ mV. The record has a 50 Hz line of
% its own, so 60 Hz is used here, to keep the clean reference free of the added interference.
% The Kalman notch uses R = var(y), the variance of the recorded signal (dominated by the ECG),
% Q = $\gamma$ R, P0 = mean(y$^2$) I and X0 = [y(2), y(1)]. These are the conventions of
% ecg/example_ecg_kalman_notch. The comparison is OSET's zero-phase IIR notch (`notch_filter_iir`)
% with the quality factors q = 30 and 50. The SNR improvement is the power of the added interference
% divided by the power of the output error (output minus the clean ECG), in dB, after the first
% second.
rec = load('ecg_0011.mat');
fs_e = rec.fs;
ecg = rec.data(2, 1 : 20000);
ecg = ecg - lp_filter_zero_phase(ecg, 0.5/fs_e);
t = (0 : length(ecg) - 1)/fs_e;
f_pli = 60; % Hz
pli = (0.1 + 0.08*sin(2*pi*0.2*t)).*sin(2*pi*f_pli*t + 0.4); % mV
y = ecg + pli;
after1 = t >= 1;
snr_gain = @(out, interference) 10*log10(sum(interference(after1).^2)/sum((out(after1) - ecg(after1)).^2));
R = var(y); % mV^2
P0 = mean(y.^2)*eye(2);
X0 = [y(2); y(1)];
g_list = [1e-6 1e-5 1e-4];
outputs = cell(length(g_list), 3);
for j = 1 : length(g_list)
    [y1, y2, ~, ~, ~, K] = notch_filter_kalman_ar(y, f_pli, fs_e, 1, g_list(j)*R, R, 1, X0, P0);
    outputs(j, :) = {y1(:)', y2(:)', K};
    fprintf('Kalman notch, gamma = %.0e: SNR improvement %.1f dB (filter), %.1f dB (smoother)\n', ...
        g_list(j), snr_gain(outputs{j, 1}, pli), snr_gain(outputs{j, 2}, pli));
end
q_list = [30 50];
iir = cell(1, 2);
for j = 1 : 2
    iir{j} = notch_filter_iir(y, fs_e, f_pli, 'q', q_list(j));
    iir{j} = iir{j}(:)';
    fprintf('IIR notch (zero-phase), q = %g: SNR improvement %.1f dB\n', q_list(j), snr_gain(iir{j}, pli));
end

%% Figure 4: the ECG, the Kalman notch and a fixed IIR notch
% What to look for: on 0.6 s near the maximum of the modulation (top), the outputs fall on the clean
% ECG. The errors (bottom, magnified) differ. The Kalman smoother with $\gamma$ = 1e-4 (blue) leaves
% the smallest error, 31 dB below the interference. The causal Kalman filter (orange) lags the
% amplitude changes and gains only 21 dB. The IIR notch with q = 50 (red), which is narrower,
% leaves a residual interference: it gains 25 dB against 32 dB at q = 30. A notch that is too
% narrow cannot follow the sidebands of the modulation.
js = 3; % gamma = 1e-4
zoom_ = t >= 6.4 & t < 7.0;
figure('Units', 'inches', 'Position', [1 1 14 8]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(t(zoom_), y(zoom_), 'Color', [0.7 0.7 0.7], 'LineWidth', 1); hold on
plot(t(zoom_), ecg(zoom_), 'k', 'LineWidth', 2);
plot(t(zoom_), outputs{js, 2}(zoom_), 'Color', [0 0.447 0.741], 'LineWidth', 1);
ylabel('Amplitude (mV)'); grid on
legend('ECG + interference', 'clean ECG', sprintf('Kalman smoother (\\gamma = %.0e)', g_list(js)), 'Location', 'eastoutside');
ax2 = nexttile;
plot(t(zoom_), 1000*(outputs{js, 2}(zoom_) - ecg(zoom_)), 'Color', [0 0.447 0.741], 'LineWidth', 1.2); hold on
plot(t(zoom_), 1000*(outputs{js, 1}(zoom_) - ecg(zoom_)), 'Color', [0.85 0.325 0.098], 'LineWidth', 1);
plot(t(zoom_), 1000*(iir{2}(zoom_) - ecg(zoom_)), 'Color', [0.84 0.15 0.16], 'LineWidth', 1);
ylabel('Error (uV)'); xlabel('Time (s)'); grid on
legend('Kalman smoother', 'Kalman filter (causal)', 'IIR notch, q = 50', 'Location', 'eastoutside');
linkaxes([ax1 ax2], 'x');
title(tl, 'Figure 4. ECG with an amplitude-modulated 60 Hz interference (0.6 s): outputs (top) and their errors (bottom)');

%% Figure 5: the Kalman gain converges
% What to look for: from the uninformative start (P0 = mean(y$^2$) I), the two gains fall within
% about 0.2 s to their steady state (dashed: the values of the gain run of section 1 for the same
% $\gamma$ at fs = 1 kHz). After that, the filter is the fixed notch of Figure 2.
K_ecg = outputs{js, 3};
K_ss = steady_state(g_list(js), f_pli, fs_e, n_conv, i_imp);
first = t < 1;
figure('Units', 'inches', 'Position', [1 1 14 5]);
cl = {[0 0.447 0.741], [0.466 0.674 0.188]};
for i = 1 : 2
    semilogy(t(first), K_ecg(i, first), 'Color', cl{i}, 'LineWidth', 1.5, 'DisplayName', sprintf('k_%d', i)); hold on
    yline(K_ss(i), '--', 'Color', cl{i}, 'LineWidth', 1, 'DisplayName', sprintf('steady-state k_%d', i));
end
xlabel('Time (s)'); ylabel('Kalman gain (dimensionless)'); grid on
legend('Location', 'eastoutside');
title(sprintf('Figure 5. Kalman gain during the first second (\\gamma = %.0e)', g_list(js)));

%% 4. Adaptive $\gamma$: a step in the interference
% `notch_filter_kalman_adaptive` sets, at every sample,
% $q_n = \bar q\, \mu_n$, where $\mu_n$ is the mean over the last L samples of the squared
% innovations normalized by their predicted variance $h^T P^- h + r$. While the model fits,
% $\mu_n \approx 1$ and the notch keeps the width set by $\bar\gamma = \bar q/r$; when the
% interference changes, the innovations grow, $\mu_n$ and $q_n$ grow and the notch widens until the
% filter has caught up. The function returns the gain, not $\mu_n$: the gain $k_1$ shows the
% adaptation. Test: the interference amplitude steps from 0.05 to 1 mV at t = 10 s (e.g. an
% electrode contact change), with $\bar\gamma$ = 1e-6, L = 0.2 s, R = the variance of the first 5 s
% of the recording (before the step), and the same P0 and X0 conventions.
pli_step = (0.05*(t < 10) + 1.0*(t >= 10)).*sin(2*pi*f_pli*t + 0.4); % mV
y_s = ecg + pli_step;
R_s = var(y_s(t < 5));
P0_s = mean(y_s.^2)*eye(2);
X0_s = [y_s(2); y_s(1)];
g_bar = 1e-6;
fixed = cell(1, 6); adaptive = cell(1, 6);
[fixed{:}] = notch_filter_kalman_ar(y_s, f_pli, fs_e, 1, g_bar*R_s, R_s, 1, X0_s, P0_s);
[adaptive{:}] = notch_filter_kalman_adaptive(y_s, f_pli, fs_e, 0.2, g_bar*R_s, X0_s, P0_s, R_s);
rms_uV = @(e, m) 1000*sqrt(mean(e(m).^2));
names_s = {'fixed gamma', 'adaptive gamma'};
outs_s = {fixed, adaptive};
for j = 1 : 2
    e = outs_s{j}{1}(:)' - ecg;
    e2 = outs_s{j}{2}(:)' - ecg;
    fprintf('%s: RMS error %.1f uV before the step, %.0f uV in the first second after it, %.0f uV in the second, %.1f uV after 12 s; smoother: %.1f uV in 11-12 s\n', ...
        names_s{j}, rms_uV(e, t >= 1 & t < 10), rms_uV(e, t >= 10 & t < 11), rms_uV(e, t >= 11 & t < 12), rms_uV(e, t >= 12), rms_uV(e2, t >= 11 & t < 12));
end

%% Figure 6: the adaptive notch after the step
% What to look for: after the step (top, the error envelope of the causal filters), the adaptive
% filter (blue) converges faster than the fixed one (orange): its error over 11-12 s is about half,
% and after 12 s it is 4 uV against 10 uV. Its gain $k_1$ (bottom) rises at the step to about
% 0.005, against 0.003, and returns to the fixed value once the model fits again. Before the step
% both filters behave the same.
win = t >= 9 & t < 14;
c_f = [0.85 0.325 0.098]; c_a = [0 0.447 0.741];
figure('Units', 'inches', 'Position', [1 1 14 8]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
semilogy(t(win), 1000*abs(fixed{1}(win)' - ecg(win)) + 1e-3, 'Color', c_f, 'LineWidth', 0.6); hold on
semilogy(t(win), 1000*abs(adaptive{1}(win)' - ecg(win)) + 1e-3, 'Color', c_a, 'LineWidth', 0.6);
ylabel('|Error| (uV)'); ylim([0.1 2000]); grid on
legend('fixed \gamma', 'adaptive \gamma', 'Location', 'eastoutside');
ax2 = nexttile;
plot(t(win), fixed{6}(1, win), 'Color', c_f, 'LineWidth', 1.5); hold on
plot(t(win), adaptive{6}(1, win), 'Color', c_a, 'LineWidth', 1.5);
ylabel('Kalman gain k_1'); xlabel('Time (s)'); grid on
legend('fixed \gamma', 'adaptive \gamma', 'Location', 'eastoutside');
for ax = [ax1 ax2]
    xline(ax, 10, 'k:', 'HandleVisibility', 'off');
end
linkaxes([ax1 ax2], 'x');
title(tl, 'Figure 6. A step of the interference amplitude at 10 s (dotted): error of the causal filters (top) and their gain (bottom)');

%% 5. Harmonics: cascaded notches
% The interference now has the 3rd and 5th harmonics: 0.1, 0.05 and 0.03 mV at 60, 180 and 300 Hz.
% One Kalman notch per harmonic, each the smoother of `notch_filter_kalman_ar` with $\gamma$ =
% 1e-5, is applied in cascade (the output of one is the input of the next). An augmented model with
% a block-diagonal A, one 2 x 2 block per harmonic, is the joint alternative; it is not implemented
% in the toolbox.
fh_list = [60 180 300]; amp_list = [0.1 0.05 0.03]; % Hz, mV
pli_h = zeros(size(t));
for j = 1 : 3
    pli_h = pli_h + amp_list(j)*sin(2*pi*fh_list(j)*t + 0.4);
end
y_h = ecg + pli_h;
out_h = y_h;
for j = 1 : 3
    R_h = var(out_h);
    [~, out_h] = notch_filter_kalman_ar(out_h, fh_list(j), fs_e, 1, 1e-5*R_h, R_h, 1, [out_h(2); out_h(1)], mean(out_h.^2)*eye(2));
    out_h = out_h(:)';
end
fprintf('Harmonics: SNR improvement %.1f dB\n', snr_gain(out_h, pli_h));
nw = 4000; % Welch window (samples): 0.25 Hz resolution
[S1, f_w] = pwelch(y_h, hamming(nw), nw/2, nw, fs_e);
S2 = pwelch(out_h, hamming(nw), nw/2, nw, fs_e);
S3 = pwelch(ecg, hamming(nw), nw/2, nw, fs_e);

%% Figure 7: the spectra before and after the cascade
% What to look for: the three lines (grey) are removed down to the level of the clean ECG spectrum
% (black); the cascade output (blue) lies on the clean spectrum everywhere else, apart from a narrow
% dip at each harmonic where the ECG's own power is removed as well. The record's own 50, 150 and
% 250 Hz lines are kept: the notches do not target them.
figure('Units', 'inches', 'Position', [1 1 14 5.5]);
plot(f_w, 10*log10(S1), 'Color', [0.6 0.6 0.6], 'LineWidth', 2); hold on
plot(f_w, 10*log10(S3), 'k', 'LineWidth', 2);
plot(f_w, 10*log10(S2), 'Color', [0 0.447 0.741], 'LineWidth', 1);
xlim([0 350]); xlabel('Frequency (Hz)'); ylabel('PSD (dB re 1 mV^2/Hz)'); grid on
legend('ECG + interference', 'clean ECG', 'after the cascade', 'Location', 'eastoutside');
title('Figure 7. Spectra before and after three cascaded Kalman notches (60, 180 and 300 Hz)');

%% 6. Real data: the mains line in an EEG
% Channel C3 of an I-CARE EEG (fs = 256 Hz, 39 s, physical unit not documented, "units" below)
% carries a 60 Hz mains line far above the EEG. Kalman smoother with $\gamma$ = 1e-4 (a notch of
% about 0.4 Hz at this sampling frequency), R = var(y), P0 = mean(y$^2$) I, X0 = [y(2), y(1)].
rec_eeg = load('eeg_ecg_0003.mat');
fs_g = double(rec_eeg.fs);
eeg = double(rec_eeg.data(1, :));
eeg = eeg - mean(eeg);
t_g = (0 : length(eeg) - 1)/fs_g;
R_g = var(eeg);
[~, eeg_clean] = notch_filter_kalman_ar(eeg, 60, fs_g, 1, 1e-4*R_g, R_g, 1, [eeg(2); eeg(1)], mean(eeg.^2)*eye(2));
eeg_clean = eeg_clean(:)';
nw_g = 1024; % Welch window (samples): 0.25 Hz resolution
[S_g, f_g] = pwelch(eeg, hamming(nw_g), nw_g/2, nw_g, fs_g);
S_gc = pwelch(eeg_clean, hamming(nw_g), nw_g/2, nw_g, fs_g);
[~, i60] = min(abs(f_g - 60));
neigh = abs(f_g - 60) > 2 & abs(f_g - 60) < 6;
fprintf('EEG, before: 60 Hz line %.1f dB above the neighbouring spectrum (2-6 Hz away)\n', 10*log10(S_g(i60)/median(S_g(neigh))));
fprintf('EEG, after: 60 Hz line %.1f dB above the neighbouring spectrum (2-6 Hz away)\n', 10*log10(S_gc(i60)/median(S_gc(neigh))));

%% Figure 8: the EEG before and after
% What to look for: in 1 s of the EEG (top), the 60 Hz oscillation that hides the EEG is gone after
% the notch; in the spectrum (bottom), the line drops to the level of the neighbouring EEG spectrum
% and the rest of the spectrum is unchanged.
zoom_g = t_g >= 10 & t_g < 11;
figure('Units', 'inches', 'Position', [1 1 14 8]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile;
plot(t_g(zoom_g), eeg(zoom_g), 'Color', [0.6 0.6 0.6], 'LineWidth', 1); hold on
plot(t_g(zoom_g), eeg_clean(zoom_g), 'Color', [0 0.447 0.741], 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('C3 (units)'); grid on
legend('recorded', 'after the Kalman notch', 'Location', 'eastoutside');
nexttile;
plot(f_g, 10*log10(S_g), 'Color', [0.6 0.6 0.6], 'LineWidth', 1.5); hold on
plot(f_g, 10*log10(S_gc), 'Color', [0 0.447 0.741], 'LineWidth', 1);
xlabel('Frequency (Hz)'); ylabel('PSD (dB re 1 unit^2/Hz)'); grid on
legend('recorded', 'after the Kalman notch', 'Location', 'eastoutside');
title(tl, 'Figure 8. A real EEG (C3, fs = 256 Hz) with a 60 Hz mains line: 1 s (top) and spectra (bottom)');

%% 7. Filter or smoother?
% The smoother runs backward over the filter estimates (Rauch-Tung-Striebel), so it uses the future
% samples: it has no lag and a smaller error, but it needs the whole record. The results above
% compare the two. For the amplitude-modulated interference, the smoother gains 3 dB more than the
% filter at $\gamma$ = 1e-6 and 10 dB more at 1e-5 and 1e-4. After the step, its error over
% 11-12 s is about half that of the filter (51 against 102 uV with the fixed $\gamma$, 21 against
% 44 uV with the adaptive one). Use the filter for real-time processing, and the smoother offline.

function [K, g] = steady_state(gamma, f0, fs, n, i_imp)
% Converged Kalman gain and impulse response of notch_filter_kalman_ar (Q = gamma, R = 1)
d = zeros(1, n); d(i_imp) = 1;
[y1, ~, ~, ~, ~, Kg] = notch_filter_kalman_ar(d, f0, fs, 1, gamma, 1, 1, zeros(2, 1), eye(2));
K = Kg(:, i_imp - 1);
g = y1(i_imp : end); g = g(:)';
end

function [b, a] = notch_coefficients(K, f0, fs)
% Closed-form equivalent notch G(z) = b(z)/a(z) from the converged gain K
c = cos(2*pi*f0/fs);
alpha = 1 - K(1);
b = alpha*[1, -2*c, 1];
a = [1, 2*c*K(1) - K(2) - 2*c, alpha];
end

function w = notch_width(K, f0, fs)
% -3 dB width (Hz) of the closed-form notch
[b, a] = notch_coefficients(K, f0, fs);
lo = max(f0 - 40, 0.001); hi = min(f0 + 40, fs/2);
f = lo + 0.001*(0 : round((hi - lo)/0.001) - 1);
G = freqz(b, a, f, fs);
stop = abs(G).^2 < 0.5;
w = max(f(stop)) - min(f(stop));
end
