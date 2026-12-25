% example_notch_filter_kalman_stability - Stability and convergence of the
%   Kalman notch filter: why the gain converges from any start, and the
%   notch it converges to.
%
% Revision History:
%   2018: First release (testKFNotchStability)
%   2026: Renamed (snake_case); notch_filter_kalman replaces KFNotch.
%       Rewritten after the stability analysis of R. Sameni, AISP 2012
%       (https://doi.org/10.1109/AISP.2012.6313817), with the model of the
%       paper (notch_filter_kalman_ar): open- and closed-loop eigenvalues,
%       the DARE root and the determinant of the steady-state covariance
%       against the converged filter, convergence from three P0, and the
%       equivalent notch along the run. Python twin:
%       python/examples/generic/example_notch_filter_kalman_stability.py
%   2026: Renamed from test_notch_filter_kalman_stability (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2018
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Stability and convergence of the Kalman notch filter: why the gain converges from any start, and the notch it converges to.
% The Kalman notch filter (R. Sameni, "A linear Kalman notch filter for power-line interference
% cancellation", AISP 2012, pp. 604-610, https://doi.org/10.1109/AISP.2012.6313817) models the
% power-line interference by the state $X_n = [x_n, x_{n-1}]^T$ with
% $$X_{n+1} = A X_n + b\, w_n,\quad y_n = h^T X_n + v_n,\quad
% A = \begin{bmatrix} 2\cos\omega_0 & -1 \\ 1 & 0 \end{bmatrix},\quad b = h = \begin{bmatrix}1\\0\end{bmatrix},$$
% with $\omega_0 = 2\pi f_0/f_s$, model error variance q and signal (observation noise) variance r.
% In this tutorial, `notch_filter_kalman_ar` implements the model, with Q = q and R = r. Its stability
% rests on four facts, each checked numerically below.
%
% 1. The eigenvalues of $A$ are $e^{\pm j\omega_0}$: they lie on the unit circle, so the model itself
%    is only marginally stable. A sinusoid neither grows nor decays.
% 2. The controllability matrix $[b,\ Ab]$ and the observability matrix $[h,\ A^T h]$ both have rank
%    2. The model error reaches both states, and both states are seen in the observation.
% 3. For such a model, the Riccati recursion of the Kalman filter converges, from any non-negative
%    initial covariance $P_0$, to the unique stabilizing solution of the discrete algebraic Riccati
%    equation (DARE). The steady-state filter is stable: the eigenvalues of $(I - \bar K h^T) A$ lie
%    inside the unit circle.
% 4. Normalized by r, the DARE reduces to one equation in $\tilde p = p_1/r$ (the a priori variance of
%    the interference sample):
%    $$\tilde p^4 + (4 - 4c^2 - \gamma)\tilde p^3 + (4 - 4c^2 - 5\gamma)\tilde p^2 - 8\gamma\tilde p
%    - 4\gamma = 0,\qquad c = \cos\omega_0,\ \gamma = q/r.$$
%    It has exactly one real non-negative root. The other elements of $\tilde P = P/r$ follow from it:
%    $\tilde p_2 = 2c\,\tilde p/(\tilde p + 2)$ and $\tilde p_3 = \tilde p/(\tilde p + 1)$. Its
%    determinant is $\det\tilde P = \gamma \ge 0$, so $\tilde P$ is positive definite for every
%    $\gamma > 0$.
%
% The example checks these facts on the filter itself, then shows the converged filter on an ECG
% with a 50 Hz interference: its equivalent notch, and how the notch narrows to it during the first
% second. The filtering itself (amplitude-modulated interference, adaptive $\gamma$, harmonics,
% real recordings) is the subject of generic/example_notch_filter_kalman.

clear
close all
clc

%% The model: eigenvalues, controllability and observability
fs = 1000; f0 = 50; % Hz
w0 = 2*pi*f0/fs;
c = cos(w0);
A = [2*c, -1; 1, 0];
b = [1; 0];
h = [1; 0];
eig_A = eig(A);
fprintf('Eigenvalues of A: %.4f +/- %.4fj, modulus %.12f, angle +/-%.3f deg (= 360 f0/fs = %g deg)\n', ...
    real(eig_A(1)), abs(imag(eig_A(1))), abs(eig_A(1)), abs(angle(eig_A(1)))*180/pi, 360*f0/fs);
fprintf('rank [b, Ab] = %d, rank [h, A^T h] = %d\n', rank([b, A*b]), rank([h, A'*h]));

%% The steady state from the filter and from the DARE
% For each $\gamma$, `notch_filter_kalman_ar` is run on 20000 samples of a zero signal, with
% Q = $\gamma$, R = 1, gamma = 1 (fixed R; the first argument after fs, the window of the adaptation
% of R, then has no effect), X0 = 0 and P0 = I. With a fixed R the gain and the covariances do not
% depend on the data. The last a priori covariance gives the converged $\tilde p$, compared with the
% non-negative real root of the quartic.
gammas = logspace(-7, 0, 8);
p_kf = zeros(size(gammas)); det_kf = zeros(size(gammas)); closed_loop = zeros(2, length(gammas));
for j = 1 : length(gammas)
    g = gammas(j);
    roots_ok = dare_root(g, c);
    [K, Pbar] = run_gain(g, eye(2), 20000, f0, fs);
    P_end = Pbar(:, :, end);
    p_kf(j) = P_end(1, 1);
    det_kf(j) = det(P_end);
    closed_loop(:, j) = eig((eye(2) - K(:, end)*h')*A);
    fprintf('gamma = %.0e: %d non-negative real root, p~ = %.6g (DARE), %.6g (Kalman filter); det(P~) = %.3g; closed-loop eigenvalue modulus %.6f\n', ...
        g, length(roots_ok), roots_ok(1), P_end(1, 1), det(P_end), abs(closed_loop(1, j)));
end

%% Figure 1: open-loop and closed-loop eigenvalues
% What to look for: the eigenvalues of the model $A$ (black circles) are on the unit circle at
% $\pm$18 degrees (50 Hz at 1 kHz); the eigenvalues of the steady-state filter $(I - \bar K h^T)A$
% (crosses) are inside it for every $\gamma$, on the same radial lines, and approach the circle as
% $\gamma$ decreases (modulus 0.9995 at $\gamma$ = 1e-7, 0.49 at $\gamma$ = 1): the filter is
% stable, and the closer the eigenvalues to the circle, the narrower the notch and the slower the
% filter.
th = linspace(0, 2*pi, 721);
colors = [0.267 0.005 0.329; 0.279 0.175 0.483; 0.228 0.327 0.547; 0.17 0.456 0.558; 0.124 0.578 0.548; 0.176 0.698 0.491; 0.413 0.803 0.357; 0.741 0.873 0.15];
figure('Units', 'inches', 'Position', [1 1 14 6]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for panel = 1 : 2
    nexttile; hold on
    plot(cos(th), sin(th), 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
    for j = 1 : length(gammas)
        e = closed_loop(:, j);
        plot(real(e), imag(e), 'x', 'Color', colors(j, :), 'MarkerSize', 9, 'LineWidth', 2, ...
            'DisplayName', sprintf('(I - Kh^T)A, \\gamma = %.0e', gammas(j)));
    end
    plot(real(eig_A), imag(eig_A), 'ko', 'MarkerSize', 11, 'LineWidth', 1.5, 'DisplayName', 'A (the model)');
    axis equal; grid on; box on; xlabel('Real part');
    if panel == 1
        ylabel('Imaginary part'); title('z-plane'); xlim([-1.1 1.1]); ylim([-1.1 1.1]);
    else
        xlim([0.5 1]); ylim([0.15 0.4]); title('Zoom on the upper eigenvalues');
        legend('Location', 'eastoutside', 'FontSize', 8);
    end
end
title(tl, 'Figure 1. Eigenvalues of the model (on the unit circle) and of the steady-state Kalman filter (inside it)');

%% Figure 2: the DARE root and the converged filter
% What to look for: the converged $\tilde p$ of the Kalman filter (dots) lies on the root of the
% quartic (line) for every $\gamma$ over seven decades. For small $\gamma$, $\tilde p$ grows as
% $\sqrt{\gamma}/\sin\omega_0$ (dashed), and the notch width with it.
g_fine = logspace(-7, 0, 71);
p_fine = arrayfun(@(g) dare_root(g, c), g_fine);
figure('Units', 'inches', 'Position', [1 1 10 6]);
loglog(g_fine, p_fine, 'k', 'LineWidth', 1.5); hold on
loglog(gammas, p_kf, 'o', 'Color', [0.84 0.15 0.16], 'MarkerFaceColor', [0.84 0.15 0.16], 'MarkerSize', 7);
loglog(g_fine, sqrt(g_fine)/sin(w0), 'k--', 'LineWidth', 1);
xlabel('\gamma = q/r'); ylabel('p~ = p_1/r'); grid on
legend('DARE root (quartic)', 'Kalman filter after 20000 samples', '\surd\gamma / sin\omega_0', 'Location', 'northwest');
title('Figure 2. Steady-state a priori variance from the DARE and from the Kalman filter');

%% Figure 3: the determinant of the steady-state covariance
% What to look for: $\det\tilde P$ of the converged filter equals $\gamma$ (the identity line) for
% every $\gamma$: the steady-state covariance is positive definite whenever $\gamma > 0$, which
% guarantees the stability and the convergence of the filter.
figure('Units', 'inches', 'Position', [1 1 10 6]);
loglog(g_fine, g_fine, 'k', 'LineWidth', 1.5); hold on
loglog(gammas, det_kf, 'o', 'Color', [0.84 0.15 0.16], 'MarkerFaceColor', [0.84 0.15 0.16], 'MarkerSize', 7);
xlabel('\gamma = q/r'); ylabel('det P~'); grid on
legend('identity, det = \gamma', 'det of the Kalman filter''s P~', 'Location', 'northwest');
title('Figure 3. Determinant of the steady-state a priori covariance (normalized by r) versus \gamma');

%% An ECG with 50 Hz interference
% The single-lead ECG ecg_0001 (fs = 1 kHz, units not documented, "units" below), with its baseline
% removed (0.7 Hz lowpass), plus a 50 Hz interference of amplitude $(0.015 + 0.001\sin 2\pi 0.1 t)/
% \sigma$ units, with $\sigma$ the standard deviation of the ECG. Kalman notch with R = var(ECG)
% (the variance of the signal of interest, known in this simulation), Q = $\gamma$ R with
% $\gamma$ = 1e-4, X0 = [x(2), x(1)] and P0 = mean(x$^2$) I.
rec = load('ecg_0001.mat');
data = rec.data(1, :);
data = data - lp_filter_zero_phase(data, 0.7/fs);
t = (0 : length(data) - 1)/fs;
x = data + (0.015 + 0.001*sin(2*pi*0.1*t)).*sin(2*pi*f0*t)/std(data);
R = var(data);
g_ecg = 1e-4;
X0 = [x(2); x(1)];
P0 = mean(x.^2)*eye(2);
[y1, y2, Pbar_ecg, ~, ~, K_ecg] = notch_filter_kalman_ar(x, f0, fs, 1, g_ecg*R, R, 1, X0, P0);
y2 = y2(:)';

%% Figure 4: the start does not matter
% The same ECG filtered with three initial covariances, P0 = $10^{-3}$, 1 and $10^{3}$ times
% r I (from overconfident to uninformative).
% What to look for: the gain $k_1$ (top) and the normalized a priori variance $p_1/r$ (bottom) start
% from very different values and reach the same steady state (dashed: the DARE root and its gain
% $\tilde p/(\tilde p + 1)$) within about 0.1 s. The filter forgets its initialization, as the
% controllability and observability guarantee.
p_ss = dare_root(g_ecg, c);
first = t < 0.5;
cl = {[0 0.447 0.741], [0.85 0.325 0.098], [0.466 0.674 0.188]};
s0_list = [1e-3 1 1e3];
figure('Units', 'inches', 'Position', [1 1 14 7]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile; ax2 = nexttile;
for j = 1 : 3
    [~, ~, Pb, ~, ~, K] = notch_filter_kalman_ar(x, f0, fs, 1, g_ecg*R, R, 1, X0, s0_list(j)*R*eye(2));
    semilogy(ax1, t(first), K(1, first), 'Color', cl{j}, 'LineWidth', 1.5, 'DisplayName', sprintf('P0 = %g r I', s0_list(j))); hold(ax1, 'on');
    semilogy(ax2, t(first), squeeze(Pb(1, 1, first))/R, 'Color', cl{j}, 'LineWidth', 1.5, 'DisplayName', sprintf('P0 = %g r I', s0_list(j))); hold(ax2, 'on');
    fprintf('P0 = %g r I: k1 at 0.5 s = %.6f, p1/r at 0.5 s = %.6f\n', s0_list(j), K(1, 500), Pb(1, 1, 500)/R);
end
yline(ax1, p_ss/(p_ss + 1), 'k--', 'DisplayName', 'steady state (DARE)');
yline(ax2, p_ss, 'k--', 'DisplayName', 'steady state (DARE)');
fprintf('DARE: k1 = %.6f, p~ = %.6f\n', p_ss/(p_ss + 1), p_ss);
ylabel(ax1, 'Kalman gain k_1'); ylabel(ax2, 'p_1/r'); xlabel(ax2, 'Time (s)');
grid(ax1, 'on'); grid(ax2, 'on');
legend(ax1, 'Location', 'eastoutside'); legend(ax2, 'Location', 'eastoutside');
linkaxes([ax1 ax2], 'x');
title(tl, sprintf('Figure 4. Gain and a priori variance from three initial covariances (\\gamma = %.0e)', g_ecg));

%% Figure 5: the interference removed
% What to look for: on 2 s, the 50 Hz oscillation of the noisy ECG (top) is gone after the Kalman
% smoother (middle), which lies on the original ECG (bottom). The output error, 4.8 % of the ECG
% norm, is mostly the ECG's own content within the 5.3 Hz wide notch.
seg = t >= 2 & t < 4;
m1 = t >= 1;
err = 100*norm(y2(m1) - data(m1))/norm(data(m1));
fprintf('Kalman smoother: error %.2f %% of the ECG norm after the first second\n', err);
figure('Units', 'inches', 'Position', [1 1 14 8]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
sigs = {x, y2, data}; lbls = {'ECG + 50 Hz', 'Kalman smoother output', 'original ECG'};
axs = gobjects(1, 3);
for j = 1 : 3
    axs(j) = nexttile;
    plot(t(seg), sigs{j}(seg), 'LineWidth', 0.9);
    ylabel({lbls{j}, '(units)'}); grid on
end
xlabel(axs(end), 'Time (s)'); linkaxes(axs, 'xy');
title(tl, 'Figure 5. ECG with a 50 Hz interference (top), after the Kalman notch (middle) and the original (bottom)');

%% The equivalent notch, final and along the run
% After convergence, with $\bar K = [k_1, k_2]^T$ and $\alpha = 1 - k_1$, the filter output is the
% notch $G(z) = \alpha(1 - 2c z^{-1} + z^{-2})/(1 + (2 c k_1 - k_2 - 2c) z^{-1} + \alpha z^{-2})$
% (derived in generic/example_notch_filter_kalman). Applying the same formula to the gain at earlier
% samples gives the notch the filter applies at that moment.
f_r = linspace(0, 100, 10001);
G_end = abs(notch_response(K_ecg(:, end), f_r, c, fs));
band = f_r(G_end.^2 < 0.5);
fprintf('Final equivalent notch: -3 dB band %.2f-%.2f Hz (width %.2f Hz)\n', min(band), max(band), max(band) - min(band));
times_ms = [3 10 30 100];
for tm = times_ms
    fprintf('gain at %d ms: k1 = %.3f, alpha = 1 - k1 = %.1f dB\n', tm, K_ecg(1, tm), 20*log10(1 - K_ecg(1, tm)));
end

%% Figure 6: the notch narrows as the filter converges
% What to look for: the notch applied 3 ms after the start (light) is very wide and attenuates the
% whole band by about 15 dB ($\alpha = 1 - k_1$ = 0.18): the filter still trusts the measurements
% more than its model. As the gain decreases, the notch narrows and
% deepens, and after about 100 ms it is the final notch (black). Its -3 dB band is printed above.
cols = [0.606 0.851 0.237; 0.147 0.673 0.509; 0.17 0.456 0.558; 0.273 0.205 0.502];
figure('Units', 'inches', 'Position', [1 1 14 6]); hold on
for j = 1 : length(times_ms)
    plot(f_r, 20*log10(abs(notch_response(K_ecg(:, times_ms(j)), f_r, c, fs)) + 1e-12), 'Color', cols(j, :), ...
        'LineWidth', 1.5, 'DisplayName', sprintf('gain at %d ms', times_ms(j)));
end
plot(f_r, 20*log10(G_end + 1e-12), 'k', 'LineWidth', 2, 'DisplayName', 'final gain');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)'); ylim([-40 2]); grid on; box on
legend('Location', 'eastoutside');
title('Figure 6. Equivalent notch of the Kalman filter at four moments of the first second and at the end');

function [K, Pbar] = run_gain(gamma, P0, n, f0, fs)
% Kalman gains and a priori covariances of notch_filter_kalman_ar (Q = gamma, R = 1, zero signal)
[~, ~, Pbar, ~, ~, K] = notch_filter_kalman_ar(zeros(1, n), f0, fs, 1, gamma, 1, 1, zeros(2, 1), P0);
end

function p = dare_root(gamma, c)
% The real non-negative root of the normalized DARE (p~ = p1/r)
r = roots([1, 4 - 4*c^2 - gamma, 4 - 4*c^2 - 5*gamma, -8*gamma, -4*gamma]);
r = real(r(abs(imag(r)) < 1e-9));
p = r(r >= 0);
end

function G = notch_response(k, f, c, fs)
% Frequency response of the equivalent notch of the gain k
alpha = 1 - k(1);
G = freqz(alpha*[1, -2*c, 1], [1, 2*c*k(1) - k(2) - 2*c, alpha], f, fs);
end
