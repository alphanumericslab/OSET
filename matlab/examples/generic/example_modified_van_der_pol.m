% example_modified_van_der_pol - Limit cycles of a modified van der Pol
%   oscillator (the damping changes sign at |y| = a, b, c).
%
% Revision History:
%   2019: First release (testModifiedVanDerPol; the equation was in
%       ModifiedVanDerPol.m, now under-development/ecg-modeling)
%   2026: Renamed (snake_case). The equation is a local function, and the
%       ODE is solved by a fixed-step fourth-order Runge-Kutta scheme (dt =
%       0.01) instead of ode45, so that MATLAB and Python give the same
%       trajectory (the legacy call ode45('ModifiedVanDerPol', ...) also
%       failed: the equation file took one argument instead of (t, y)).
%       Python twin: python/examples/generic/example_modified_van_der_pol.py
%   2026: The damping function and the energy balance that locate the limit
%       cycles; four initial conditions in the phase plane; the amplitude
%       envelopes; the first and last 30 time units; van der Pol 1928.
%   2026: Renamed from test_modified_van_der_pol (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2019
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Limit cycles of a modified van der Pol oscillator (the damping changes sign at |y| = a, b, c)
% The van der Pol oscillator $\ddot{y} + \alpha (y^2 - 1)\dot{y} + \omega_0^2 y = 0$ has a stable limit
% cycle: its damping is negative for small amplitudes (the oscillation grows) and positive for large
% ones (it decays). In this modified version, the damping
% $d(y) = \alpha (|y| - a)(|y| - b)(|y| - c)$ changes sign at three amplitudes ($a = 0.1$, $b = 0.5$,
% $c = 0.9$, $\alpha = 0.75$, $\omega_0 = 1$ rad per time unit; the equation is dimensionless), which
% creates several limit cycles: two stable ones and an unstable one between them. Van der Pol and
% van der Mark proposed such relaxation oscillators as electrical models of the heartbeat: B. van der
% Pol and J. van der Mark, "The heartbeat considered as a relaxation oscillation, and an electrical
% model of the heart," Philosophical Magazine 6(38):763-775, 1928,
% doi:10.1080/14786441108564652.
%
% The equation is integrated by a fixed-step fourth-order Runge-Kutta scheme ($dt = 0.01$, 800 time
% units) from four initial conditions $y(0) = 0.02, 0.6, 0.95, 2$ with $\dot{y}(0) = 0$.
%
% What to look for: where the damping changes sign; the amplitudes at which the energy injected over
% one cycle balances the energy dissipated (the limit cycles); the four trajectories in the phase
% plane, which end on the small cycle (amplitude about 0.29) or on the large one (about 0.97), or stay
% on the unstable cycle (about 0.95) from which they start; and the slow convergence of the amplitude
% (hundreds of time units: the damping is weak). Try other initial conditions `y0_list` and other
% values of alpha (the cycle amplitudes barely change, the convergence time does).

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157];

w0 = 1; alpha = .75; a = .1; b = .5; c = .9; % rad per time unit, then dimensionless
prm = [w0, alpha, a, b, c];

%% Where the damping changes sign, and where the cycles are
% Left: the damping $d(y)$. Where it is negative (|y| < a and b < |y| < c) the oscillator gains energy,
% where it is positive it loses energy. Right: for a near-sinusoidal oscillation
% $y = A\cos\theta$ (valid since the damping is weak), the energy balance over one cycle is
% proportional to the mean of $d(A\cos\theta)\sin^2\theta$ over $\theta$; it is zero at the limit cycle
% amplitudes. A cycle is stable when the balance goes from negative (growth) to positive (decay) as A
% increases.
%
% What to look for: three zero crossings of the balance, near A = 0.29 (stable), 0.95 (unstable) and
% 0.97 (stable): the two outer cycles are very close to each other (inset: the balance dips just below
% zero between them).
yy = linspace(-1.2, 1.2, 1201);
damp = alpha*(abs(yy) - a).*(abs(yy) - b).*(abs(yy) - c);
theta = linspace(0, 2*pi, 2001); theta = theta(1:end-1);
amp = linspace(0.005, 1.2, 2391);
balance = zeros(size(amp));
for i = 1:length(amp)
    ya = abs(amp(i)*cos(theta));
    balance(i) = mean(alpha*(ya - a).*(ya - b).*(ya - c).*sin(theta).^2);
end
ix = find(diff(sign(balance)) ~= 0);
amp_cycles = amp(ix) - balance(ix).*(amp(ix + 1) - amp(ix))./(balance(ix + 1) - balance(ix)); % linear interpolation
stable = balance(ix + 1) > 0;
lbl_st = {'unstable', 'stable'};
fprintf('limit cycle amplitudes: %s\n', strjoin(arrayfun(@(k) sprintf('%.3f (%s)', amp_cycles(k), lbl_st{stable(k) + 1}), 1:length(ix), 'UniformOutput', false), ', '));
figure('Units', 'inches', 'Position', [1 1 14 4.8]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; hold on;
neg = damp; neg(damp > 0) = 0; pos = damp; pos(damp < 0) = 0;
area(yy, neg, 'FaceColor', line_colors(4, :), 'FaceAlpha', 0.3, 'EdgeColor', 'none');
area(yy, pos, 'FaceColor', line_colors(1, :), 'FaceAlpha', 0.3, 'EdgeColor', 'none');
plot(yy, damp, 'k');
for v = [a b c]
    xline(v, ':', 'Color', [0.5 0.5 0.5]); xline(-v, ':', 'Color', [0.5 0.5 0.5]);
end
xlabel('y'); ylabel('damping d(y)'); grid on; box on;
title('The damping changes sign at |y| = a, b, c (dotted)');
legend('d < 0: energy gained', 'd > 0: energy lost', 'Location', 'north', 'FontSize', 8);
ax2 = nexttile; hold on;
plot(amp, balance, 'k', 'HandleVisibility', 'off');
yline(0, 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
h_s = plot(amp_cycles(stable), 0*amp_cycles(stable), 'o', 'MarkerSize', 9, 'Color', line_colors(3, :), 'MarkerFaceColor', line_colors(3, :), 'LineWidth', 2);
h_u = plot(amp_cycles(~stable), 0*amp_cycles(~stable), 'o', 'MarkerSize', 9, 'Color', line_colors(3, :), 'MarkerFaceColor', 'w', 'LineWidth', 2);
xlabel('amplitude A'); ylabel('mean of d(A cos\theta) sin^2\theta'); grid on; box on;
title('Energy balance over one cycle: zero at the limit cycles');
legend([h_s, h_u], 'stable cycle', 'unstable cycle', 'Location', 'northwest', 'FontSize', 8);
drawnow;
p2 = ax2.Position; % zoom on the two outer cycles
axin = axes('Position', [p2(1) + 0.42*p2(3), p2(2) + 0.08*p2(4), 0.36*p2(3), 0.42*p2(4)]);
zoom_ = amp >= 0.93 & amp <= 0.99;
plot(axin, amp(zoom_), balance(zoom_), 'k'); hold(axin, 'on');
yline(axin, 0, 'Color', [0.5 0.5 0.5]);
plot(axin, amp_cycles(2:end), [0 0], 'o', 'MarkerSize', 7, 'Color', line_colors(3, :), 'LineWidth', 2);
plot(axin, amp_cycles(stable & (1:length(ix)) > 1), 0, 'o', 'MarkerSize', 7, 'Color', line_colors(3, :), 'MarkerFaceColor', line_colors(3, :));
title(axin, 'zoom: 0.93 < A < 0.99', 'FontSize', 8); grid(axin, 'on'); axin.FontSize = 7;

%% Runge-Kutta integration from four initial conditions
dt = 0.01;
t = 0 : dt : 800;
y = vdp_rk4([2 0], dt, length(t) - 1, prm); % the trajectory from y(0) = 2
y0_list = [0.02, 0.6, 0.95];              % the other initial amplitudes
trajectories = cell(1, 4);
for k = 1:3
    trajectories{k} = vdp_rk4([y0_list(k) 0], dt, length(t) - 1, prm);
end
trajectories{4} = y;
labels = arrayfun(@(v) sprintf('y(0) = %g', v), [y0_list, 2], 'UniformOutput', false);

%% The phase plane
% What to look for: each trajectory (thin) and its last 2 cycles (thick), with the circles |y| = a, b, c
% (dotted). y(0) = 0.02 spirals out and y(0) = 0.6 spirals in to the same small cycle (their last cycles
% overlap); y(0) = 2 spirals in to
% the large cycle; y(0) = 0.95 starts on the unstable cycle and stays near it over the 800 time units.
figure('Units', 'inches', 'Position', [1 1 7 7]); hold on;
phi = linspace(0, 2*pi, 400);
for v = [a b c]
    plot(v*cos(phi), v*w0*sin(phi), ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
end
n_last = round(2*2*pi/w0/dt);              % samples of the last 2 cycles
for k = 1:4
    yk = trajectories{k};
    plot(yk(:, 1), yk(:, 2), 'Color', [line_colors(k, :), 0.5], 'LineWidth', 0.3, 'HandleVisibility', 'off');
    plot(yk(end-n_last+1:end, 1), yk(end-n_last+1:end, 2), 'Color', line_colors(k, :), 'LineWidth', 2.5);
    plot(yk(1, 1), yk(1, 2), 'o', 'Color', line_colors(k, :), 'MarkerFaceColor', line_colors(k, :), 'HandleVisibility', 'off');
end
axis equal; grid on; box on;
xlabel('y'); ylabel('dy/dt');
title('Two stable cycles; y(0) = 0.95 stays on the unstable one');
legend(labels, 'Location', 'northeast', 'FontSize', 8);

%% The amplitude over time
% The amplitude envelope is the maximum of |y| over each period ($2\pi/\omega_0$, 628 samples).
%
% What to look for: the envelopes converge to the stable amplitudes (dashed) and the one that starts on
% the unstable amplitude (dotted) stays there; the convergence takes hundreds of time units.
n_per = round(2*pi/w0/dt);
n_env = floor(length(t)/n_per);
t_env = ((0:n_env-1) + 0.5)*n_per*dt;
figure('Units', 'inches', 'Position', [1 1 14 4.6]); hold on;
for k = 1:4
    env = max(reshape(abs(trajectories{k}(1:n_env*n_per, 1)), n_per, n_env), [], 1);
    plot(t_env, env, 'Color', line_colors(k, :), 'LineWidth', 1.8);
end
for k = 1:length(ix)
    if stable(k), ls = '--'; else, ls = ':'; end
    yline(amp_cycles(k), ls, 'Color', 'k', 'HandleVisibility', 'off');
end
ylim([0 1.3]); grid on; box on;
xlabel('time (dimensionless)'); ylabel('max |y| per period');
title('The amplitude converges slowly to a stable cycle (dashed), or stays on the unstable one (dotted)');
legend(labels, 'Location', 'northeastoutside');

%% The first and last 30 time units from y(0) = 2
% What to look for: the oscillation is nearly sinusoidal (period $2\pi$); its amplitude drops from 2 to
% about 1.2 within the first 30 time units, then creeps towards 0.97.
figure('Units', 'inches', 'Position', [1 1 14 4.2]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
ranges = [0 30; t(end) - 30, t(end)];
ttl = {'First 30 time units', 'Last 30 time units: amplitude about 0.99, still decreasing'};
for k = 1:2
    nexttile;
    w = t >= ranges(k, 1) & t <= ranges(k, 2);
    plot(t(w), y(w, 1), 'Color', line_colors(4, :));
    xlim(ranges(k, :)); ylim([-2.1 2.1]); grid on;
    xlabel('time (dimensionless)'); ylabel('y');
    title(ttl{k});
end

function xout = modified_van_der_pol(x, prm)
% dx/dt of the modified van der Pol equation; prm = [w0, alpha, a, b, c]
w0 = prm(1); alpha = prm(2); a = prm(3); b = prm(4); c = prm(5);
xout = [0 1 ; -w0^2 -alpha*(abs(x(1)) - a)*(abs(x(1)) - b)*(abs(x(1)) - c)]*x(:);
end

function y = vdp_rk4(y0, dt, n, prm)
% n fixed-step fourth-order Runge-Kutta steps of the modified van der Pol equation from y0
y = zeros(n + 1, 2);
y(1, :) = y0;
for k = 1 : n
    yk = y(k, :)';
    k1 = modified_van_der_pol(yk, prm);
    k2 = modified_van_der_pol(yk + dt/2*k1, prm);
    k3 = modified_van_der_pol(yk + dt/2*k2, prm);
    k4 = modified_van_der_pol(yk + dt*k3, prm);
    y(k + 1, :) = (yk + dt/6*(k1 + 2*k2 + 2*k3 + k4))';
end
end
