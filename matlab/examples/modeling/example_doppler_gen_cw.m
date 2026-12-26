% example_doppler_gen_cw - A continuous-wave Doppler ultrasound signal of a moving
%   cardiac wall, and the wall velocity recovered from its instantaneous
%   frequency.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/modeling/example_doppler_gen_cw.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% A continuous-wave Doppler ultrasound signal of a moving cardiac wall, and the wall velocity recovered from it
% A continuous-wave (CW) Doppler device, such as a fetal heart monitor, emits a tone of frequency $f_0$ and
% demodulates the echo by the same tone. A reflector moving at the velocity $v(t)$ along the beam shifts the
% frequency of the echo by
%
% $$f_d(t) = \frac{2 f_0 v(t)}{c},$$
%
% where $c$ is the speed of sound. `doppler_gen_cw` generates the demodulated (baseband) signal of one reflector
% for any velocity waveform: a complex signal whose phase follows the distance of the reflector and whose
% amplitude follows the attenuation of the tissue over the round trip, plus a constant when a part of the
% transmitted wave leaks directly into the receiver.
%
% What to look for: the velocity is recovered from the instantaneous frequency of the baseband signal; the direct
% leakage, a constant much larger than the echo, hides it until it is removed.
%
% Reference: D. H. Evans and W. N. McDicken (2000), Doppler Ultrasound: Physics, Instrumentation and Signal
% Processing, 2nd ed., Wiley.

clear
close all
clc

%% Wall velocity
% A synthetic velocity of a fetal cardiac wall: at each beat (140 beats per minute) the wall moves toward the
% transducer (a pulse of 5 cm/s) and returns more slowly (a pulse of -2.5 cm/s, twice as long), so that it is back
% at its position at the end of the beat. The device parameters are those of a fetal monitor: a 2 MHz carrier, a
% wall at 8 cm, and a tissue attenuation of 1 dB/cm at 2 MHz (100 dB/m, divided by 8.686 to give Np/m).
fs = 4000.0; % Hz, sampling frequency of the baseband signal
T = 3.0; % s
t = (0 : round(T * fs) - 1) / fs; % s
heart_rate = 140 / 60; % Hz
beat_time = mod(t, 1 / heart_rate); % s, time from the start of the beat
v_peak = 0.05; % m/s
velocity = v_peak * exp(-0.5 * ((beat_time - 0.10) / 0.015).^2) ...
    - v_peak / 2 * exp(-0.5 * ((beat_time - 0.25) / 0.030).^2); % m/s

f_carrier = 2e6; % Hz
depth = 0.08; % m
attenuation = 100 / 8.686; % Np/m
reflectivity = 0.1; % unitless
c = 1540.0; % m/s

%% Baseband signal, without and with leakage
% `x` is the echo alone; `x_leak` has a direct transmitter-to-receiver leakage of 5 % of the transmitted
% amplitude, about three times the attenuated echo.
[x, f_doppler] = doppler_gen_cw(velocity, fs, f_carrier, depth, attenuation, reflectivity, 0.0, 0.0, c);
leakage = 0.05;
x_leak = doppler_gen_cw(velocity, fs, f_carrier, depth, attenuation, reflectivity, 0.0, leakage, c);
fprintf('largest Doppler shift: %.1f Hz (2 f0 v / c = %.1f Hz)\n', max(abs(f_doppler)), 2 * f_carrier * v_peak / c);
fprintf('echo amplitude: %.4f of the transmitted amplitude; leakage: %.4f\n', mean(abs(x)), leakage);

%% Velocity from the instantaneous frequency
% The instantaneous frequency is the phase increment between successive samples, times $f_s / 2\pi$; the
% velocity follows by inverting the Doppler equation. The echo has an almost constant amplitude, so it draws a
% circle in the complex plane, and the leakage moves the center of this circle away from the origin. The center
% $z_0$ is estimated by the least-squares fit of a circle, $|z|^2 = 2\,\mathrm{Re}(\bar{z}_0 z) + k$, which is
% linear in the real and imaginary parts of $z_0$ and in $k$, and is subtracted from the signal.
velocity_from_baseband = @(z) angle(z(2 : end) .* conj(z(1 : end - 1))) * fs / (2 * pi) * c / (2 * f_carrier); % m/s

v_est = velocity_from_baseband(x);
v_est_leak = velocity_from_baseband(x_leak);
H = [2 * real(x_leak(:)), 2 * imag(x_leak(:)), ones(numel(x_leak), 1)];
center = H \ abs(x_leak(:)).^2;
z0 = center(1) + 1j * center(2);
fprintf('estimated leakage: %.4f %+.4fj (true: %.4f)\n', real(z0), imag(z0), leakage);
x_clean = x_leak - z0;
v_est_clean = velocity_from_baseband(x_clean);
v_mid = (velocity(2 : end) + velocity(1 : end - 1)) / 2; % the phase increment follows the mean velocity of the two samples
names = {'no leakage', 'leakage', 'leakage removed'};
v_all = {v_est, v_est_leak, v_est_clean};
for k = 1 : 3
    fprintf('%s: RMS velocity error %.3f mm/s\n', names{k}, 1e3 * sqrt(mean((v_all{k} - v_mid).^2)));
end

%% The wall velocity and its Doppler shift
% One second of the wall velocity (cm/s, left axis) and the Doppler shift it gives at 2 MHz (Hz, right axis):
% the two are proportional. What to look for: a wall velocity of 5 cm/s gives a shift of 130 Hz only, an
% audible frequency, which is why these devices have an audio output.
win = t < 1.0;
figure('Position', [100, 100, 1000, 350]);
yyaxis left
plot(t(win), 100 * velocity(win), 'b-');
ylabel('velocity (cm/s)');
limits = ylim;
yyaxis right
ylim(limits / 100 * 2 * f_carrier / c);
ylabel('Doppler shift (Hz)');
xlabel('time (s)');
grid on
legend('wall velocity', 'Location', 'northeast');
title('Wall velocity and Doppler shift (toward the transducer: positive)');

%% The baseband signal
% The in-phase (real) part of the baseband signal over the same second, without leakage (amplitude relative
% to the transmitted wave, unitless). What to look for: the signal oscillates only while the wall moves, faster
% when the wall is faster, and holds its value while the wall rests; the forward and backward motions of each
% beat give two bursts.
figure('Position', [100, 100, 1000, 350]);
plot(t(win), real(x(win)), 'b');
xlabel('time (s)');
ylabel('amplitude (relative, unitless)');
grid on
legend('in-phase component, real(x)', 'Location', 'northeast');
title('CW Doppler baseband signal of the moving wall');

%% Recovered velocity
% The velocity recovered from the instantaneous frequency (cm/s) over one beat, against the true velocity:
% without leakage, with leakage, and after removing the leakage. What to look for: without leakage the velocity
% is recovered exactly; with the leakage the phase of the signal no longer turns around the origin (the constant
% dominates) and the velocity is lost; subtracting the fitted center restores it.
t_mid = t(2 : end);
win = t_mid < 0.45;
titles = {'no leakage', 'leakage of 5 % of the transmitted amplitude', 'leakage removed (circle fit)'};
figure('Position', [100, 100, 1000, 700]);
tl = tiledlayout(3, 1);
ax = gobjects(1, 3);
for k = 1 : 3
    ax(k) = nexttile;
    plot(t_mid(win), 100 * v_mid(win), 'Color', [0.6, 0.6, 0.6], 'LineWidth', 3); hold on
    plot(t_mid(win), 100 * v_all{k}(win), 'r');
    ylabel('velocity (cm/s)');
    title(titles{k});
    grid on
    if k == 1, legend('true velocity', 'from the instantaneous frequency', 'Location', 'northeast'); end
end
xlabel('time (s)');
linkaxes(ax, 'xy');
title(tl, 'Wall velocity recovered from the Doppler signal');
