function [x, f_doppler] = doppler_gen_cw(velocity, fs, f_carrier, depth, attenuation, reflectivity, theta, leakage, c)
% doppler_gen_cw - Baseband signal of a continuous-wave (CW) Doppler ultrasound device observing a moving reflector.
%
%   The transmitter emits cos(2 pi f0 t). A reflector at the distance
%   d(t) = depth - r(t), where r(t) is the integral of velocity cos(theta),
%   returns the wave after the round trip 2 d(t) / c. After quadrature
%   demodulation by the carrier, the received signal is
%
%       x(t) = leakage + reflectivity exp(-2 attenuation d(t)) exp(-1j 4 pi f0 d(t) / c),
%
%   whose instantaneous frequency is the Doppler shift
%   f_doppler(t) = 2 f0 v(t) cos(theta) / c. Working in the baseband avoids
%   sampling the carrier (MHz); any velocity waveform can be given, for
%   example that of a cardiac wall or valve in fetal heart monitoring. The
%   direct transmitter-to-receiver coupling (leakage) does not travel
%   through the tissue: it is neither attenuated nor phase-shifted, and
%   appears as a constant (DC) term.
%
% Syntax:
%   [x, f_doppler] = doppler_gen_cw(velocity, fs, f_carrier, depth, attenuation)
%   [x, f_doppler] = doppler_gen_cw(velocity, fs, f_carrier, depth, attenuation, reflectivity, theta, leakage, c)
%
% Inputs:
%   velocity: Velocity of the reflector (m/s): a vector in any orientation,
%       positive toward the transducer for theta = 0.
%   fs: Sampling frequency of velocity and of the output (Hz), more than
%       twice the largest Doppler shift.
%   f_carrier: Ultrasound carrier frequency f0 (Hz).
%   depth: Distance of the reflector from the transducer at the first
%       sample (m).
%   attenuation: Amplitude attenuation coefficient of the tissue at f0, one
%       way (Np/m): the value in dB/m divided by 8.686.
%   reflectivity (optional): Amplitude reflection coefficient of the
%       reflector (unitless, 0 to 1). Default 1.
%   theta (optional): Angle between the motion of the reflector and the
%       beam (rad). Default 0.
%   leakage (optional): Direct transmitter-to-receiver coupling, as an
%       amplitude relative to the transmitted wave (unitless). Default 0.
%   c (optional): Speed of sound (m/s). Default 1540, the conventional
%       soft-tissue average.
%
% Outputs:
%   x: Complex baseband signal (1 x N row vector, N the length of velocity;
%       amplitude relative to the transmitted wave, unitless): in-phase
%       (real) and quadrature (imaginary) components. The audio output of a
%       non-directional device is its real part.
%   f_doppler: Doppler shift at each sample (1 x N row vector; Hz), positive
%       for a motion toward the transducer.
%
% Notes:
%   - The model is that of a single specular reflector in a homogeneous
%     medium, for velocities far below c (the shift is the first-order
%     approximation 2 f0 v / c). The distance is the trapezoidal integral of
%     the velocity along the beam; geometric spreading is not modeled
%     (include it in reflectivity if needed).
%   - Errors: 'doppler_gen_cw:aliasing' (the largest Doppler shift is not
%     below fs / 2), 'doppler_gen_cw:depth' (the reflector reaches the
%     transducer, d(t) <= 0), 'doppler_gen_cw:positive' (fs, f_carrier,
%     depth or c is not positive).
%   - The Python doppler_gen_cw gives the same results.
%
% Example:
%   % A reflector moving at 0.1 m/s toward a 2 MHz transducer gives a
%   % shift of 2 x 2e6 x 0.1 / 1540 = 259.74 Hz
%   [x, f_doppler] = doppler_gen_cw(0.1 * ones(1, 8000), 4000, 2e6, 0.5, 5);
%   f_doppler(1)
%
% References:
%   D. H. Evans and W. N. McDicken, Doppler Ultrasound: Physics,
%   Instrumentation and Signal Processing, 2nd ed. Chichester: Wiley, 2000.
%
% Revision History:
%   2026 (v5.1.0): First version.
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 6 || isempty(reflectivity), reflectivity = 1; end
if nargin < 7 || isempty(theta), theta = 0; end
if nargin < 8 || isempty(leakage), leakage = 0; end
if nargin < 9 || isempty(c), c = 1540; end
if ~(fs > 0 && f_carrier > 0 && depth > 0 && c > 0)
    error('doppler_gen_cw:positive', 'fs, f_carrier, depth and c must be positive.');
end

% Only the velocity along the beam changes the path length
v = double(velocity(:)') * cos(theta);

% The factor 2 is for the round trip
f_doppler = 2 * f_carrier * v / c;

% The baseband signal is sampled at fs: a larger shift would alias
if ~isempty(v) && max(abs(f_doppler)) >= fs / 2
    error('doppler_gen_cw:aliasing', 'The Doppler shift exceeds fs/2: increase fs.');
end

% Distance of the reflector (m), decreasing for a motion toward the transducer
travel = [0, cumsum((v(2 : end) + v(1 : end - 1)) / 2)] / fs; % trapezoidal rule
d = depth - travel(1 : numel(v));
if ~isempty(v) && min(d) <= 0
    error('doppler_gen_cw:depth', 'The reflector reaches the transducer: increase depth.');
end

% Attenuation and phase delay accumulate over the round trip 2 d; the leakage is a direct path
x = leakage + reflectivity * exp(-2 * attenuation * d) .* exp(-4i * pi * f_carrier * d / c);
if isempty(v)
    x = complex(zeros(1, 0));
    f_doppler = zeros(1, 0);
end
end
