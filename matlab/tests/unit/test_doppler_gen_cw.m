function tests = test_doppler_gen_cw
% Unit tests of doppler_gen_cw (mirroring python/tests/unit/test_doppler_gen_cw.py): the Doppler shift and the
% amplitude of a reflector at constant velocity, the phase and the attenuation along a known path, the beam angle,
% the leakage (a constant term, not attenuated), a receding reflector, vectors of any orientation, and input
% validation.
tests = functiontests(localfunctions);
end

function f = inst_freq(x, fs)
f = diff(unwrap(angle(x))) * fs / (2 * pi);
end

function test_constant_velocity(tc)
fs = 4000; f0 = 2e6; c = 1540; v = 0.1;
[x, fd] = doppler_gen_cw(v * ones(1, 8000), fs, f0, 0.5, 5);
tc.verifySize(x, [1 8000]); tc.verifySize(fd, [1 8000]); tc.verifyFalse(isreal(x));
tc.verifyEqual(fd, 2 * f0 * v / c * ones(1, 8000), 'RelTol', 1e-12);
tc.verifyEqual(inst_freq(x, fs), fd(1) * ones(1, 7999), 'RelTol', 1e-6);
% amplitude exp(-2 alpha d) and phase -4 pi f0 d / c along d(t) = 0.5 - v t
d = 0.5 - v * (0 : 7999) / fs;
tc.verifyEqual(abs(x), exp(-10 * d), 'RelTol', 1e-9);
tc.verifyEqual(x, exp(-10 * d) .* exp(-4i * pi * f0 * d / c), 'AbsTol', 1e-9);
end

function test_angle_reflectivity_and_receding(tc)
fs = 4000; f0 = 2e6;
v = -0.2 * ones(1, 2000); % away from the transducer: negative shift, growing distance
[x, fd] = doppler_gen_cw(v, fs, f0, 0.05, 2, 0.3, pi / 3, 0, 1500);
tc.verifyEqual(fd, 2 * f0 * (-0.2) * 0.5 / 1500 * ones(1, 2000), 'RelTol', 1e-9);
tc.verifyEqual(inst_freq(x, fs), fd(1) * ones(1, 1999), 'RelTol', 1e-6);
d = 0.05 + 0.1 * (0 : 1999) / fs;
tc.verifyEqual(abs(x), 0.3 * exp(-4 * d), 'RelTol', 1e-9);
% motion across the beam: no shift, a constant echo
[x90, fd90] = doppler_gen_cw(v, fs, f0, 0.05, 2, 1, pi / 2);
tc.verifyLessThan(max(abs(fd90)), 1e-9);
tc.verifyEqual(x90, x90(1) * ones(1, 2000), 'AbsTol', 1e-9);
end

function test_leakage_is_a_constant_term(tc)
fs = 4000; f0 = 2e6;
v = 0.05 * sin(2 * pi * 2 * (0 : 3999) / fs);
x0 = doppler_gen_cw(v, fs, f0, 0.1, 5);
[x1, fd] = doppler_gen_cw(v, fs, f0, 0.1, 5, 1, 0, 0.25);
tc.verifyEqual(x1 - x0, 0.25 * ones(1, 4000), 'AbsTol', 1e-12);
% the distance is the trapezoidal integral of the velocity: back to the depth after each period
tc.verifyEqual(abs(x0(2001)), abs(x0(1)), 'RelTol', 1e-9);
f = inst_freq(x0, fs); m = (fd(2 : end) + fd(1 : end - 1)) / 2;
tc.verifyEqual(f(101 : end - 100), m(101 : end - 100), 'AbsTol', 1e-6);
end

function test_orientation_and_empty(tc)
fs = 4000; f0 = 2e6;
v = linspace(0, 0.1, 50);
[a, fa] = doppler_gen_cw(v, fs, f0, 0.5, 5);
[b, fb] = doppler_gen_cw(v', fs, f0, 0.5, 5);
tc.verifyEqual(a, b); tc.verifyEqual(fa, fb); tc.verifySize(b, [1 50]);
[x, fd] = doppler_gen_cw([], fs, f0, 0.5, 5);
tc.verifyTrue(isempty(x) && isempty(fd));
end

function test_bad_input(tc)
fs = 4000; f0 = 2e6;
tc.verifyError(@() doppler_gen_cw(5 * ones(1, 10), fs, f0, 0.1, 5), 'doppler_gen_cw:aliasing');
tc.verifyError(@() doppler_gen_cw(0.5 * ones(1, 8000), fs, f0, 0.5, 5), 'doppler_gen_cw:depth');
tc.verifyError(@() doppler_gen_cw(zeros(1, 5), 0, f0, 0.5, 5), 'doppler_gen_cw:positive');
tc.verifyError(@() doppler_gen_cw(zeros(1, 5), fs, 0, 0.5, 5), 'doppler_gen_cw:positive');
tc.verifyError(@() doppler_gen_cw(zeros(1, 5), fs, f0, 0, 5), 'doppler_gen_cw:positive');
tc.verifyError(@() doppler_gen_cw(zeros(1, 5), fs, f0, 0.5, 5, 1, 0, 0, 0), 'doppler_gen_cw:positive');
end
