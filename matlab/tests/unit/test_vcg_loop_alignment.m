function tests = test_vcg_loop_alignment
% Unit tests of vcg_loop_alignment (Sornmo 1998 loop alignment), mirrored in
% python/tests/unit/test_vcg_loop_alignment.py
tests = functiontests(localfunctions);
end

function [seg, delta] = sizes()
seg = 100; delta = 10; % segment length and largest shift (samples)
end

function ref = reference_loop()
% A non-planar loop of seg + 2 delta samples (3 leads)
[seg, delta] = sizes();
t = linspace(0, 1, seg + 2*delta);
ref = [sin(2*pi*t); 0.5*sin(4*pi*t); t .* cos(2*pi*t)];
end

function R = rot(axis, a)
% Right-handed rotation by a (rad) about axis 'x', 'y' or 'z'
c = cos(a); s = sin(a);
switch axis
    case 'x', R = [1 0 0; 0 c -s; 0 s c];
    case 'y', R = [c 0 s; 0 1 0; -s 0 c];
    case 'z', R = [c -s 0; s c 0; 0 0 1];
end
end

function [x, ref] = make_record(q, scale, tau)
% A record holding scale*q*(reference loop) placed so that the segment at
% sample 201 (1-based; 200 0-based in Python) is the reference shifted by tau samples
[seg, delta] = sizes();
ref = reference_loop();
x = zeros(3, 400);
start = 201 - floor(seg/2) - delta - tau;
x(:, start : start + size(ref, 2) - 1) = scale * q * ref;
end

function test_recovers_shift_scale_and_rotation(tc)
[seg, delta] = sizes();
q = rot('x', 0.1) * rot('y', -0.2) * rot('z', 0.3);
for tau = [-4 0 7]
    [x, ref] = make_record(q, 1.3, tau);
    [aligned, t, a, qh, res, theta, euler] = vcg_loop_alignment(x, 201, seg, delta, ref, true);
    tc.verifyEqual(t, tau);
    tc.verifyEqual(a, 1.3, 'RelTol', 1e-12);
    tc.verifyEqual(qh, q, 'AbsTol', 1e-12);
    tc.verifyEqual(euler, [0.1; -0.2; 0.3], 'AbsTol', 1e-12);
    tc.verifyEqual(theta, acos((trace(q) - 1) / 2), 'AbsTol', 1e-12);
    tc.verifyLessThan(res, 1e-12);
    tc.verifyEqual(aligned, ref(:, delta + 1 : delta + seg), 'AbsTol', 1e-12);
end
end

function test_reflection_unconstrained_and_proper(tc)
[seg, delta] = sizes();
q = rot('z', 0.4) * diag([1 1 -1]); % an improper orthonormal matrix
[x, ref] = make_record(q, 0.8, 2);
[~, ~, ~, qh, res, theta, euler] = vcg_loop_alignment(x, 201, seg, delta, ref);
tc.verifyEqual(qh, q, 'AbsTol', 1e-12); % Sornmo (1998): Q may include the reflection
tc.verifyLessThan(det(qh), 0);
tc.verifyTrue(isnan(theta) && all(isnan(euler)));
[~, ~, ~, qp, resp, thetap] = vcg_loop_alignment(x, 201, seg, delta, ref, true);
tc.verifyEqual(det(qp), 1, 'AbsTol', 1e-12);
tc.verifyGreaterThan(resp, res);
tc.verifyTrue(isfinite(thetap));
end

function test_default_reference_window_outside_and_orientation(tc)
[seg, delta] = sizes();
x = make_record(rot('y', 0.2), 1.0, 0);
[aligned, t, a, qh, res, theta, euler] = vcg_loop_alignment(x, [201; 6], seg, delta); % a column; the second window leaves the record
tc.verifySize(aligned, [3 seg 2]); tc.verifySize(qh, [3 3 2]); tc.verifySize(euler, [3 2]);
for v = {t, a, res, theta}
    tc.verifySize(v{1}, [1 2]); tc.verifyTrue(isnan(v{1}(2)));
end
% one valid window: the default reference is that window, so the fit is exact
tc.verifyEqual(t(1), 0); tc.verifyEqual(a(1), 1, 'AbsTol', 1e-12); tc.verifyLessThan(res(1), 1e-12);
tc.verifyEqual(qh(:, :, 1), eye(3), 'AbsTol', 1e-12);
end

function test_window_with_nan_is_skipped(tc)
% A window holding a NaN sample gives NaN outputs and stays out of the default reference (the SVD failed on it)
[seg, delta] = sizes();
x = make_record(rot('z', 0.1), 1.0, 0);
x(2, 331) = NaN;
[aligned, t, a, qh, res, theta, euler] = vcg_loop_alignment(x, [201, 331], seg, delta);
for v = {t, a, res, theta}
    tc.verifyTrue(isnan(v{1}(2)) && isfinite(v{1}(1)));
end
tc.verifyTrue(all(isnan(aligned(:, :, 2)), 'all') && all(isnan(qh(:, :, 2)), 'all') && all(isnan(euler(:, 2))));
tc.verifyEqual(t(1), 0); tc.verifyEqual(a(1), 1, 'AbsTol', 1e-12); tc.verifyLessThan(res(1), 1e-12);
tc.verifyError(@() vcg_loop_alignment(x, 331, seg, delta), 'vcg_loop_alignment:input');
end

function test_two_leads_have_no_angles(tc)
[seg, delta] = sizes();
[x, ref] = make_record(eye(3), 1.0, 0);
[~, ~, ~, qh, ~, theta, euler] = vcg_loop_alignment(x(1:2, :), 201, seg, delta, ref(1:2, :), true);
tc.verifySize(qh, [2 2]);
tc.verifyTrue(isnan(theta) && all(isnan(euler)));
end

function test_errors(tc)
[seg, delta] = sizes();
[x, ref] = make_record(eye(3), 1.0, 0);
id = 'vcg_loop_alignment:input';
tc.verifyError(@() vcg_loop_alignment(x(1, :), 201, seg, delta), id); % a single lead
tc.verifyError(@() vcg_loop_alignment(x, 200.5, seg, delta), id);
tc.verifyError(@() vcg_loop_alignment(x, 201, 0, delta), id);
tc.verifyError(@() vcg_loop_alignment(x, 201, seg, -1), id);
tc.verifyError(@() vcg_loop_alignment(x, 201, seg, delta, ref(:, 1:end-1)), id);
tc.verifyError(@() vcg_loop_alignment(x, 6, seg, delta), id); % no window inside the record
end
