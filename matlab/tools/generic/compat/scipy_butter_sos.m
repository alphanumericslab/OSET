function [sos, z, p, k] = scipy_butter_sos(N, Wn, btype, fs)
% scipy_butter_sos - Digital Butterworth filter in second-order sections, as scipy.signal.butter(..., output='sos').
%
%   Designs a digital Butterworth filter the way scipy.signal.butter does
%   (analog prototype buttap, frequency prewarping, lp2lp/lp2hp/lp2bp/lp2bs
%   transformation and bilinear transform, all in zero-pole-gain form) and
%   converts it to second-order sections with scipy.signal.zpk2sos's default
%   'nearest' pairing: the poles closest to the unit circle go to the last
%   section, each pole pair takes the nearest zeros, and the gain goes to the
%   first section. MATLAB's butter and zp2sos order and scale the sections
%   differently; the filters are the same, but cascaded rounding (and the
%   initial conditions of sosfiltfilt) then differ from scipy at the 1e-10
%   level. With this helper the sections come in scipy's order and the
%   coefficients match scipy's to rounding: numpy's complex arithmetic
%   (fused multiply-adds) is reproduced, but tan and sqrt of MATLAB and of
%   the platform's C library may differ in the last bit, so a coefficient
%   can differ by a few ulps (relative error below 1e-15).
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls scipy directly).
%
% Syntax:
%   sos = scipy_butter_sos(N, Wn)
%   sos = scipy_butter_sos(N, Wn, btype)
%   sos = scipy_butter_sos(N, Wn, btype, fs)
%   [sos, z, p, k] = scipy_butter_sos(...)
%
% Inputs:
%   N: Filter order, a non-negative integer (a band filter has order 2N).
%   Wn: Critical frequency (lowpass, highpass) or [low high] band edges
%       (bandpass, bandstop): normalized to the Nyquist frequency (0 < Wn < 1)
%       when fs is empty, else in Hz (0 < Wn < fs/2).
%   btype (optional): 'lowpass' (default), 'highpass', 'bandpass' or
%       'bandstop'; scipy's aliases ('low', 'high', 'band', 'stop', 'lp',
%       'hp', 'bp', 'bs', ...) are accepted.
%   fs (optional): Sampling frequency (Hz, any positive float). Default []
%       (Wn normalized).
%
% Outputs:
%   sos: Second-order sections, n_sections x 6 ([b0 b1 b2 1 a1 a2] per
%       row), in scipy's order.
%   z, p, k: Zeros (column), poles (column) and gain of the digital filter,
%       as scipy.signal.butter(..., output='zpk').
%
% Example:
%   % 4th-order 0.5-40 Hz ECG band-pass at 500 Hz (8 poles, 4 sections)
%   sos = scipy_butter_sos(4, [0.5 40], 'bandpass', 500);
%   y = scipy_sosfiltfilt(sos, randn(1, 5000));
%
% References:
%   scipy.signal.butter: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.butter.html
%   scipy.signal.zpk2sos: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.zpk2sos.html
%   Butterworth S. On the theory of filter amplifiers. Wireless Engineer.
%   1930;7:536-541.
%
% Revision History:
%   2026: Shared numpy/scipy compatibility helper for the MATLAB ports
%       (ecg-diagnosis project).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(btype)
    btype = 'lowpass';
end
if nargin < 4
    fs = [];
end
if ~isscalar(N) || ~isnumeric(N) || ~isreal(N) || N < 0 || N ~= fix(N)
    error('scipy_butter_sos:order', 'Filter order must be a nonnegative integer');
end
if ~isnumeric(Wn) || ~isreal(Wn) || isempty(Wn) || numel(Wn) > 2
    error('scipy_butter_sos:Wn', 'Wn must be a real scalar or a 2-element vector');
end
Wn = double(Wn(:).');
switch lower(char(btype))
    case {'band', 'bandpass', 'pass', 'bp'}
        btype = 'bandpass';
    case {'bs', 'bandstop', 'bands', 'stop'}
        btype = 'bandstop';
    case {'l', 'low', 'lowpass', 'lp'}
        btype = 'lowpass';
    case {'h', 'high', 'highpass', 'hp'}
        btype = 'highpass';
    otherwise
        error('scipy_butter_sos:btype', '''%s'' is an invalid bandtype for filter.', char(btype));
end
if ~isempty(fs)
    if ~isscalar(fs) || ~isnumeric(fs) || ~isreal(fs) || ~(fs > 0) || ~isfinite(fs)
        error('scipy_butter_sos:fs', 'Sampling frequency fs must be a single positive number');
    end
    Wn = Wn / (double(fs) / 2);
end
if any(Wn <= 0) || any(Wn >= 1)
    if ~isempty(fs)
        error('scipy_butter_sos:Wn', 'Digital filter critical frequencies must be 0 < Wn < fs/2 (fs=%g -> fs/2=%g)', fs, fs / 2);
    end
    error('scipy_butter_sos:Wn', 'Digital filter critical frequencies must be 0 < Wn < 1');
end
if numel(Wn) > 1 && ~(Wn(1) < Wn(2))
    error('scipy_butter_sos:Wn', 'Wn[0] must be less than Wn[1]');
end
N = double(N);

% Analog prototype (scipy buttap): N poles evenly spaced on the left half
% of the unit circle, no zeros, unit gain.
z = complex(zeros(0, 1));
m = (-N + 1 : 2 : N - 1).';
p = -exp(complex(0, pi * m) * (1 / (2 * N)));   % numpy: 1j*pi*m / (2N) is (pi*m) * (1 / (2N))
k = 1;

% Prewarp the edges (scipy iirfilter, fs = 2) so that the bilinear
% transform maps them to the requested digital frequencies, then move the
% prototype to the band (lp2lp, lp2hp, lp2bp or lp2bs).
fs2 = 2.0;
warped = 2 * fs2 * tan(pi * Wn / fs2);
switch btype
    case {'lowpass', 'highpass'}
        if numel(Wn) ~= 1
            error('scipy_butter_sos:Wn', 'Must specify a single critical frequency Wn for lowpass or highpass filter');
        end
        wo = warped;
        degree = numel(p) - numel(z);
        if strcmp(btype, 'lowpass')            % lp2lp_zpk
            z = wo * z;
            p = wo * p;
            k = k * wo ^ degree;
        else                                   % lp2hp_zpk
            k = k * real(cdiv(cprod(-z), cprod(-p)));
            z = [cdiv(complex(wo), z); complex(zeros(degree, 1))];
            p = cdiv(complex(wo), p);
        end
    otherwise
        if numel(Wn) ~= 2
            error('scipy_butter_sos:Wn', 'Wn must specify start and stop frequencies for bandpass or bandstop filter');
        end
        bw = warped(2) - warped(1);
        wo = sqrt(warped(1) * warped(2));
        degree = numel(p) - numel(z);
        if strcmp(btype, 'bandpass')           % lp2bp_zpk
            zl = z * bw / 2;
            pl = p * bw / 2;
            z = [zl + sqrt(csq(zl) - wo ^ 2); zl - sqrt(csq(zl) - wo ^ 2); complex(zeros(degree, 1))];
            p = [pl + sqrt(csq(pl) - wo ^ 2); pl - sqrt(csq(pl) - wo ^ 2)];
            k = k * bw ^ degree;
        else                                   % lp2bs_zpk
            k = k * real(cdiv(cprod(-z), cprod(-p)));
            zh = cdiv(complex(bw / 2), z);
            ph = cdiv(complex(bw / 2), p);
            z = [zh + sqrt(csq(zh) - wo ^ 2); zh - sqrt(csq(zh) - wo ^ 2); ...
                repmat(complex(0, wo), degree, 1); repmat(complex(0, -wo), degree, 1)];
            p = [ph + sqrt(csq(ph) - wo ^ 2); ph - sqrt(csq(ph) - wo ^ 2)];
        end
end

% Bilinear transform (scipy bilinear_zpk, fs = 2): s -> 2 fs (z - 1) / (z + 1);
% the zeros at infinity go to z = -1 (Nyquist).
degree = numel(p) - numel(z);
f2 = 2.0 * fs2;
k = k * real(cdiv(cprod(f2 - z), cprod(f2 - p)));
z = [cdiv(f2 + z, f2 - z); complex(-ones(degree, 1))];
p = cdiv(f2 + p, f2 - p);

sos = zpk2sos_nearest(z, p, k);
end

function sos = zpk2sos_nearest(z, p, k)
% zpk2sos_nearest - scipy.signal.zpk2sos with pairing='nearest' (digital
% filters). The roots are padded to an even, equal number and split into
% conjugate pairs and real roots; the sections are filled from the last to
% the first, each with the remaining pole closest to the unit circle (and
% its conjugate or the next real pole) and the zeros nearest to it, so the
% most resonant section comes last. The gain k goes to the first section.
if isempty(z) && isempty(p)
    sos = [k, 0, 0, 1, 0, 0];
    return
end
p = [p; complex(zeros(max(numel(z) - numel(p), 0), 1))];
z = [z; complex(zeros(max(numel(p) - numel(z), 0), 1))];
n_sections = floor((max(numel(p), numel(z)) + 1) / 2);
if mod(numel(p), 2) == 1
    p = [p; 0];
    z = [z; 0];
end
[zc, zr] = cplxreal(z);
z = [zc; complex(zr)];
[pc, pr] = cplxreal(p);
p = [pc; complex(pr)];
isr = @(v) imag(v) == 0;
sos = zeros(n_sections, 6);
for si = n_sections : -1 : 1
    i1 = idx_worst(p);
    p1 = p(i1);
    p(i1) = [];
    if isr(p1) && sum(isr(p)) == 0
        i = nearest_idx(z, p1, 'real');
        z1 = z(i); z(i) = [];
        sos(si, :) = single_zpksos([z1, 0], [p1, 0]);
    elseif numel(p) + 1 == numel(z) && ~isr(p1) && sum(isr(p)) == 1 && sum(isr(z)) == 1
        i = nearest_idx(z, p1, 'complex');
        z1 = z(i); z(i) = [];
        sos(si, :) = single_zpksos([z1, conj(z1)], [p1, conj(p1)]);
    else
        if isr(p1)
            prealidx = find(isr(p));
            p2_idx = prealidx(idx_worst(p(prealidx)));
            p2 = p(p2_idx);
            p(p2_idx) = [];
        else
            p2 = conj(p1);
        end
        if ~isempty(z)
            i = nearest_idx(z, p1, 'any');
            z1 = z(i); z(i) = [];
            if ~isr(z1)
                sos(si, :) = single_zpksos([z1, conj(z1)], [p1, p2]);
            elseif ~isempty(z)
                i = nearest_idx(z, p1, 'real');
                z2 = z(i); z(i) = [];
                sos(si, :) = single_zpksos([z1, z2], [p1, p2]);
            else
                sos(si, :) = single_zpksos(z1, [p1, p2]);
            end
        else
            sos(si, :) = single_zpksos([], [p1, p2]);
        end
    end
end
sos(1, 1 : 3) = sos(1, 1 : 3) * k;
end

function i = idx_worst(p)
% idx_worst - Index of the pole closest to the unit circle (the first on
% ties, as numpy argmin).
[~, i] = min(abs(1 - abs(p)));
end

function i = nearest_idx(fro, to, which)
% nearest_idx - scipy _nearest_real_complex_idx: index of the element of fro
% nearest to the value to, among the real ones, the complex ones or any
% ('real', 'complex', 'any'); ties in the order of a stable sort.
[~, order] = sort(abs(fro - to));
switch which
    case 'any'
        i = order(1);
    case 'real'
        i = order(find(imag(fro(order)) == 0, 1));
    otherwise
        i = order(find(imag(fro(order)) ~= 0, 1));
end
end

function row = single_zpksos(z, p)
% single_zpksos - One section from at most two zeros and two poles (scipy
% _single_zpksos with unit gain): the polynomial coefficients [b a], each
% right-aligned in its half of the 6-vector.
row = zeros(1, 6);
b = cpoly(z);
a = cpoly(p);
row(4 - numel(b) : 3) = b;
row(7 - numel(a) : 6) = a;
end

function c = cpoly(r)
% cpoly - numpy.poly of at most 2 roots, real part (the roots come in
% conjugate or real pairs, so the coefficients are real).
r = r(:).';
switch numel(r)
    case 0
        c = 1;
    case 1
        c = [1, -real(r)];
    otherwise
        % (x - r1)(x - r2) = x^2 - (r1 + r2) x + r1 r2, as numpy.convolve (its dot
        % product rounds each complex product without fused multiply-adds)
        a = real(r(1)); b = imag(r(1)); c2 = real(r(2)); d = imag(r(2));
        c = [1, -c2 + -a, (-a) * (-c2) - (-b) * (-d)];
end
end

function [zc, zr] = cplxreal(z)
% cplxreal - scipy _cplxreal: split roots into complex conjugate pairs (one
% positive-imaginary representative each, the average of the pair) and
% real roots (imaginary part within 100 eps of the modulus), both sorted
% by real part. Errors when a complex root has no conjugate.
z = z(:);
zc = complex(zeros(0, 1));
zr = zeros(0, 1);
if isempty(z)
    return
end
tol = 100 * eps;
[~, ord] = sortrows([real(z), abs(imag(z))]);
z = z(ord);
real_idx = abs(imag(z)) <= tol * abs(z);
zr = real(z(real_idx));
if all(real_idx)
    return
end
z = z(~real_idx);
zp = z(imag(z) > 0);
zn = z(imag(z) < 0);
if numel(zp) ~= numel(zn)
    error('scipy_butter_sos:conj', 'Array contains complex value with no matching conjugate.');
end
same_real = diff(real(zp)) <= tol * abs(zp(1 : end - 1));
diffs = diff([0; same_real(:); 0]);
run_starts = find(diffs > 0);
run_stops = find(diffs < 0);
for i = 1 : numel(run_starts)
    rng = run_starts(i) : run_stops(i);
    [~, o] = sort(abs(imag(zp(rng)))); zp(rng) = zp(rng(o));
    [~, o] = sort(abs(imag(zn(rng)))); zn(rng) = zn(rng(o));
end
if any(abs(zp - conj(zn)) > tol * abs(zn))
    error('scipy_butter_sos:conj', 'Array contains complex value with no matching conjugate.');
end
zc = (zp + conj(zn)) / 2;
end

function q = cdiv(a, b)
% cdiv - numpy complex division, element-wise: Smith's method with a
% reciprocal and fused multiply-adds (numpy's compiled loop). Dividing by
% the larger of the real and imaginary parts of b avoids overflow.
ar = real(a); ai = imag(a); br = real(b); bi = imag(b);
zz = zeros(size(ar)) + zeros(size(br));      % broadcast size (empty if either is)
ar = ar + zz; ai = ai + zz; br = br + zz; bi = bi + zz;
qr = zz; qi = zz;
s = abs(br) >= abs(bi);
rat = bi(s) ./ br(s);
scl = 1.0 ./ fma_emul(bi(s), rat, br(s));
qr(s) = fma_emul(ai(s), rat, ar(s)) .* scl;
qi(s) = fma_emul(-ar(s), rat, ai(s)) .* scl;
t = ~s;
rat = br(t) ./ bi(t);
scl = 1.0 ./ fma_emul(br(t), rat, bi(t));
qr(t) = fma_emul(ar(t), rat, ai(t)) .* scl;
qi(t) = fma_emul(ai(t), rat, -ar(t)) .* scl;
q = complex(qr, qi);
end

function c = cmul(a, b)
% cmul - numpy complex multiplication with fused multiply-adds:
% re = fma(ar, br, -(ai bi)), im = fma(ar, bi, ai br)
ar = real(a); ai = imag(a); br = real(b); bi = imag(b);
c = complex(fma_emul(ar, br, -(ai .* bi)), fma_emul(ar, bi, ai .* br));
end

function c = cprod(v)
% cprod - numpy.prod of a complex vector (sequential products); 1 when empty.
if isempty(v)
    c = complex(1);
    return
end
c = complex(v(1));
for i = 2 : numel(v)
    c = cmul(c, v(i));
end
end

function s = csq(v)
% csq - numpy square of a complex array (one complex multiplication).
s = cmul(v, v);
end
