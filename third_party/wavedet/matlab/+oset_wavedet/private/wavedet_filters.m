function q = wavedet_filters(fs, general, design)
% wavedet_filters - quadratic-spline wavelet filters q1..q5 of wavedet at a sampling rate
%
%   Method (Martinez et al. 2004, secs. II-A to II-C): the prototype wavelet is the
%   derivative of a smoothing function (a quadratic spline), so the WT at scale
%   2^k is proportional to the derivative of the ECG smoothed at that scale.
%   The transform is computed without decimation (algorithme a trous): scale k
%   is the cascade of the lowpass H upsampled by 1, 2, ..., 2^(k-2) and the
%   highpass G upsampled by 2^(k-1), H = [1 3 3 1]/8 and G = 2[1 -1]. The
%   design rate is 250 Hz; qspfilt5.m adapts the filters to 200, 360, 500 and
%   1000 Hz by interpolation, and ecg-kit stores designed cascades for other
%   rates ('mat', wavedet_qs_mat_filters). Each scale is an FIR filter, and the
%   WT is the causal filter output, so scale k is delayed by (numel(q{k}) - 1)/2
%   samples (compensated by the caller).
%
%   At 200, 250, 360, 500 and 1000 Hz the filters of qspfilt5.m (ecg-kit
%   common/wavedet), read from wavedet_qspfilt5_filters.json in this folder:
%   the taps of the Python reference, stored so that the WT is the same to
%   the last bits. They can be recomputed (design = true) by the port of
%   qspfilt5.m with MATLAB's interp ported line by line and its least-squares
%   design by scipy.signal.firls's formulas; the recomputed taps equal the
%   stored ones within 1e-9 relative at 360-1000 Hz and 2e-6 at 200 Hz (the
%   firls system is ill-conditioned, cond ~1e10-1e13, so its Cholesky solution
%   depends on the LAPACK build; MATLAB's interp differs from the stored taps
%   by as much). At other rates (or when general is true) the 250 Hz prototype
%   impulse responses are band-limited (sinc) resampled to fs on a grid
%   centered on their center of antisymmetry. The original designs these online
%   with qs_filter_design.m (an equiripple differentiator iterated with
%   fdesign/firpm plus a least-squares compensator), which has no exact
%   counterpart here; the sinc resampling is what qspfilt5's interp does for
%   360/500/1000 Hz (correlation with those filters >= 0.9999 at scales 2-5
%   and 0.97 at scale 1). Below 250 Hz the sinc is narrowed to the new Nyquist
%   band. The gain is irrelevant: every wavedet threshold is relative to the WT
%   itself.
%
% Syntax:
%   q = wavedet_filters(fs)
%   q = wavedet_filters(fs, general)
%   q = wavedet_filters(fs, general, design)
%
% Inputs:
%   fs      - sampling frequency (Hz)
%   general - true: always use the sinc resampling of the 250 Hz bank (default false)
%   design  - true: compute the qspfilt5 filters instead of reading the table (default false)
%
% Outputs:
%   q - 1 x 5 cell of row vectors, the FIR filters of the scales 2^1..2^5
%
% Requirements:
%   Signal Processing Toolbox (sinc): for the 'general' bank and for design = true
%
% License:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% References:
%   Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
%   delineator: evaluation on standard databases. IEEE Trans Biomed Eng
%   2004;51(4):570-581. doi:10.1109/TBME.2003.821031
%   Demski A, Llamedo Soria M. ecg-kit: a Matlab toolbox for cardiovascular
%   signal processing. J Open Res Softw 2016;4:e8. doi:10.5334/jors.86
%
% Revision History:
%   2002-2012: qspfilt5.m (ecg-kit, wavedet)
%   2026: Python port (ecg-diagnosis project) and MATLAB port of the Python
%       version, kept in sync with it
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2 || isempty(general)
    general = false;
end
if nargin < 3 || isempty(design)
    design = false;
end
% The banks are cached per (fs, general, design): every lead and excerpt reuses them.
persistent cache table
if isempty(cache)
    cache = containers.Map('KeyType', 'char', 'ValueType', 'any');
end
key = sprintf('%.17g_%d_%d', fs, logical(general), logical(design));
if isKey(cache, key)
    q = cache(key);
    return
end
% A rate counts as a qspfilt5 rate only when it is that integer to rounding error.
fs_i = np_round(fs);
if ~general && abs(fs - fs_i) < 1e-9 && any(fs_i == [200 250 360 500 1000])
    if design
        q = qspfilt5(fs_i);
    else
        if isempty(table)
            table = jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')), 'wavedet_qspfilt5_filters.json')));
        end
        raw = table.(sprintf('x%d', fs_i));
        q = cell(1, 5);
        for k = 1 : 5
            if iscell(raw), v = raw{k}; else, v = raw(k, :); end
            q{k} = double(v(:)).';
        end
    end
else
    q = general_bank(fs);
end
cache(key) = q;
end

function q = prototype_250()
% q1..q5 at 250 Hz (qspfilt5.m:17-40): Q_k(w) = H(w)H(2w)...G(2^(k-1)w).
% The equivalent FIR filters of the a trous cascade for the scales 2^1..2^5 (Martinez et al. 2004, sec. II-A,
% eqs. (4) and (7)), with the trailing zeros removed.

% Lowpass H and highpass G of the quadratic spline wavelet (qspfilt5.m taps).
h = 0.125 * [1 3 3 1];
g = 2 * [1 -1];
% Upsampling by m: m - 1 zeros after each tap (the "holes" of the a trous algorithm).
up = @(v, m) kron(v, [1, zeros(1, m - 1)]);
q = cell(1, 5);
q{1} = g;
q{2} = np_convolve(h, up(g, 2), 'full');
% Scale k: H upsampled by 1, 2, ..., 2^(k-2), then G upsampled by 2^(k-1).
q{3} = np_convolve(np_convolve(h, up(h, 2), 'full'), up(g, 4), 'full');
q{4} = np_convolve(np_convolve(np_convolve(h, up(h, 2), 'full'), up(h, 4), 'full'), up(g, 8), 'full');
q{5} = np_convolve(np_convolve(np_convolve(np_convolve(h, up(h, 2), 'full'), up(h, 4), 'full'), up(h, 8), 'full'), up(g, 16), 'full');
% The upsampled G ends in zeros; they are cut so that the length sets the delay (len - 1)/2.
for k = 1 : 5
    q{k} = q{k}(1 : find(q{k} ~= 0, 1, 'last'));
end
end

function q = qspfilt5(fs)
% qspfilt5.m: the filters for fs in 200/250/360/500/1000 Hz (exact port, including the 1-based slices).
% The 250 Hz filters interpolated to fs with MATLAB's interp: by 2 (500 Hz) or 4 (1000 Hz); by 4 and then
% every 5th tap (200 Hz = 250*4/5); by 6/5 twice (360 Hz = 250*(6/5)^2). The interpolation factors, filter
% orders, band edges, the 200 Hz scale-1 filter and the tap offsets of the decimations are those of qspfilt5.m.
q = prototype_250();
if fs == 250
    return
end
% Each filter is padded with a zero at both ends before the interpolation (qspfilt5.m).
ip = @(v, r, n, a) interp_port([0, v, 0], r, n, a);
% interp's half-length n per scale as qspfilt5.m.
ns = [1 3 7 7 7];
% Interpolation by 2 or 4.
if fs == 500 || fs == 1000
    r = 2 + 2 * (fs == 1000);
    for k = 1 : 5
        y = ip(q{k}, r, ns(k), 0.5);
        q{k} = y(2 : end - r);
    end
% 200 Hz: interpolation by 4 (band edge 0.4), then every 5th tap; scale 1 is set directly in qspfilt5.m.
elseif fs == 200
    st = [0 4 5 2 2]; % q2(4:5:end), q3(5:5:end), q4(2:5:end), q5(2:5:end)
    nn = [0 3 7 7 7];
    for k = 2 : 5
        y = ip(q{k}, 4, nn(k), 0.4);
        y = y(2 : end - 4);
        q{k} = y(st(k) : 5 : end);
    end
    q{1} = 1.1 * [5/4, -5/4]; % scale-1 gain set by hand in qspfilt5.m:71 (1.1, unexplained there)
% 360 Hz: twice interpolation by 6 and decimation by 5 (250 * 6/5 * 6/5 = 360), with per-scale tap offsets.
elseif fs == 360
    st1 = [4 1 5 3 3]; % (4|1|5|3|3):5:end
    st2 = [2 5 4 4 4]; % (2|5|4|4|4):5:end
    for k = 1 : 5
        y = ip(q{k}, 6, ns(k), 0.5);
        y = y(2 : end - 6);
        y = y(st1(k) : 5 : end);
        y = ip(y, 6, ns(k), 0.5);
        y = y(2 : end - 6);
        q{k} = y(st2(k) : 5 : end);
    end
else
    error('wavedet_filters:fs', 'qspfilt5 has no filters for fs = %g Hz', fs);
end
end

function y = interp_port(x, r, n, alpha)
% MATLAB interp(x, r, n, alpha) for a vector (toolbox/signal/signal/interp.m), as ported in the Python
% reference (row vector output). Upsampling of x by the integer factor r: zeros inserted between the samples,
% then a symmetric FIR lowpass of 2*r*n + 1 taps designed by least squares (firls) with band edge alpha
% (fraction of the input Nyquist band). The ends are filtered with an odd-symmetric extension of x, as
% interp.m, so that the output has r*numel(x) samples with no start-up transient. An error if x is shorter
% than 2*n + 1 samples.
x = x(:).';
lx = numel(x);
if 2 * n + 1 > lx
    error('wavedet_filters:interp', 'interp: the signal is shorter than 2*n+1 samples');
end
% designInterpFilt: gain r on the passband [0, alpha/(2r)] (in cycles per output sample); for alpha < 1, zero
% gain on bands of width alpha/r around each image k/r, the gaps between them left free (don't-care bands).
if alpha == 1
    m = [r r 0 0];
    f = [0, 1/(2*r), 1/(2*r), 0.5];
else
    nband = floor(0.5 * r);
    m = [r r zeros(1, 2 * nband)];
    a2r = alpha / 2 / r;
    f = zeros(1, 2 * nband + 2);
    f(2) = a2r;
    k = 0;
    for i = 3 : 2 : 2 * nband + 2
        k = k + 1;
        f(i) = k / r - a2r;
        f(i + 1) = k / r + a2r;
    end
    f(end) = min(f(end), 0.5);
end
% firls takes band edges in units of the Nyquist rate (MATLAB's convention), hence 2*f with fs=2.
b = firls_scipy(2 * r * n + 1, 2 * f, m);
% Zero-stuffed input; the filter state is first loaded with the odd extension 2*x(1) - x(2n+1:-1:2) of the
% start, then the output is shifted by the filter delay r*n.
rl = r * lx;
rn = r * n;
y = zeros(1, rl);
y(1 : r : end) = x;
od = zeros(1, 2 * rn);
od(1 : r : end) = 2 * x(1) - x(2 * n + 1 : -1 : 2);
[~, zi] = scipy_lfilter(b, 1, od, zeros(1, numel(b) - 1));
[y, zf] = scipy_lfilter(b, 1, y, zi);
y(1 : (lx - n) * r) = y(rn + 1 : rl);
% The last r*n output samples: the filter continued over the odd extension 2*x(end) - x(end-1:-1:end-2n).
od = zeros(1, 2 * rn);
od(1 : r : end) = 2 * x(end) - x(lx - 1 : -1 : lx - 2 * n);
od = scipy_lfilter(b, 1, od, zf);
y(rl - rn + 1 : end) = od(1 : rn);
end

function coeffs = firls_scipy(numtaps, bands, desired)
% scipy.signal.firls (unit weights, fs = 2), the filter design of the Python reference: the same
% least-squares system solved by Cholesky (scipy.linalg.solve, assume_a='pos'). MATLAB's firls
% solves the same ill-conditioned system differently (taps differ by up to ~1e-7 relative).
M = (numtaps - 1) / 2;
bands = reshape(bands, 2, []).';
desired = reshape(desired, 2, []).';
n = (0 : numtaps - 1).';
q = zeros(numtaps, 1);
for k = 1 : size(bands, 1)
    q = q + (sinc(bands(k, 2) * n) * bands(k, 2) - sinc(bands(k, 1) * n) * bands(k, 1));
end
Q = toeplitz(q(1 : M + 1)) + hankel(q(1 : M + 1), q(M + 1 : end));
n = n(1 : M + 1);
b = zeros(M + 1, 1);
for k = 1 : size(bands, 1)
    m = (desired(k, 2) - desired(k, 1)) / (bands(k, 2) - bands(k, 1));
    c = desired(k, 1) - bands(k, 1) * m;
    bb = zeros(M + 1, 2);
    for e = 1 : 2
        bk = bands(k, e);
        bb(:, e) = bk * (m * bk + c) * sinc(bk * n);
        bb(1, e) = bb(1, e) - m * bk * bk / 2;
        bb(2 : end, e) = bb(2 : end, e) + m * cos(n(2 : end) * pi * bk) ./ (pi * n(2 : end)).^2;
    end
    b = b + (bb(:, 2) - bb(:, 1));
end
R = chol(Q);
a = R \ (R' \ b);
coeffs = [a(end : -1 : 2); 2 * a(1); a(2 : end)].';
end

function q = general_bank(fs)
% Filters for a sampling rate qspfilt5 does not cover and ecg-kit has no cached bank for: the band-limited
% (sinc) resampling of the 250 Hz prototype (see the help above).

% beta < 1 narrows the interpolating sinc to the new Nyquist band when fs < 250 Hz (anti-aliasing).
beta = min(1, fs / 250);
proto = prototype_250();
q = cell(1, 5);
for k = 1 : 5
    % Center of antisymmetry of the prototype (in 250 Hz samples) and half-length of the new filter (fs samples).
    v = proto{k};
    L = numel(v);
    c = (L - 1) / 2;
    m = max(1, floor((L + 1) / 2 * fs / 250)); % at least 3 taps (a differentiator)
    % New taps at times t (in 250 Hz samples), symmetric about c; each the sinc interpolation of the prototype.
    t = c + (-m : m).' * 250 / fs;
    q{k} = sum(v .* beta .* sinc(beta * (t - (0 : L - 1))), 2).';
end
end
