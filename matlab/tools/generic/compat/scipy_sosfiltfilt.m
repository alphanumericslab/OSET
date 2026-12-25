function y = scipy_sosfiltfilt(sos, x, padlen)
% scipy_sosfiltfilt - Zero-phase forward-backward second-order-section filtering (scipy.signal.sosfiltfilt).
%
%   Filters x forward and backward with the cascade sos along the samples,
%   as scipy.signal.sosfiltfilt with padtype='odd': x is extended at both
%   ends by padlen samples of odd reflection (2 x(1) - x(padlen+1:-1:2),
%   ...), each pass starts from the steady state scipy_sosfilt_zi(sos)
%   scaled by the first sample of its input, and the extension is cut off.
%   The default padlen is scipy's: 3 * (2 * n_sections + 1 - min(number of
%   sections with b2 = 0, number of sections with a2 = 0)). Each pass
%   reproduces scipy's sosfilt rounding (fused multiply-adds), so the
%   result is bit-identical to scipy for the same sections. MATLAB's
%   filtfilt uses another extension and other initial conditions, so its
%   edges differ from scipy's.
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls scipy directly).
%
% Syntax:
%   y = scipy_sosfiltfilt(sos, x)
%   y = scipy_sosfiltfilt(sos, x, padlen)
%
% Inputs:
%   sos: Second-order sections, n_sections x 6 ([b0 b1 b2 1 a1 a2] per row,
%       e.g. from scipy_butter_sos).
%   x: Signal, channels x samples (filtered along the rows); a vector of
%       either orientation is filtered along its length.
%   padlen (optional): Number of samples of odd extension at each end
%       (0: none). Default [] (scipy's default above). x must be longer than
%       padlen.
%
% Outputs:
%   y: Filtered signal, the size of x (a row vector for a vector x).
%
% Example:
%   % Zero-phase 0.5-40 Hz band-pass of an ECG lead sampled at 500 Hz
%   fs = 500; ecg = randn(1, 5000);
%   y = scipy_sosfiltfilt(scipy_butter_sos(4, [0.5 40], 'bandpass', fs), ecg);
%
% References:
%   scipy.signal.sosfiltfilt: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.sosfiltfilt.html
%   Gustafsson F. Determining the initial states in forward-backward
%   filtering. IEEE Trans Signal Process. 1996;44(4):988-992, doi:10.1109/78.492552.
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

if ~isnumeric(sos) || ~ismatrix(sos) || size(sos, 2) ~= 6 || isempty(sos)
    error('scipy_sosfiltfilt:sos', 'sos array must be 2D with shape (n_sections, 6)');
end
if any(sos(:, 4) ~= 1)
    error('scipy_sosfiltfilt:sos', 'sos[:, 3] should be all ones');
end
if ~isnumeric(x) || ~isreal(x) || ~ismatrix(x)
    error('scipy_sosfiltfilt:x', 'x must be a real numeric vector or matrix (channels x samples)');
end
sos = double(sos);
x = double(x);
if isvector(x)
    x = x(:).';
end
ns = size(sos, 1);
% scipy's default extension: three times the number of taps of the
% cascade, less the second-order terms that are zero in every section.
if nargin < 3 || isempty(padlen)
    ntaps = 2 * ns + 1 - min(nnz(sos(:, 3) == 0), nnz(sos(:, 6) == 0));
    padlen = 3 * ntaps;
end
if ~isscalar(padlen) || padlen < 0 || padlen ~= fix(padlen)
    error('scipy_sosfiltfilt:padlen', 'padlen must be a non-negative integer');
end
n = size(x, 2);
if n <= padlen
    error('scipy_sosfiltfilt:short', 'The length of the input vector x must be greater than padlen, which is %d.', padlen);
end
% Odd extension: point reflection about the end samples.
if padlen > 0
    ext = [2 * x(:, 1) - x(:, padlen + 1 : -1 : 2), x, 2 * x(:, n) - x(:, n - 1 : -1 : n - padlen)];
else
    ext = x;
end
% Forward then backward pass, each started at the steady state of its
% first input sample, then the extension removed.
zi = scipy_sosfilt_zi(sos);
u = ext.';                                   % samples x channels
u = cascade(sos, zi, u, u(1, :));
u = flipud(u);
u = cascade(sos, zi, u, u(1, :));
u = flipud(u);
y = u(padlen + 1 : end - padlen, :).';
end

function u = cascade(sos, zi, u, x0)
% cascade - One pass of the section cascade on u (samples x channels).
% scipy sosfilt with initial states zi * x0 (x0: first sample of each channel).
% scipy's compiled loop evaluates each section with fused multiply-adds:
%   y = fma(b0, x, z1); z1 = fma(b1, x, -a1 * y) + z2; z2 = fma(b2, x, -a2 * y).
% MATLAB has no fma, so each one is emulated with an exact product
% (Dekker's splitting) and an exact sum (TwoSum), which reproduces scipy's
% rounding (MATLAB's filter rounds the products and sums separately, and
% narrow-band sections amplify that difference to about 1e-12).
ns = size(sos, 1);
b0 = sos(:, 1); b1 = sos(:, 2); b2 = sos(:, 3); a1 = sos(:, 5); a2 = sos(:, 6);
SPLIT = 134217729;                       % 2^27 + 1
% split the coefficients once
[b0h, b0l] = split(b0, SPLIT); [b1h, b1l] = split(b1, SPLIT); [b2h, b2l] = split(b2, SPLIT);
[n, nc] = size(u);
for c = 1 : nc
    z1 = zi(:, 1) * x0(c);
    z2 = zi(:, 2) * x0(c);
    for t = 1 : n
        xc = u(t, c);
        q = SPLIT * xc; xh = q - (q - xc); xl = xc - xh;
        % The sample runs through the sections in turn; the output of one
        % is the input of the next.
        for s = 1 : ns
            % y = fma(b0, xc, z1)
            p = b0(s) * xc;
            e = ((b0h(s) * xh - p) + b0h(s) * xl + b0l(s) * xh) + b0l(s) * xl;
            v = p + z1(s); w = v - p; r = (p - (v - w)) + (z1(s) - w);
            y = v + (r + e);
            % z1 = fma(b1, xc, -a1 * y) + z2
            m = -(a1(s) * y);
            p = b1(s) * xc;
            e = ((b1h(s) * xh - p) + b1h(s) * xl + b1l(s) * xh) + b1l(s) * xl;
            v = p + m; w = v - p; r = (p - (v - w)) + (m - w);
            z1(s) = (v + (r + e)) + z2(s);
            % z2 = fma(b2, xc, -a2 * y)
            m = -(a2(s) * y);
            p = b2(s) * xc;
            e = ((b2h(s) * xh - p) + b2h(s) * xl + b2l(s) * xh) + b2l(s) * xl;
            v = p + m; w = v - p; r = (p - (v - w)) + (m - w);
            z2(s) = v + (r + e);
            xc = y;
            q = SPLIT * xc; xh = q - (q - xc); xl = xc - xh;
        end
        u(t, c) = xc;
    end
end
end

function [h, l] = split(a, SPLIT)
% split - Dekker's splitting: a = h + l, each with at most 26 significant
% bits, so that products of halves are exact in double precision.
q = SPLIT * a;
h = q - (q - a);
l = a - h;
end
