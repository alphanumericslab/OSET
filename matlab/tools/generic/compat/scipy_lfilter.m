function [y, zf] = scipy_lfilter(b, a, x, zi)
% scipy_lfilter - One-pass IIR or FIR filtering with scipy.signal.lfilter semantics.
%
%   Filters x with the transfer function b / a along the samples, as
%   scipy.signal.lfilter(b, a, x, axis=-1, zi=zi). b and a are divided by
%   a(1) and run through the direct form II transposed, which reproduces
%   scipy's compiled loop rounding (fused multiply-adds):
%     y = fma(b1, x, z1); z(m) = fma(-y, a(m+1), fma(x, b(m+1), z(m+1)));
%     z(end) = fma(x, b(end), -(y * a(end))).
%   An IIR filter (numel(a) > 1) matches scipy exactly. For an FIR filter
%   (scalar a) scipy computes numpy.convolve(b / a(1), x), whose dot
%   products (BLAS) sum in an order that cannot be reproduced; the same
%   loop gives the exact result for most samples and is otherwise within
%   about 1e-15 of the largest output (it is closer to scipy than conv or
%   np_convolve). MATLAB's filter rounds each product and sum separately,
%   so it differs from scipy in the last bits.
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls scipy directly).
%
% Syntax:
%   y = scipy_lfilter(b, a, x)
%   [y, zf] = scipy_lfilter(b, a, x, zi)
%
% Inputs:
%   b, a: Numerator and denominator coefficients (non-empty vectors;
%       a(1) ~= 0).
%   x: Signal, channels x samples (filtered along the rows); a vector of
%       either orientation is filtered along its length.
%   zi (optional): Initial states, K = max(numel(a), numel(b)) - 1 values:
%       a vector (the same states for every channel) or channels x K.
%       Default [] (zeros, the filter at rest; scipy's zi=None).
%
% Outputs:
%   y: Filtered signal, the size of x (a row vector for a vector x).
%   zf: Final states, channels x K (scipy returns them only when zi is
%       given); pass them as zi to filter the next block of a stream.
%
% Example:
%   % Causal first-order baseline (DC) blocker on an ECG lead
%   ecg = randn(1, 5000);
%   y = scipy_lfilter([1 -1], [1 -0.995], ecg);
%
% References:
%   scipy.signal.lfilter: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.lfilter.html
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

if ~isnumeric(b) || ~isnumeric(a) || ~(isvector(b) || isscalar(b)) || ~(isvector(a) || isscalar(a)) || isempty(b) || isempty(a)
    error('scipy_lfilter:input', 'b and a must be non-empty numeric vectors');
end
if ~isnumeric(x) || ~isreal(x) || ~ismatrix(x)
    error('scipy_lfilter:x', 'x must be a real numeric vector or matrix (channels x samples)');
end
b = double(b(:).');
a = double(a(:).');
if a(1) == 0
    error('scipy_lfilter:a0', 'a(1) must be nonzero');
end
x = double(x);
if isvector(x)
    x = x(:).';
end
[nc, len] = size(x);
K = max(numel(a), numel(b)) - 1;             % number of states
if nargin < 4 || isempty(zi)
    zi = zeros(nc, K);
else
    zi = double(zi);
    if isvector(zi) && numel(zi) == K
        zi = repmat(zi(:).', nc, 1);
    end
    if ~isequal(size(zi), [nc, K])
        error('scipy_lfilter:zi', 'zi must have %d values, or be channels x %d', K, K);
    end
end

% A pure gain: scipy's FIR path, np.convolve(b / a0, x), is one product.
if K == 0
    y = x * (b(1) / a(1));
    zf = zeros(nc, 0);
    return
end
% Pad b and a to K + 1 coefficients and normalize by a(1).
n = K + 1;
b = [b, zeros(1, n - numel(b))];
a = [a, zeros(1, n - numel(a))];
a0 = a(1);
b = b / a0;
a = a / a0;
% The fused multiply-adds are emulated inline (exact product by Dekker's
% splitting, exact sum by TwoSum, as fma_emul) for speed: the coefficients
% are split once, each input and output sample once per time step.
SPLIT = 134217729;                           % 2^27 + 1 (Dekker's splitting)
q = SPLIT * b; bh = q - (q - b); bl = b - bh;
q = SPLIT * a; ah = q - (q - a); al = a - ah;
y = zeros(nc, len);
zf = zeros(nc, K);
for c = 1 : nc
    z = zi(c, :);
    % Direct form II transposed, one sample at a time: the output is the
    % first state plus b(1) x, then the states shift down, each updated by
    % the input and output terms of its delay.
    for t = 1 : len
        xv = x(c, t);
        q = SPLIT * xv; xh = q - (q - xv); xl = xv - xh;
        % yv = fma(b(1), xv, z(1))
        p = b(1) * xv;
        e = ((bh(1) * xh - p) + bh(1) * xl + bl(1) * xh) + bl(1) * xl;
        v = p + z(1); w = v - p; r = (p - (v - w)) + (z(1) - w);
        yv = v + (r + e);
        ny = -yv;
        q = SPLIT * ny; yh = q - (q - ny); yl = ny - yh;
        for m = 1 : n - 2
            % s = fma(xv, b(m+1), z(m+1))
            p = b(m + 1) * xv;
            e = ((bh(m + 1) * xh - p) + bh(m + 1) * xl + bl(m + 1) * xh) + bl(m + 1) * xl;
            v = p + z(m + 1); w = v - p; r = (p - (v - w)) + (z(m + 1) - w);
            s = v + (r + e);
            % z(m) = fma(-yv, a(m+1), s)
            p = ny * a(m + 1);
            e = ((yh * ah(m + 1) - p) + yh * al(m + 1) + yl * ah(m + 1)) + yl * al(m + 1);
            v = p + s; w = v - p; r = (p - (v - w)) + (s - w);
            z(m) = v + (r + e);
        end
        % z(n-1) = fma(xv, b(n), -(yv * a(n)))
        mm = -(yv * a(n));
        p = b(n) * xv;
        e = ((bh(n) * xh - p) + bh(n) * xl + bl(n) * xh) + bl(n) * xl;
        v = p + mm; w = v - p; r = (p - (v - w)) + (mm - w);
        z(n - 1) = v + (r + e);
        y(c, t) = yv;
    end
    zf(c, :) = z;
end
end
