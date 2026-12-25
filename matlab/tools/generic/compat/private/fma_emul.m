function r = fma_emul(a, b, c)
% fma_emul - Fused multiply-add a .* b + c with a single rounding (emulated).
%
%   numpy and scipy are compiled with multiply-add contraction, so some of
%   their loops (numpy.interp, scipy.signal.lfilter and sosfilt) round
%   a * b + c once. MATLAB has no fma; this helper computes the product
%   exactly (Dekker's splitting) and the sum with TwoSum, which gives the
%   fused result (up to a double rounding of the tiny error terms, which in
%   practice does not occur). Element-wise, with implicit expansion.
%
% Syntax:
%   r = fma_emul(a, b, c)
%
% Inputs:
%   a, b, c: Real double arrays of compatible sizes (finite, |a .* b| well
%       below realmax).
%
% Outputs:
%   r: a .* b + c, rounded once.
%
% References:
%   Dekker TJ. A floating-point technique for extending the available
%   precision. Numer Math. 1971;18:224-242.
%   Ogita T, Rump SM, Oishi S. Accurate sum and dot product. SIAM J Sci
%   Comput. 2005;26(6):1955-1988.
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

SPLIT = 134217729;                % 2^27 + 1
% Exact product: p is the rounded product and e its rounding error, from
% the halves of a and b of at most 26 significant bits (Dekker).
p = a .* b;
q = SPLIT * a; ah = q - (q - a); al = a - ah;
q = SPLIT * b; bh = q - (q - b); bl = b - bh;
e = ((ah .* bh - p) + ah .* bl + al .* bh) + al .* bl;   % a .* b = p + e exactly
% Exact sum of p and c (TwoSum); the error terms are added once at the end.
s = p + c;
w = s - p;
t = (p - (s - w)) + (c - w);                            % p + c = s + t exactly
r = s + (t + e);
end
