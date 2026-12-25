function [y, p] = polynomial_fit(x, fs, N, varargin)
% polynomial_fit - Polynomial fit over a signal segment using least square or
%   pseudo-inversion
%
%   Fits the polynomial y(t) = p(1) + p(2)*t + ... + p(N+1)*t^N, with t in
%   seconds from the first sample (t = (0:L-1)/fs), to the L samples of x in
%   the least-squares sense. With the (N+1) x L matrix T of the powers of t,
%   the coefficients solve the normal equations (T*T')*p = T*x', either with
%   the backslash operator ('LS') or with the pseudo-inverse of T*T'
%   ('PINV', which also gives the minimum-norm solution when T*T' is
%   singular, e.g., for fewer samples than coefficients). Typical uses are
%   the removal of a slow baseline trend or the smoothing of a short segment
%   of an ECG or other biosignal.
%
% Syntax:
%   [y, p] = polynomial_fit(x, fs, N)
%   [y, p] = polynomial_fit(x, fs, N, method)
%
% Inputs:
%   x: the (noisy) input signal, vector of length L (row or column; any
%       amplitude unit)
%   fs: sampling frequency (Hz)
%   N: polynomial order (>= 0; N = 0 fits the mean)
%   method: optional argument to specify the method ('LS': least squares or
%       'PINV': pseudo inverse) for solving the linear equation. Default = 'LS'
%
% Outputs:
%   y: fitted polynomial evaluated at the samples of x (1 x L row vector;
%       units of x)
%   p: (N+1) x 1 polynomial coefficients in increasing order of power (of
%       time in seconds); p(k+1) is in units of x per s^k
%
% Notes:
%   - The normal equations square the condition number of T; for high
%     orders or long segments (large t) the system becomes ill-conditioned
%     and 'LS' may warn of a singular matrix, in which case 'PINV' is the
%     safer choice.
%   - An error is raised for N < 0 or an unknown method.
%
% Example:
%   % Fit a quadratic baseline trend to a 10 s noisy segment sampled at 250 Hz
%   fs = 250; t = (0 : 10*fs - 1) / fs;
%   x = 0.2 + 0.05*t - 0.01*t.^2 + 0.1*randn(size(t));
%   [y, p] = polynomial_fit(x, fs, 2);   % p is close to [0.2; 0.05; -0.01]
%
% Revision History:
%   2011: First release
%   2023: Documented and extended to LS and renamed from deprecated version PolyFit()
%
% Authors:
%   Reza Sameni, 2011-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x = x(:)'; % Ensure x is a row vector

if N < 0
    error('polynomial order must be >= 0');
end

if nargin > 3
    if isequal(varargin{1}, 'LS') || isequal(varargin{1}, 'PINV')
        method = varargin{1};
    else
        error('Unknown method');
    end
else
    method = 'LS';
end

% Time axis in seconds and the normal equations T*T'*p = T*x' of the
% least-squares fit.
L = length(x);
t = (0 : L-1) / fs;

T = zeros(N + 1, L);
TX = zeros(N + 1, 1);
for i = 1 : N + 1
    T(i, :) = t.^(i-1); % row i: t^(i-1)
    TX(i) = x * T(i,:)';
end

switch method
    case 'LS'
        p = (T * T') \ TX;
    case 'PINV'
        p = pinv(T * T') * TX; % minimum-norm solution if T*T' is singular
end

y = p' * T; % fitted polynomial at the sample times
