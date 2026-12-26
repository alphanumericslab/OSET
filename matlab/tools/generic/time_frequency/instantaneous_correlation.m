function r = instantaneous_correlation(x, tau)
% instantaneous_correlation - Symmetric instantaneous (local) autocorrelation of a signal at given lags.
%
%   r = instantaneous_correlation(x, tau) returns, for every sample t and every lag
%   tau(i), the product
%       r(t, i) = x(t - k_i) * x(t + k_i),   k_i = round(tau(i)/2),
%   i.e. the instantaneous autocorrelation centered on t, which is the kernel of the
%   Wigner-Ville distribution (its Fourier transform over the lag gives the
%   time-frequency distribution). Unlike the ordinary autocorrelation it is not averaged
%   over time, so it follows the local correlation structure of non-stationary
%   biosignals; averaging r over time or over beats gives a smoothed local
%   autocorrelation (e.g. of the fetal ECG in abdominal recordings).
%
% Syntax:
%   r = instantaneous_correlation(x, tau)
%
% Inputs:
%   x: input signal (real vector, any orientation; any amplitude unit)
%   tau: vector of lags (samples); each half-lag tau(i)/2 is rounded to an integer
%
% Outputs:
%   r: N x length(tau) matrix of instantaneous correlations (N = length(x)); column i
%       corresponds to tau(i); units of x^2 (r = x(n + tau/2)*x(n - tau/2))
%
% Notes:
%   - The effective lag between the two samples is 2*round(tau(i)/2): it equals tau(i)
%     for even lags; odd lags are rounded to an even lag (e.g. tau = 1 and 3 use the
%     sample pairs (t-1, t+1) and (t-2, t+2)), and tau(i) and -tau(i) give the same
%     column.
%   - Samples beyond the signal are taken as zero, so the first and last |round(tau(i)/2)|
%     rows of column i are zero.
%   - For a complex x MATLAB conjugates both factors (x' in the padding), and the
%     Python version takes the real part; the function is intended for real signals.
%
% Revision History:
%   2010: First release
%   2026: Renamed from InstCorr (snake_case); InstCorr remains as a deprecated wrapper;
%       documented
%
% Authors:
%   Reza Sameni, 2010
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x = x(:);
N = length(x);
% Zero padding by the largest half-lag, so that every shifted index stays inside xx
M = ceil(max(abs(tau))/2);
xx = [zeros(1, M) x' zeros(1, M)];

r = zeros(N, length(tau));
t = 1 : N;
for i = 1 : length(tau)
    % Symmetric pair (t - k, t + k), k = round(tau(i)/2), centered on t; +M maps to the padded signal
    tt1 = t - round(tau(i)/2);
    tt2 = t + round(tau(i)/2);
    r(:, i) = xx(tt1 + M) .* xx(tt2 + M);
end
end
