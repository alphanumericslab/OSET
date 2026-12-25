function g = gaus_val(t, p)
% gaus_val - Values of a sum of Gaussian kernels at given time samples.
%
%   Evaluates the sum-of-Gaussians model used for ECG beats and waves,
%
%       g(t) = sum_k a_k * exp(-(t - c_k)^2 / (2 * b_k^2)),
%
%   where a_k, b_k and c_k are the amplitude, width (standard deviation) and
%   center of kernel k. Each ECG wave (P, Q, R, S, T) is typically described
%   by one or two kernels. The time axis t and the widths and centers share
%   the same unit (seconds, samples or phase radians, as chosen by the
%   caller). This is the model fitted by gaus_fit; its gradient with respect
%   to the parameters is given by gaus_grad.
%
% Syntax:
%   g = gaus_val(t, p)
%
% Inputs:
%   t: Time samples (vector, any orientation; any time unit, the same as the
%       widths and centers in p).
%   p: Kernel parameters, either a 3 x K matrix with one kernel per column
%       (rows: amplitude a (any unit), width b and center c (units of t)) or the vector
%       [a1 b1 c1 a2 b2 c2 ...] of length 3*K (any orientation).
%
% Outputs:
%   g: Model values at the time samples (column vector, length(t) x 1; units of
%       the amplitudes a).
%
% Notes:
%   - All K kernels are summed; a matrix p is not evaluated as separate
%     models.
%   - A zero width gives NaN (0/0) at the kernel center and 0 elsewhere.
%
% Example:
%   % P, QRS and T waves of a synthetic beat sampled at 500 Hz (t in s)
%   t = (0 : 399) / 500;
%   p = [0.1 0.02 0.20; 1.0 0.01 0.35; 0.3 0.04 0.60]';
%   plot(t, gaus_val(t, p));
%
% References:
%   D. Fattahi and R. Sameni, "Cramer-Rao lower bounds of model-based
%   electrocardiogram parameter estimation," IEEE Transactions on Signal
%   Processing, vol. 70, pp. 3181-3192, 2022, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2021: First release.
%   2026: Renamed from GausVal (snake_case); GausVal remains as a deprecated
%       wrapper.
%
% Authors:
%   Davood Fattahi, 2021
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

t = t(:); % Ensure 't' is a column vector

% A parameter vector holds the kernels as consecutive [a; b; c] triplets
if isvector(p)
    p = reshape(p, 3, []); % one kernel per column
end

% Evaluate every kernel on the column t (one column per kernel) and sum them
g = sum(p(1, :) .* exp(-((repmat(t, 1, size(p, 2)) - p(3, :)).^2) ./ (2 * p(2, :).^2)), 2);
