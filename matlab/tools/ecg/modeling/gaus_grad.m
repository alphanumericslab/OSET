function gr = gaus_grad(t, p)
% gaus_grad - Gradient of a sum of Gaussian kernels with respect to their parameters.
%
%   For the model g(t) = sum_k a_k * exp(-(t - c_k)^2 / (2 * b_k^2)) of
%   gaus_val, returns the analytic partial derivatives at every time sample,
%
%       dg/da_k = exp(-(t - c_k)^2 / (2 * b_k^2)),
%       dg/db_k = a_k * (t - c_k)^2 / b_k^3 * exp(-(t - c_k)^2 / (2 * b_k^2)),
%       dg/dc_k = a_k * (t - c_k)   / b_k^2 * exp(-(t - c_k)^2 / (2 * b_k^2)).
%
%   Its transpose is the Jacobian of the model used by the least-squares fit
%   of gaus_fit; it also gives the Fisher information of the parameters in
%   additive white Gaussian noise (Cramer-Rao bounds, see the reference).
%
% Syntax:
%   gr = gaus_grad(t, p)
%
% Inputs:
%   t: Time samples (vector, any orientation; any time unit, the same as the
%       widths and centers in p).
%   p: Kernel parameters [a1 b1 c1 a2 b2 c2 ...] (amplitudes (any unit), widths
%       and centers (units of t); vector of length 3*K or 3 x K matrix, read column-wise).
%
% Outputs:
%   gr: Gradient (length(p) x length(t)): row i is the derivative of the
%       model at each time sample with respect to p(i) (units of the model per
%       unit of p(i)).
%
% References:
%   D. Fattahi and R. Sameni, "Cramer-Rao lower bounds of model-based
%   electrocardiogram parameter estimation," IEEE Transactions on Signal
%   Processing, vol. 70, pp. 3181-3192, 2022, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2021: First release.
%   2026: Renamed from GausGrad (snake_case); GausGrad remains as a deprecated
%       wrapper. t is forced to a column (a row-vector t raised an error).
%
% Authors:
%   Davood Fattahi, 2021
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Column time axis, so that each derivative below is a column of length(t)
t = t(:);
gr = zeros(length(p), length(t));
p = p(:); % kernels as consecutive [a; b; c] triplets

% Derivatives with respect to the amplitude, width and center of each kernel
for i = 1 : 3 : length(p)
    gr(i, :) = gaus_val(t, [1, p(i + 1), p(i + 2)]); % unit-amplitude kernel
    gr(i + 1, :) = (((t - p(i + 2)).^2) / (p(i + 1)^3)) .* gaus_val(t, [p(i), p(i + 1), p(i + 2)]);
    gr(i + 2, :) = ((t - p(i + 2)) / (p(i + 1)^2)) .* gaus_val(t, [p(i), p(i + 1), p(i + 2)]);
end
