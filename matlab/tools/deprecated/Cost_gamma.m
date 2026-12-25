function C = Cost_gamma(x, b, s, sigma2, gamma)
% Cost_gamma - Deprecated: without a direct replacement: the cost is computed inside
% optimal_smoothness_factor (formerly OptimalSmoothnessFactor). Legacy code:
% n = min([length(x), length(b), length(s)]);
% x = x(1:n);
% b = b(1:n);
% s = s(1:n);
% C = sum(((s.^2.*x + s.*b)./(gamma + s.^2)).^2) - sigma2;
% end
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
error('Cost_gamma has been deprecated. Its cost is computed inside optimal_smoothness_factor (formerly OptimalSmoothnessFactor).');
