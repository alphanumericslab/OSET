function C = Cost_lambda(x, b, s, epsilon2, lambda)
% Cost_lambda - Deprecated: without a direct replacement: the cost is computed inside
% optimal_smoothness_factor (formerly OptimalSmoothnessFactor). Legacy code:
% function C = Cost_lambda(x, b, s, epsilon2, lambda)
% n = min([length(x), length(b), length(s)]);
% x = x(1:n);
% b = b(1:n);
% s = s(1:n);
% C = sum(((s.*x + b)./(1 + lambda.*s.^2)).^2) - epsilon2;
% end
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
error('Cost_lambda has been deprecated. Its cost is computed inside optimal_smoothness_factor (formerly OptimalSmoothnessFactor).');

