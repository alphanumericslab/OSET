function E = ECGModelErrorTimeBased(observations, params, time)
%
% A time-based version of ECGModelError() for generating a sum of Gaussian
% model.
%
% Open Source ECG Toolbox, version 3.14, February 2019
% Reza Sameni, 2019

L = (length(params)/3);

alphai = params(1:L);
bi = params(L+1:2*L);
tetai = params(2*L+1:3*L);

Z = zeros(size(time));
for j = 1:length(alphai)
    dtetai = time - tetai(j);
    Z = Z + alphai(j) .* exp(-dtetai .^2 ./ (2*bi(j) .^ 2));
end

E = (Z - observations);
