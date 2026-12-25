function x = gaussian_mixture_model(params, t)
% gaussian_mixture_model - Sum of Gaussian kernels evaluated on a time or phase axis.
%
%   Evaluates the Gaussian mixture
%       x(t) = sum_k alpha_k * exp(-(t - theta_k)^2 / (2 * b_k^2))
%   with amplitudes alpha_k, widths (STD) b_k and centres theta_k. Unlike
%   ecg_gen_from_phase and ecg_gen_gmm, the distance t - theta_k is not
%   wrapped, so t may be a time axis as well as a phase axis. In OSET it
%   builds the template beats of the beat-by-beat ECG generators
%   (ecg_gen_warping, ecg_gen_inv_t_wave, ecg_gen_twa), where each ECG wave
%   is one kernel on a phase grid over [-pi, pi]; it can also model
%   multimodal probability densities (with weights alpha_k = w_k /
%   (sqrt(2*pi) * b_k)).
%
% Syntax:
%   x = gaussian_mixture_model(params, t)
%
% Inputs:
%   params: Kernel parameters, either a vector of length 3*L for L kernels,
%       [alpha, b, theta] with
%           alpha = params(1:L): kernel amplitudes (any unit)
%           b = params(L+1:2*L): kernel widths (STD, units of t)
%           theta = params(2*L+1:3*L): kernel centres (units of t)
%       or a structure with fields alpha, b and theta (vectors of length L)
%       with the same definitions.
%   t: Time or phase samples at which the mixture is evaluated (array of
%       any shape).
%
% Outputs:
%   x: Mixture evaluated at t, the same size as t (units of alpha).
%
% References:
%   - McSharry, P. E., Clifford, G. D., Tarassenko, L., & Smith, L. A.
%     (2003). A dynamical model for generating synthetic electrocardiogram
%     signals. IEEE Transactions on Biomedical Engineering, 50(3), 289-294.
%     https://doi.org/10.1109/TBME.2003.808805
%   - Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007).
%     Multichannel ECG and noise modeling: application to maternal and
%     fetal ECG signals. EURASIP Journal on Advances in Signal Processing,
%     2007, 043407. https://doi.org/10.1155/2007/43407
%
% Revision History:
%   2019: First release.
%   2023: Renamed from the deprecated version ECGModelTimeBased.
%
% Authors:
%   Reza Sameni, 2019-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isstruct(params)
    alpha = params.alpha;
    b = params.b;
    theta = params.theta;
else
    % Flat parameter vector: [alpha, b, theta], L values each
    L = length(params) / 3;

    alpha = params(1:L);
    b = params(L + 1 : 2 * L);
    theta = params(2 * L + 1 : 3 * L);
end

% Sum of the kernels, with the plain (unwrapped) distance to each centre
x = zeros(size(t));
for j = 1 : length(alpha)
    dtheta = t - theta(j);
    x = x + alpha(j) .* exp(-dtheta .^ 2 ./ (2 * b(j) .^ 2));
end
