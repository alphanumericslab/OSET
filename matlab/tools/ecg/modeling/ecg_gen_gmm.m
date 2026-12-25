function [ecg, phi] = ecg_gen_gmm(phi, theta0, alpha, b, theta)
% ecg_gen_gmm - Synthetic ECG from a phase signal using a Gaussian mixture model.
%
%   Generates a single-channel synthetic ECG by evaluating a sum of Gaussian
%   kernels on a cardiac phase signal, the morphology part of the dynamical
%   ECG model of McSharry et al. (2003):
%       phi(n) <- mod(phi(n) + theta0 + pi, 2*pi) - pi
%       ecg(n) = sum_k alpha_k * exp(-d_k(n)^2 / (2 * b_k^2)),
%       d_k(n) = mod(phi(n) - theta_k + pi, 2*pi) - pi.
%   Both the shifted phase and the phase distances are wrapped to [-pi, pi),
%   so kernels placed near +-pi continue smoothly into the next beat.
%   Driving the model with the phase of a real ECG (e.g. from
%   phase_calculator) gives a synthetic ECG with the same beat timing; the
%   shift theta0 moves the synthetic beats relative to that ECG, e.g. to
%   simulate a fetal or second ECG source with its own timing.
%
% Syntax:
%   [ecg, phi] = ecg_gen_gmm(phi, theta0, alpha, b, theta)
%
% Inputs:
%   phi: Cardiac phase in radians, in [-pi, pi], e.g. calculated from a real
%       ECG (vector of length N, either orientation).
%   theta0: Phase shift of the synthetic ECG in radians (scalar).
%   alpha: Amplitudes of the L Gaussian kernels (vector, signal units).
%   b: Widths of the Gaussian kernels (vector of length L, STD in radians).
%   theta: Centres of the Gaussian kernels (vector of length L, radians).
%
% Outputs:
%   ecg: Synthetic ECG (1 x N row vector; units of alpha).
%   phi: Shifted phase wrapped to [-pi, pi) (1 x N row vector).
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
%   2007: First release.
%   2023: Renamed from the deprecated version SingleChannelECGGenerator.
%   2026: Vector inputs accepted in either orientation (column vectors gave
%         wrong results before); outputs are always rows.
%
% Authors:
%   Reza Sameni, 2007-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Vectors of either orientation are accepted; the matrix form below needs rows
phi = phi(:)';
alpha = alpha(:)';
b = b(:)';
theta = theta(:)';

N = length(phi);

% Shift ECG phase by theta0 and wrap it within [-pi, pi]
phi = mod(phi + theta0 + pi, 2 * pi) - pi;

% N x L matrix of wrapped phase distances between every sample and every kernel centre
dtetai = mod(phi(ones(length(theta), 1), :)' - theta(ones(1, N), :) + pi, 2 * pi) - pi;

% Sum of the L kernels at each sample
ecg = sum(alpha(ones(1, N), :) .* exp(-dtetai .^ 2 ./ (2 * b(ones(1, N), :) .^ 2)), 2)';
