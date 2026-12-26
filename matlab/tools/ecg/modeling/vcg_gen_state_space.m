function [vcg, phi] = vcg_gen_state_space(N, fs, f, alpha, b, theta, theta0)
% vcg_gen_state_space - Synthetic cardiac dipole/VCG from the state-space form of the sum of Gaussian model.
%
%   The cardiac dipole (the vectorcardiogram, VCG) is modeled as in
%   Sameni et al. (2007), the three-dimensional extension of the dynamical
%   ECG model of McSharry et al. (2003): each coordinate c = x, y, z is a
%   sum of Gaussian kernels in the cardiac phase,
%       c(n) = sum_k alpha_k^c * exp(-d_k^c(n)^2 / (2 * (b_k^c)^2)),
%       d_k^c(n) = mod(phi(n) - theta_k^c + pi, 2*pi) - pi,
%   and the phase rotates at the constant angular frequency w = 2*pi*f.
%   This function integrates the state-space (differential) form of the
%   model with the forward Euler method, dt = 1/fs:
%       phi(n+1) = mod(phi(n) + w*dt + pi, 2*pi) - pi,
%       c(n+1) = c(n) - dt * sum_k w * alpha_k^c / (b_k^c)^2 * d_k^c(n)
%                         * exp(-d_k^c(n)^2 / (2 * (b_k^c)^2)),
%   starting from the Gaussian sum at theta0. It is the form used in
%   model-based filtering of the ECG (e.g. Kalman filtering with the
%   dynamical model) and gives the same dipole as the closed form of
%   vcg_gen_direct_sum up to the Euler integration error, which decreases
%   with dt.
%
% Syntax:
%   [vcg, phi] = vcg_gen_state_space(N, fs, f, alpha, b, theta, theta0)
%
% Inputs:
%   N: Number of samples.
%   fs: Sampling frequency in Hz.
%   f: Heart rate in Hz (BPM/60), constant.
%   alpha: Structure with fields x, y and z: amplitudes of the Gaussian
%       kernels of each dipole/VCG coordinate (vectors, signal units).
%   b: Structure with fields x, y and z: widths of the kernels (vectors of
%       the same lengths as alpha, STD in radians).
%   theta: Structure with fields x, y and z: centers of the kernels
%       (vectors of the same lengths as alpha, radians).
%   theta0: Initial phase in radians.
%
% Outputs:
%   vcg: Structure with fields x, y and z, the dipole/VCG coordinates
%       (1 x N row vectors; units of alpha).
%   phi: Cardiac phase in radians, wrapped to [-pi, pi) after the first
%       sample (1 x N row vector).
%
% Notes:
%   - The kernel vectors alpha.c, b.c and theta.c are accepted as rows or
%     columns (also mixed).
%   - The first sample is the Gaussian sum at theta0 (also for N = 1).
%   - The integration has no baseline restoring term, so the Euler error is
%     not pulled back and can accumulate slowly over beats.
%
% References:
%   - Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007).
%     Multichannel ECG and noise modeling: application to maternal and
%     fetal ECG signals. EURASIP Journal on Advances in Signal Processing,
%     2007, 043407. https://doi.org/10.1155/2007/43407
%   - McSharry, P. E., Clifford, G. D., Tarassenko, L., & Smith, L. A.
%     (2003). A dynamical model for generating synthetic electrocardiogram
%     signals. IEEE Transactions on Biomedical Engineering, 50(3), 289-294.
%     https://doi.org/10.1109/TBME.2003.808805
%
% Revision History:
%   2006: First release.
%   2023: Renamed from the deprecated version DipoleGenerator.
%   2026 (v5.1.0): The first sample is the Gaussian sum at the initial phase
%       also for N = 1 (it was assigned inside the integration loop, which
%       does not run for N = 1, and was returned as 0). The kernel vectors
%       are accepted as rows or columns, also mixed (mixed orientations
%       gave a size error).
%
% Authors:
%   Reza Sameni, 2006-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

w = 2 * pi * f;
dt = 1 / fs;

phi = zeros(1, N);
X = zeros(1, N);
Y = zeros(1, N);
Z = zeros(1, N);

phi(1) = theta0;

% Kernel parameters as row vectors (any input orientation)
for c = 'xyz'
    alpha.(c) = alpha.(c)(:)';
    b.(c) = b.(c)(:)';
    theta.(c) = theta.(c)(:)';
end

% Initial values: the Gaussian sums at the initial phase
X(1) = sum(alpha.x .* exp(-(mod(theta0 - theta.x + pi, 2 * pi) - pi) .^2 ./ (2 * b.x .^ 2)));
Y(1) = sum(alpha.y .* exp(-(mod(theta0 - theta.y + pi, 2 * pi) - pi) .^2 ./ (2 * b.y .^ 2)));
Z(1) = sum(alpha.z .* exp(-(mod(theta0 - theta.z + pi, 2 * pi) - pi) .^2 ./ (2 * b.z .^ 2)));

% Forward-Euler integration of the phase and of the derivatives of the Gaussian sums
for i = 1 : N-1
    % Constant-rate phase, wrapped to [-pi, pi)
    phi(i+1) = mod(phi(i) + w * dt + pi, 2 * pi) - pi;

    % Wrapped phase distances to the kernel centers of each coordinate
    dtetaix = mod(phi(i) - theta.x + pi, 2 * pi) - pi;
    dtetaiy = mod(phi(i) - theta.y + pi, 2 * pi) - pi;
    dtetaiz = mod(phi(i) - theta.z + pi, 2 * pi) - pi;

    % dc/dt = -sum_k w * alpha_k / b_k^2 * d_k * exp(-d_k^2 / (2 b_k^2))
    X(i+1) = X(i) - dt * sum(w * alpha.x ./ (b.x .^ 2) .* dtetaix .* exp(-dtetaix .^2 ./ (2 * b.x .^ 2)));
    Y(i+1) = Y(i) - dt * sum(w * alpha.y ./ (b.y .^ 2) .* dtetaiy .* exp(-dtetaiy .^2 ./ (2 * b.y .^ 2)));
    Z(i+1) = Z(i) - dt * sum(w * alpha.z ./ (b.z .^ 2) .* dtetaiz .* exp(-dtetaiz .^2 ./ (2 * b.z .^ 2)));
end

vcg.x = X;
vcg.y = Y;
vcg.z = Z;
