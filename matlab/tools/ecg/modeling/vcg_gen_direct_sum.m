function [vcg, teta] = vcg_gen_direct_sum(N, fs, f, alpha, b, theta, theta0)
% vcg_gen_direct_sum - Synthetic cardiac dipole/VCG from the closed-form sum of Gaussian kernels.
%
%   The cardiac dipole (the vectorcardiogram, VCG) is modelled as in
%   Sameni et al. (2007), the three-dimensional extension of the dynamical
%   ECG model of McSharry et al. (2003): each coordinate c = x, y, z is a
%   sum of Gaussian kernels in the cardiac phase,
%       c(n) = sum_k alpha_k^c * exp(-d_k^c(n)^2 / (2 * (b_k^c)^2)),
%       d_k^c(n) = mod(phi(n) - theta_k^c + pi, 2*pi) - pi,
%   and the phase rotates at the constant angular frequency w = 2*pi*f.
%   This function evaluates the model directly: the phase is
%       phi(n) = mod(theta0 + pi + (n-1) * w / fs, 2*pi) - pi,
%   and every coordinate is the Gaussian sum at phi(n). It is the exact
%   (closed-form) counterpart of vcg_gen_state_space, which integrates the
%   time derivative of the same model numerically; the two differ only by
%   the integration error of the latter. Typical use: noise-free
%   three-dimensional dipoles to be projected onto body-surface leads (e.g.
%   for maternal/fetal ECG mixtures or lead-system studies).
%
% Syntax:
%   [vcg, teta] = vcg_gen_direct_sum(N, fs, f, alpha, b, theta, theta0)
%
% Inputs:
%   N: Number of samples.
%   fs: Sampling frequency in Hz.
%   f: Heart rate in Hz (BPM/60), constant.
%   alpha: Structure with fields x, y and z: amplitudes of the Gaussian
%       kernels of each dipole/VCG coordinate (vectors of either orientation, signal units).
%   b: Structure with fields x, y and z: widths of the kernels (vectors of
%       the same lengths as alpha, STD in radians).
%   theta: Structure with fields x, y and z: centres of the kernels
%       (vectors of the same lengths as alpha, radians).
%   theta0: Initial phase in radians.
%
% Outputs:
%   vcg: Structure with fields x, y and z, the dipole/VCG coordinates
%       (1 x N row vectors; units of alpha).
%   teta: Cardiac phase in radians, wrapped to [-pi, pi) (1 x N row vector).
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
%   2023: Renamed from the deprecated version DipoleGenerator2.
%   2026: Vector inputs accepted in either orientation (column vectors gave
%         wrong results before); outputs are always rows.
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Vectors of either orientation are accepted; the matrix form below needs rows
for c = 'xyz'
    alpha.(c) = alpha.(c)(:)';
    b.(c) = b.(c)(:)';
    theta.(c) = theta.(c)(:)';
end

w = 2 * pi * f;
dt = 1 / fs;

% Constant-rate phase, accumulated from theta0 and wrapped to [-pi, pi)
teta = cumsum([theta0 + pi, w * dt * ones(1, N - 1)]);
teta = mod(teta, 2 * pi) - pi;

% N x L matrices of wrapped phase distances to the kernel centres of each coordinate
dtetaix = mod(teta(ones(length(theta.x), 1), :)' - theta.x(ones(1, N), :) + pi, 2 * pi) - pi;
dtetaiy = mod(teta(ones(length(theta.y), 1), :)' - theta.y(ones(1, N), :) + pi, 2 * pi) - pi;
dtetaiz = mod(teta(ones(length(theta.z), 1), :)' - theta.z(ones(1, N), :) + pi, 2 * pi) - pi;

% Gaussian sums of each coordinate
X = sum(alpha.x(ones(1, N), :) .* exp(-dtetaix .^ 2 ./ (2 * b.x(ones(1, N), :) .^ 2)), 2);
Y = sum(alpha.y(ones(1, N), :) .* exp(-dtetaiy .^ 2 ./ (2 * b.y(ones(1, N), :) .^ 2)), 2);
Z = sum(alpha.z(ones(1, N), :) .* exp(-dtetaiz .^ 2 ./ (2 * b.z(ones(1, N), :) .^ 2)), 2);

vcg.x = X';
vcg.y = Y';
vcg.z = Z';
