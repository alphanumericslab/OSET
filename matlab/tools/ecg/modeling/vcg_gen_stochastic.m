function [vcg, phi]= vcg_gen_stochastic(N, fs, f, f_deviations, alpha, delta_alpha, b, delta_b, theta, delta_theta, teta0)
% vcg_gen_stochastic - Synthetic cardiac dipole/VCG with beat-wise stochastic deviations.
%
%   The cardiac dipole (the vectorcardiogram, VCG) is modeled as in
%   Sameni et al. (2007), the three-dimensional extension of the dynamical
%   ECG model of McSharry et al. (2003): each coordinate c = x, y, z is a
%   sum of Gaussian kernels in the cardiac phase. As in
%   vcg_gen_state_space, the phase advances at the angular frequency w and
%   every coordinate is obtained by forward-Euler integration of the time
%   derivative of its Gaussian sum (dt = 1/fs):
%       c(n+1) = c(n) - dt * sum_k w * alpha_k^c / (b_k^c)^2 * d_k^c(n)
%                         * exp(-d_k^c(n)^2 / (2 * (b_k^c)^2)),
%       d_k^c(n) = mod(phi(n) - theta_k^c + pi, 2*pi) - pi.
%   In addition, each time the phase passes +pi (start of a new beat) it is
%   wrapped to -pi and the beat parameters are drawn again (Clifford et al.,
%   2010): every alpha_k^c, b_k^c and theta_k^c and the heart rate f are
%   multiplied by independent factors uniform in 1 +/- delta/2. The result
%   is a dipole with realistic beat-to-beat variability of RR interval and
%   morphology, e.g. to be projected onto body-surface leads for multichannel
%   ECG simulations.
%
% Syntax:
%   [vcg, phi] = vcg_gen_stochastic(N, fs, f, f_deviations, alpha, delta_alpha, b, delta_b, theta, delta_theta, teta0)
%
% Inputs:
%   N: Number of samples.
%   fs: Sampling frequency in Hz.
%   f: Mean heart rate in Hz (BPM/60).
%   f_deviations: Beat-wise heart rate deviation, as a fraction of f (the
%       rate of each beat is f times a factor uniform in
%       1 +/- f_deviations/2, clipped at 0).
%   alpha: Structure with fields x, y and z: amplitudes of the Gaussian
%       kernels of each dipole/VCG coordinate (vectors, any orientation,
%       signal units).
%   delta_alpha: Beat-wise amplitude deviation, as a fraction (factor
%       uniform in 1 +/- delta_alpha/2).
%   b: Structure with fields x, y and z: widths of the kernels (vectors of
%       the same lengths as alpha, STD in radians).
%   delta_b: Beat-wise width deviation, as a fraction (factor uniform in
%       1 +/- delta_b/2, clipped at 0).
%   theta: Structure with fields x, y and z: centers of the kernels
%       (vectors of the same lengths as alpha, radians).
%   delta_theta: Beat-wise center deviation, as a fraction (factor uniform
%       in 1 +/- delta_theta/2).
%   teta0: Initial phase in radians.
%
% Outputs:
%   vcg: Structure with fields x, y and z, the dipole/VCG coordinates
%       (1 x N row vectors; units of alpha).
%   phi: Cardiac phase in radians, wrapped to (-pi, pi] (1 x N row vector).
%
% Notes:
%   - The first beat uses the nominal parameters; random deviations start
%     at the first phase wrap.
%   - The factors are drawn independently for every kernel of every
%     coordinate, so the three coordinates vary independently from beat to
%     beat; the center deviations are relative to theta_k^c, so kernels at
%     theta = 0 are never shifted.
%   - The integration has no baseline restoring term: integration errors
%     and any kernel mass left at +-pi when the parameters change are not
%     pulled back and can accumulate slowly over beats.
%   - Random numbers come from rand; set rng beforehand for reproducible
%     output.
%
% References:
%   - Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector
%     model for generating abnormal electrocardiographic rhythms. Physiological
%     Measurement, 31(5), 595-609. https://doi.org/10.1088/0967-3334/31/5/001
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
%   2022: First release.
%   2023: Renamed from the deprecated version DipoleGeneratorStochastic.
%   2026: The kernel parameter vectors are accepted in any orientation
%       (column vectors failed at the first beat wrap)
%   2026 (v5.1.0): The first sample is the Gaussian sum at the initial phase
%       also for N = 1 (it was assigned inside the integration loop, which
%       does not run for N = 1, and was returned as 0).
%
% Authors:
%   Reza Sameni, 2006-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Kernel parameters of each coordinate as row vectors (any input orientation)
for c = 'xyz'
    alpha.(c) = alpha.(c)(:)';
    b.(c) = b.(c)(:)';
    theta.(c) = theta.(c)(:)';
end

w = 2*pi*f; % angular frequency of the current beat (rad/s)
dt = 1/fs;

phi = zeros(1,N);
X = zeros(1,N);
Y = zeros(1,N);
Z = zeros(1,N);

% The first beat uses the nominal kernel parameters
phi(1) = teta0;
d_alphai.x = alpha.x;
d_alphai.y = alpha.y;
d_alphai.z = alpha.z;

d_tetai.x = theta.x;
d_tetai.y = theta.y;
d_tetai.z = theta.z;

d_bi.x = b.x;
d_bi.y = b.y;
d_bi.z = b.z;

% Initial values: the Gaussian sums at the initial phase
X(1) = sum(d_alphai.x .* exp(-(mod(phi(1) - d_tetai.x + pi , 2*pi) - pi) .^2 ./ (2*d_bi.x .^ 2)));
Y(1) = sum(d_alphai.y .* exp(-(mod(phi(1) - d_tetai.y + pi , 2*pi) - pi) .^2 ./ (2*d_bi.y .^ 2)));
Z(1) = sum(d_alphai.z .* exp(-(mod(phi(1) - d_tetai.z + pi , 2*pi) - pi) .^2 ./ (2*d_bi.z .^ 2)));

% Forward-Euler integration of the phase and of the derivatives of the Gaussian sums
for i = 1 : N-1
    % Wrapped phase distances to the kernel centers of each coordinate
    dtetaix = mod(phi(i) - d_tetai.x + pi , 2*pi) - pi;
    dtetaiy = mod(phi(i) - d_tetai.y + pi , 2*pi) - pi;
    dtetaiz = mod(phi(i) - d_tetai.z + pi , 2*pi) - pi;

    % dc/dt = -sum_k w * alpha_k / b_k^2 * d_k * exp(-d_k^2 / (2 b_k^2))
    X(i+1) = X(i) - dt*sum(w * d_alphai.x ./ (d_bi.x .^ 2) .* dtetaix .* exp(-dtetaix .^2 ./ (2* d_bi.x .^ 2)));
    Y(i+1) = Y(i) - dt*sum(w * d_alphai.y ./ (d_bi.y .^ 2) .* dtetaiy .* exp(-dtetaiy .^2 ./ (2* d_bi.y .^ 2)));
    Z(i+1) = Z(i) - dt*sum(w * d_alphai.z ./ (d_bi.z .^ 2) .* dtetaiz .* exp(-dtetaiz .^2 ./ (2* d_bi.z .^ 2)));

    phi(i+1) = phi(i) + w*dt;
    % New beat: wrap the phase and draw the parameters of the next beat
    if phi(i+1) > pi
        phi(i+1) = phi(i+1) - 2*pi;
        
        % Factors uniform in 1 +/- delta/2, independent for every kernel of every coordinate
        d_alphai.x = alpha.x .* (1 + (rand(1, length(alpha.x)) - 0.5) * delta_alpha);
        d_alphai.y = alpha.y .* (1 + (rand(1, length(alpha.y)) - 0.5) * delta_alpha);
        d_alphai.z = alpha.z .* (1 + (rand(1, length(alpha.z)) - 0.5) * delta_alpha);

        d_tetai.x = theta.x .* (1 + (rand(1, length(theta.x)) - 0.5) * delta_theta);
        d_tetai.y = theta.y .* (1 + (rand(1, length(theta.y)) - 0.5) * delta_theta);
        d_tetai.z = theta.z .* (1 + (rand(1, length(theta.z)) - 0.5) * delta_theta);

        d_bi.x = b.x .* max(0, (1 + (rand(1, length(b.x)) - 0.5) * delta_b));
        d_bi.y = b.y .* max(0, (1 + (rand(1, length(b.y)) - 0.5) * delta_b));
        d_bi.z = b.z .* max(0, (1 + (rand(1, length(b.z)) - 0.5) * delta_b));
        
        % Heart rate of the next beat (clipped at 0)
        w = 2 * pi * f * max(0, (1 + (rand - 0.5) * f_deviations));
    end
end

vcg.x = X;
vcg.y = Y;
vcg.z = Z;
