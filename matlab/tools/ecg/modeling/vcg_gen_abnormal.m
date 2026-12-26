function [vcg, phi]= vcg_gen_abnormal(N,fs,f,alpha,b,theta,theta0,STM,S0)
% vcg_gen_abnormal - Synthetic cardiac dipole/VCG with beat types switched by a Markov chain.
%
%   Generates a cardiac dipole (vectorcardiogram, VCG) in which each beat
%   belongs to one of several beat types (states), e.g. normal beats and
%   ectopic beats, following the abnormal-rhythm model of Clifford et al.
%   (2010). Each beat type has its own sum of Gaussian dipole model (Sameni
%   et al., 2007, after McSharry et al., 2003): coordinate c = x, y, z of
%   state s is a sum of Gaussian kernels in the cardiac phase with
%   parameters alpha(s).c, b(s).c and theta(s).c. The phase advances at the
%   constant angular frequency w = 2*pi*f, and each coordinate is obtained
%   by forward-Euler integration (dt = 1/fs) of the time derivative of the
%   Gaussian sum of the current state, as in vcg_gen_state_space:
%       c(n+1) = c(n) - dt * sum_k w * alpha_k / b_k^2 * d_k(n)
%                         * exp(-d_k(n)^2 / (2 * b_k^2)),
%       d_k(n) = mod(phi(n) - theta_k + pi, 2*pi) - pi.
%   Each time the phase passes +pi (start of a new beat), the next state is
%   drawn from the state transition matrix STM with
%   markov_model_next_state_gen, so the sequence of beat types is a
%   first-order Markov chain. Typical use: test signals with occasional
%   abnormal beats for beat classification and arrhythmia analysis, after
%   projection onto body-surface leads.
%
% Syntax:
%   [vcg, phi] = vcg_gen_abnormal(N, fs, f, alpha, b, theta, theta0, STM, S0)
%
% Inputs:
%   N: Number of samples.
%   fs: Sampling frequency in Hz.
%   f: Heart rate in Hz (BPM/60), the same for all beat types.
%   alpha: Struct array with one element per state; alpha(s) has fields x,
%       y and z: amplitudes of the Gaussian kernels of each dipole/VCG
%       coordinate in state s (vectors, signal units).
%   b: Struct array of the kernel widths, as alpha (STD in radians).
%   theta: Struct array of the kernel centers, as alpha (radians).
%   theta0: Initial phase in radians (scalar).
%   STM: State transition matrix (number of states x number of states),
%       where STM(i,j) is the probability of going from state i to state j
%       at the next beat; each row sums to 1.
%   S0: Initial state (index into alpha, b and theta).
%
% Outputs:
%   vcg: Structure with fields x, y and z, the dipole/VCG coordinates
%       (1 x N row vectors; units of alpha).
%   phi: Cardiac phase in radians, wrapped to (-pi, pi] (1 x N row vector).
%
% Notes:
%   - STM is usually asymmetric, e.g. a high probability of staying in the
%     normal state and of returning to it after an abnormal beat.
%   - The state is updated at the sample where the phase wraps, so the new
%     beat type applies from that sample; the first beat uses S0 (when
%     theta0 is within one step of +pi, only its first sample does).
%   - Because the coordinates are integrated, the dipole is continuous at
%     the switch between beat types; the integration has no baseline
%     restoring term, so any kernel mass left at +-pi at a switch
%     accumulates as a baseline offset.
%   - Random numbers come from rand (in markov_model_next_state_gen); set
%     rng beforehand for reproducible output.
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
%   2008: First release.
%   2023: Renamed from the deprecated version DipoleGeneratorAbnormal.
%   2026 (v5.1.0): The first sample is the Gaussian sum of the initial beat
%       type S0 at the initial phase, also for N = 1 (it was assigned
%       inside the integration loop, which does not run for N = 1, and was
%       returned as 0; when the phase wrapped at the very first step it
%       used the next beat type). The kernel vectors are accepted as rows
%       or columns, also mixed (mixed orientations gave a size error).
%
% Authors:
%   Reza Sameni, 2008-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

w = 2*pi*f; % angular frequency (rad/s)
dt = 1/fs;

phi = zeros(1,N);
X = zeros(1,N);
Y = zeros(1,N);
Z = zeros(1,N);

phi(1) = theta0;
state = S0;

% Kernel parameters as row vectors (any input orientation)
for s = 1 : numel(alpha)
    for c = 'xyz'
        alpha(s).(c) = alpha(s).(c)(:)';
        b(s).(c) = b(s).(c)(:)';
        theta(s).(c) = theta(s).(c)(:)';
    end
end

% Initial values: the Gaussian sums of the initial beat type at the initial phase
X(1) = sum(alpha(state).x .* exp(-(mod(theta0 - theta(state).x + pi, 2*pi) - pi) .^2 ./ (2*b(state).x .^ 2)));
Y(1) = sum(alpha(state).y .* exp(-(mod(theta0 - theta(state).y + pi, 2*pi) - pi) .^2 ./ (2*b(state).y .^ 2)));
Z(1) = sum(alpha(state).z .* exp(-(mod(theta0 - theta(state).z + pi, 2*pi) - pi) .^2 ./ (2*b(state).z .^ 2)));
% Forward-Euler integration of the phase and of the derivatives of the Gaussian sums
for i = 1:N-1
    phi(i+1) = phi(i) + w*dt;

    % New beat: wrap the phase and draw the beat type of the next beat
    if phi(i+1) > pi
        phi(i+1) = phi(i+1) - 2*pi;

        state = markov_model_next_state_gen(STM, state);

    end

    % Wrapped phase distances to the kernel centers of the current beat type
    dtetaix = mod(phi(i) - theta(state).x + pi , 2*pi) - pi;
    dtetaiy = mod(phi(i) - theta(state).y + pi , 2*pi) - pi;
    dtetaiz = mod(phi(i) - theta(state).z + pi , 2*pi) - pi;

    % dc/dt = -sum_k w * alpha_k / b_k^2 * d_k * exp(-d_k^2 / (2 b_k^2))
    X(i+1) = X(i) - dt*sum(w*alpha(state).x ./ (b(state).x .^ 2) .* dtetaix .* exp(-dtetaix .^2 ./ (2* b(state).x .^ 2)));
    Y(i+1) = Y(i) - dt*sum(w*alpha(state).y ./ (b(state).y .^ 2) .* dtetaiy .* exp(-dtetaiy .^2 ./ (2* b(state).y .^ 2)));
    Z(i+1) = Z(i) - dt*sum(w*alpha(state).z ./ (b(state).z .^ 2) .* dtetaiz .* exp(-dtetaiz .^2 ./ (2* b(state).z .^ 2)));

end

vcg.x = X;
vcg.y = Y;
vcg.z = Z;

end
