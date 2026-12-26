function [ecg, phi] = ecg_gen_stochastic(N, fs, varargin)
% ecg_gen_stochastic - Synthetic single-channel ECG with beat-wise stochastic deviations.
%
%   Generates an ECG with the single-channel dynamical model of McSharry et
%   al. (2003), in which each ECG wave is a Gaussian kernel in the cardiac
%   phase domain, and randomizes the model from beat to beat (Clifford et
%   al., 2010). The phase advances at the angular frequency w = 2*pi*f and
%   the ECG is obtained by forward-Euler integration of the time derivative
%   of the Gaussian mixture:
%       phi(n+1) = phi(n) + w * dt,
%       ecg(n+1) = ecg(n) - dt * sum_k w * alpha_k / b_k^2 * d_k
%                                  * exp(-d_k^2 / (2 * b_k^2)),
%       d_k = mod(phi(n) - theta_k + pi, 2*pi) - pi,
%   with dt = 1/fs; the first sample is the Gaussian mixture itself. Each
%   time the phase passes +pi (start of a new beat), it is wrapped to -pi
%   and the beat parameters are drawn again: every alpha_k, b_k and theta_k
%   and the heart rate f are multiplied by independent factors uniform in
%   1 +/- delta/2. The output is a single-channel ECG with realistic
%   beat-to-beat variability in RR interval and morphology, e.g. for
%   testing R-peak detectors, ECG denoising or beat averaging.
%
% Syntax:
%   [ecg, phi] = ecg_gen_stochastic(N, fs, params)
%   [ecg, phi] = ecg_gen_stochastic(N, fs, f, f_deviations, alpha, delta_alpha, b, delta_b, theta, delta_theta, theta0)
%
% Inputs:
%   N: Number of samples.
%   fs: Sampling frequency in Hz.
%   params: Structure with the fields below (or pass them as separate
%       inputs, second syntax):
%       f: Mean heart rate in Hz (BPM/60).
%       f_deviations: Beat-wise heart rate deviation, as a fraction of f
%           (the rate of each beat is f times a factor uniform in
%           1 +/- f_deviations/2, clipped at 0).
%       alpha: Amplitudes of the L Gaussian kernels (vector, signal units).
%       delta_alpha: Beat-wise amplitude deviation, as a fraction (factor
%           uniform in 1 +/- delta_alpha/2).
%       b: Widths of the Gaussian kernels (vector of length L, STD in
%           radians).
%       delta_b: Beat-wise width deviation, as a fraction (factor uniform in
%           1 +/- delta_b/2, clipped at 0).
%       theta: Centers of the Gaussian kernels (vector of length L, radians).
%       delta_theta: Beat-wise center deviation, as a fraction (factor
%           uniform in 1 +/- delta_theta/2).
%       theta0: Initial phase in radians.
%
% Outputs:
%   ecg: Synthetic ECG (1 x N; units of alpha).
%   phi: Cardiac phase in radians, wrapped to (-pi, pi] (1 x N).
%
% Notes:
%   - The first beat uses the nominal parameters; random deviations start
%     at the first phase wrap.
%   - The center deviations are relative to theta_k, so a kernel at
%     theta_k = 0 (e.g. the R-wave) is never shifted.
%   - The ECG is integrated from its derivative, without the baseline
%     restoring term of the McSharry model: the waveform is continuous
%     across the beat boundaries, and the baseline is not pulled back to
%     zero, so integration errors and any kernel mass left at +-pi when the
%     parameters change accumulate slowly (negligible for kernels away from
%     +-pi and fs of a few hundred Hz or more).
%   - alpha, b and theta may be row or column vectors.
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
%   2023: Renamed from the deprecated version SingleChannelECGGeneratorStochastic.
%   2026: alpha, b and theta are accepted in any orientation (column vectors
%       failed at the first phase wrap)
%   2026 (v5.1.0): The first sample is the Gaussian mixture at the initial
%       phase also for N = 1 (it was assigned inside the integration loop,
%       which does not run for N = 1, and was returned as 0).
%
% Authors:
%   Reza Sameni, 2022-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin == 3 && isstruct(varargin{1})
    params = varargin{1};
    f = params.f;
    f_deviations = params.f_deviations;
    alpha = params.alpha;
    delta_alpha = params.delta_alpha;
    b = params.b;
    delta_b = params.delta_b;
    theta = params.theta;
    delta_theta = params.delta_theta;
    theta0 = params.theta0;
elseif nargin == 11
    f = varargin{1};
    f_deviations = varargin{2};
    alpha = varargin{3};
    delta_alpha = varargin{4};
    b = varargin{5};
    delta_b = varargin{6};
    theta = varargin{7};
    delta_theta = varargin{8};
    theta0 = varargin{9};
else
    error('Incorrect number of inputs');
end

% Kernel parameters as row vectors (any input orientation)
alpha = alpha(:)';
b = b(:)';
theta = theta(:)';

w = 2 * pi * f; % angular frequency of the current beat (rad/s)
dt = 1 / fs;

phi = zeros(1, N);
ecg = zeros(1, N);

% The first beat uses the nominal kernel parameters
phi(1) = theta0;
d_alpha = alpha;
d_theta = theta;
d_b = b;
n_gmm = length(alpha);
% Initial value: the Gaussian mixture at the initial phase
ecg(1) = sum(d_alpha .* exp(-(mod(theta0 - d_theta + pi, 2 * pi) - pi) .^ 2 ./ (2 * d_b .^ 2)));
% Forward-Euler integration of the phase and of the derivative of the Gaussian mixture
for i = 1 : N - 1
    % Wrapped phase distances to the kernel centers
    dtetai = mod(phi(i) - d_theta + pi, 2 * pi) - pi;

    % d(ecg)/dt = -sum_k w * alpha_k / b_k^2 * d_k * exp(-d_k^2 / (2 b_k^2))
    ecg(i + 1) = ecg(i) - dt * sum(w * d_alpha ./ (d_b .^ 2) .* dtetai .* exp(-dtetai .^ 2 ./ (2 * d_b .^ 2)));

    phi(i + 1) = phi(i) + w * dt;

    % New beat: wrap the phase and draw the parameters of the next beat
    % (multiplicative factors uniform in 1 +/- delta/2; widths and rate clipped at 0)
    if phi(i + 1) > pi
        phi(i + 1) = phi(i + 1) - 2 * pi;
        d_alpha = alpha .* (1 + (rand(1, n_gmm) - 0.5) * delta_alpha);
        d_theta = theta .* (1 + (rand(1, n_gmm) - 0.5) * delta_theta);
        d_b = b .* max(0, (1 + (rand(1, n_gmm) - 0.5) * delta_b));
        w = 2 * pi * f * max(0, (1 + (rand - 0.5) * f_deviations));
    end
end
