function [output, criterion] = deflation_pica_den_kf(x, Itr, peaks, bins, f0, fs, fitter, innov_wlen_s, r_adapt_wlen_s, X0, P0, gamma, tau)
% deflation_pica_den_kf - Cardiac (e.g. maternal ECG) signal suppression from multichannel recordings
%   by deflation, using periodic component analysis and extended Kalman smoothing.
%
%   Implements the deflation procedure of Sameni et al. (2010) with an
%   extended Kalman smoother (EKS) as the nonlinear denoiser. The baseline
%   wander (lowpass at f0) is removed first and added back at the end. Each
%   iteration then:
%     1. Periodic component analysis (PiCA): A = x(:,T0)*x(:,T1)'/NN and
%        B = x(:,T0)*x(:,T0)'/NN are the covariances between the sample
%        pairs (T0, T1) of equal cardiac phase (one beat apart) and at zero
%        lag, averaged over the NN reference samples T0; the generalized
%        eigenvectors of (A, B) in descending order
%        (gevd_spd) give the components ranked by periodicity, the first
%        one being the most periodic (most cardiac) component s.
%     2. Beat model: the phase-domain mean beat of s is fitted by a sum of
%        Gaussian kernels (amplitude, width, center per kernel),
%        interactively (ecg_beat_fitter_gmm_gui) or automatically.
%     3. Denoising: the EKS of the dynamical ECG model (ecg_den_ekf_smoother,
%        state [phase; amplitude], observations [phase; s]) estimates the
%        cardiac waveform of s.
%     4. Deflation: the estimate is subtracted from s and the data are
%        projected back to the channel space with pinv(W).
%   What remains after Itr iterations is the multichannel data without the
%   cardiac signal of the given R-peaks, e.g. the fetal ECG and noise after
%   maternal ECG suppression in abdominal recordings.
%
%   The noise covariances of the EKS follow the model: the process noise of
%   each kernel amplitude is 10% of the amplitude, the widths and centers
%   0.05 rad, the angular frequency the beat-to-beat standard deviation of
%   the heart rate, and the waveform 3% of the noise level; the phase
%   observation noise is that of a phase quantized to one sample,
%   (w/fs)^2/12, and the amplitude observation noise is the noise level.
%   The noise level is the mean standard deviation of the first 10% of the
%   phase bins of the mean beat (phases from -pi, mid-way between R-peaks:
%   normally the isoelectric TP segment).
%
% Syntax:
%   [output, criterion] = deflation_pica_den_kf(x, Itr, peaks, bins, f0, fs, fitter)
%   [output, criterion] = deflation_pica_den_kf(..., innov_wlen_s, r_adapt_wlen_s)
%   [output, criterion] = deflation_pica_den_kf(..., X0, P0, gamma, tau)
%
% Inputs:
%   x: Multichannel data (channels x samples; any amplitude unit).
%   Itr: Number of deflation iterations.
%   peaks: R-peak impulse train of the cardiac signal to remove (1 x
%       samples; nonzero at the R-peaks).
%   bins: Number of phase bins of the mean beat.
%   f0: Baseline wander cutoff frequency (Hz).
%   fs: Sampling frequency (Hz).
%   fitter: Gaussian kernel fit of the mean beat at each iteration ([]
%       for the default 'gui'): 'gui' (ecg_beat_fitter_gmm_gui, interactive),
%       'auto' (ecg_beat_fitter_gmm_auto_segments), or a structure of
%       ecg_beat_fitter_gmm_gui options, e.g. struct('init_phases', [-1.2
%       -0.25 0 0.25 1.6]): the kernels start at the given phases and are
%       fitted without interaction (unless the structure sets interactive).
%   innov_wlen_s (optional): Innovation monitoring window length of the
%       extended Kalman smoother (s), converted to ceil(innov_wlen_s*fs)
%       samples. Default ([]): 0.5 s (the value of the original
%       PeriodicDeflDecompositionKF). It only sets the innovation monitoring
%       output of ecg_den_ekf_smoother, which is not used here, so it does
%       not change the outputs.
%   r_adapt_wlen_s (optional): Observation covariance adaptation window
%       length of the extended Kalman smoother (s), converted to
%       ceil(r_adapt_wlen_s*fs) samples. Default ([]): 0.5 s (the original
%       value). It changes the outputs only with observation covariance
%       adaptation (gamma < 1).
%   X0 (optional): Initial state [phase; amplitude] of the extended Kalman
%       smoother at every iteration (2 elements). Default ([]): [-pi; 0].
%   P0 (optional): Initial state covariance of the extended Kalman smoother
%       at every iteration (2 x 2). Default ([]): diag([(2*pi)^2,
%       (10*max(abs(s)))^2]) for the component s of the iteration: a phase
%       standard deviation of 2*pi and an amplitude standard deviation of
%       10 times the component's peak, so the first samples set the state.
%       The component s is normalized to unit mean power over the reference
%       samples (w'*B*w = 1), so a given P0 is relative to that power
%       (dimensionless amplitude).
%   gamma (optional): Observation covariance adaptation rate of the extended
%       Kalman smoother (dimensionless, 0 < gamma <= 1): the ECG observation
%       noise variance is updated as R(2,2) <- gamma*R(2,2) + (1 - gamma)*
%       (mean squared ECG innovation over the r_adapt_wlen_s window).
%       Default ([]): 1, no adaptation (the original value).
%   tau (optional): Forgetting time of the extended Kalman filter (s; > 0):
%       the forgetting factor exp(-1/(fs*tau)) of ecg_den_ekf_smoother
%       discounts old samples, to follow non-stationary data. Default ([]):
%       no forgetting factor (the original value).
%   The process and observation noise covariances of the smoother are set
%   from the fitted beat model and the heart rate (see above; not inputs).
%
% Outputs:
%   output: Data after the deflation (channels x samples), baseline included
%       (units of x).
%   criterion: Periodicity criterion trace(A)/trace(B) (dimensionless) at each iteration
%       (1 x Itr), computed before the deflation of the iteration.
%
% Requirements:
%   Signal Processing Toolbox (via lp_filter_zero_phase)
%
% Notes:
%   The generalized eigenvalue decomposition regularizes B when it is not
%   positive definite or is nearly singular (see gevd_spd); otherwise the
%   result is that of the Cholesky-based eig(A, B, 'chol').
%   The signs of the periodic components are deterministic (the entry of
%   largest magnitude of each row of W is positive; gevd_spd with fix_signs
%   = true), so that MATLAB and Python denoise the same components.
%
% Example:
%   % Maternal ECG suppression with an automatic beat fit and the default
%   % smoother settings (no observation covariance adaptation):
%   output = deflation_pica_den_kf(x, 2, peaks, 250, 0.7, fs, 'auto');
%   % The same with the ECG observation noise adapted over 3 s windows at
%   % the rate gamma = 0.9:
%   output = deflation_pica_den_kf(x, 2, peaks, 250, 0.7, fs, 'auto', 0.5, 3, [], [], 0.9);
%
% References:
%   Sameni, Reza, Christian Jutten, and Mohammad B. Shamsollahi. "A deflation
%   procedure for subspace decomposition." IEEE Transactions on Signal
%   Processing 58, no. 4 (2010): 2363-2374, doi:10.1109/TSP.2009.2037353.
%   Sameni, Reza, Christian Jutten, and Mohammad B. Shamsollahi.
%   "Multichannel electrocardiogram decomposition using periodic component
%   analysis." IEEE Transactions on Biomedical Engineering 55, no. 8 (2008):
%   1935-1940, doi:10.1109/TBME.2008.919714.
%   Sameni, Reza, Mohammad B. Shamsollahi, Christian Jutten, and Gari D.
%   Clifford. "A nonlinear Bayesian filtering framework for ECG denoising."
%   IEEE Transactions on Biomedical Engineering 54, no. 12 (2007): 2172-2185,
%   doi:10.1109/TBME.2007.897817.
%
% Revision History:
%   2019: First release (PeriodicDeflDecompositionKF).
%   2026: Renamed deflation_pica_den_kf and moved to bss/deflation; the
%       deprecated PeriodicDeflDecompositionKF calls it with 0.5 s windows.
%       New fitter input ([] for 'gui'): automatic fit ('auto') or
%       non-interactive fit from ecg_beat_fitter_gmm_gui options. The
%       smoother windows are required inputs in seconds (innov_wlen_s,
%       r_adapt_wlen_s; were fixed at 0.5 s). Optional initial state X0 and
%       covariance P0 (defaults unchanged). An error is raised when the
%       number of Gaussian kernel parameters is not a multiple of 3. Shared
%       generalized eigenvalue decomposition gevd_spd (B regularized when it
%       is not positive definite; results unchanged otherwise).
%   2026: Deterministic signs of the periodic components (the entry of
%       largest magnitude of each row of W is positive), so that MATLAB and
%       Python give identical results.
%   2026: A and B are averages over the reference samples (they were the
%       sums), as in pica: the periodic components have unit mean power
%       whatever the record length; outputs unchanged with the default P0
%   2026: The smoother windows innov_wlen_s and r_adapt_wlen_s are optional
%       (default 0.5 s, the original values); new optional inputs gamma
%       (observation covariance adaptation rate, default 1) and tau
%       (forgetting time in s, default [], none) of the extended Kalman
%       smoother, so that the adaptation window can take effect. Default
%       outputs unchanged.
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2019-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Optional smoother windows (s), adaptation rate, forgetting time (s) and
% initial conditions
if nargin < 8 || isempty(innov_wlen_s)
    innov_wlen_s = 0.5; % original PeriodicDeflDecompositionKF value (s)
end
if nargin < 9 || isempty(r_adapt_wlen_s)
    r_adapt_wlen_s = 0.5; % original PeriodicDeflDecompositionKF value (s)
end
if nargin < 12 || isempty(gamma)
    gamma = 1; % no observation covariance adaptation
elseif ~isscalar(gamma) || ~(gamma > 0 && gamma <= 1)
    error('deflation_pica_den_kf:gamma', 'gamma should be a scalar in (0, 1]');
end
if nargin < 13 || isempty(tau)
    tau = []; % no forgetting factor
elseif ~isscalar(tau) || ~(tau > 0)
    error('deflation_pica_den_kf:tau', 'tau (the forgetting time, in seconds) should be a positive scalar');
end
if nargin < 7 || isempty(fitter)
    fitter = 'gui';
end
if nargin < 10 || isempty(X0)
    X0 = [];
elseif numel(X0) ~= 2
    error('deflation_pica_den_kf:X0', 'X0 should be a vector of length 2');
else
    X0 = X0(:);
end
if nargin < 11 || isempty(P0)
    P0 = [];
elseif ~isequal(size(P0), [2 2])
    error('deflation_pica_den_kf:P0', 'P0 should be a 2 x 2 matrix');
end
% The user's X0 and P0 are kept apart: the default P0 depends on the
% component of each iteration.
X0_user = X0;
P0_user = P0;

% Cardiac phase in (-pi, pi] and the sample pairs one beat apart at equal
% phase, both from the R-peaks (fixed over the iterations)
phase = phase_calculator(peaks);  % ECG phase
[T0, T1] = synchronous_phase_samples(peaks); % samples of equal phase

% Baseline wander removal (added back at the end)
bl = lp_filter_zero_phase(x, f0/fs);
x = x - bl;

criterion = zeros(1, Itr);
for i = 1 : Itr
    % Periodic component analysis: phase-matched lagged covariance A versus
    % zero-lag covariance B; the first row of W extracts the most periodic
    % (cardiac) component
    % (averages over the reference samples)
    A = x(:, T0) * x(:, T1)' / max(numel(T0), 1);
    B = x(:, T0) * x(:, T0)' / max(numel(T0), 1);
    A = (A + A')/2;
    B = (B + B')/2;
    criterion(i) = trace(A)/trace(B);
    W = gevd_spd(A, B, true); % generalized eigenvalue decomposition (B regularized if needed), descending eigenvalues, deterministic signs
    x = W*x;

    % Gaussian kernel model of the phase-domain mean beat of the component
    s = x(1, :);
    [ECGmean, ECGsd, meanphase] = avg_beat_calculator_phase_domain(s, phase, bins, 1);
    if isstruct(fitter) % options of ecg_beat_fitter_gmm_gui (non-interactive by default)
        opts = fitter;
        if ~isfield(opts, 'interactive'), opts.interactive = false; end
        OptimumParams = ecg_beat_fitter_gmm_gui(ECGmean, ECGsd, meanphase, '', '', opts);
    else
        switch fitter
            case 'gui'
                OptimumParams = ecg_beat_fitter_gmm_gui(ECGmean, ECGsd, meanphase, '');
            case 'auto'
                OptimumParams = ecg_beat_fitter_gmm_auto_segments(ECGmean, meanphase);
            otherwise
                error('Unknown fitter ''%s'' (use ''gui'', ''auto'' or an options structure).', fitter);
        end
    end

    % Extended Kalman smoother of the component with the fitted beat model
    if mod(length(OptimumParams), 3) ~= 0 % (amplitude, width, center) per kernel
        error('deflation_pica_den_kf:kernels', 'the Gaussian kernel parameters must come in triplets (amplitude, width, center)');
    end
    N = length(OptimumParams)/3;    % number of Gaussian kernels
    JJ = find(peaks);
    fm = fs./diff(JJ);              % heart rate
    w = mean(2*pi*fm);              % average heart rate (rad/s)
    wsd = std(2*pi*fm, 1);          % heart rate standard deviation (rad/s)
    y = [phase ; s];
    if isempty(X0_user)
        X0 = [-pi 0]';
    else
        X0 = X0_user;
    end
    if isempty(P0_user)
        P0 = [(2*pi)^2 0 ; 0 (10*max(abs(s))).^2];
    else
        P0 = P0_user;
    end
    % Process noise: 10% of the kernel amplitudes, 0.05 rad for the widths
    % and centers, the heart rate variability, 3% of the noise level for the
    % waveform. Observation noise: phase quantized to one sample, noise
    % level of the first 10% of the phase bins (TP segment).
    Q = diag([(.1*OptimumParams(1 : N)).^2 (.05*ones(1, N)).^2 (.05*ones(1, N)).^2 (wsd)^2, (.03*mean(ECGsd(1 : round(length(ECGsd)/10))))^2]);
    R = [(w/fs).^2/12 0 ; 0 (mean(ECGsd(1 : round(length(ECGsd)/10)))).^2];
    % The process noise means carry the beat model parameters and the mean
    % angular frequency (the model of ecg_den_ekf_smoother)
    Wmean = [OptimumParams w 0]';
    Vmean = [0 0]';
    Inits = [OptimumParams w fs];
    [~, ~, Xeks] = ecg_den_ekf_smoother(y, X0, P0, Q, R, Wmean, Vmean, Inits, innov_wlen_s, tau, gamma, r_adapt_wlen_s, 0);

    % Deflation: subtract the cardiac estimate and project back
    x(1, :) = s - Xeks(2, :);
    x = pinv(W)*x;
end

% Restore the baseline wander
output = x + bl;
end
