function [Xhat,Phat,X,PSmoothed,a] = ecg_den_ekf_smoother(Y,X0,P0,Q,R0,Wmean,Vmean,Inits,innov_wlen_s,tau,gamma,r_adapt_wlen_s,varargin)
% ecg_den_ekf_smoother - ECG denoising with the extended Kalman filter (EKF) and smoother (EKS) of
%   the phase-domain sum-of-Gaussians ECG dynamical model.
%
%   The ECG is modeled as a two-state nonlinear dynamical system. The
%   state is [theta; z]: the cardiac phase theta (rad, in [-pi, pi]) and
%   the ECG amplitude z. Between samples (dt = 1/fs) the phase rotates at
%   the angular heart rate w, theta(k+1) = theta(k) + w*dt (wrapped to
%   [-pi, pi]), and the amplitude follows the derivative of a sum of L
%   Gaussian kernels in the phase domain,
%     z(k+1) = z(k) - dt * sum_i w*alpha_i/b_i^2 * dtheta_i * exp(-dtheta_i^2/(2*b_i^2)) + eta,
%   with dtheta_i = mod(theta(k) - theta_i + pi, 2*pi) - pi and kernel amplitudes
%   alpha_i, widths b_i and centers theta_i (e.g. from
%   ecg_beat_fitter_gmm_gui or ecg_beat_fitter_gmm_auto). The kernel
%   parameters, w and the additive amplitude term eta are the 3L+2
%   process noises (W, mean Wmean, covariance Q), so beat-to-beat
%   morphology and rate variations are absorbed by the filter. Both state
%   variables are observed in additive noise (V, mean Vmean, covariance
%   R): the phase, built from the R-peaks (e.g. with phase_calculator),
%   and the noisy ECG.
%
%   At each sample the EKF linearizes the model around the current
%   estimate and updates the state with the two observations one at a
%   time (sequential scalar updates, Joseph-form covariance). An optional
%   forgetting factor exp(-dt/tau) inflates the covariance to follow
%   non-stationary data. The ECG observation noise variance can adapt to
%   the squared ECG innovations of a sliding window (rate gamma), which
%   lets the filter track changing noise levels. The EKS is the
%   Rauch-Tung-Striebel smoother run backward over the EKF results; its
%   amplitude estimate (Xeks(2,:)) is usually the denoised ECG of choice.
%
% Syntax:
%   [Xekf, Pekf, Xeks, Peks, a] = ecg_den_ekf_smoother(Y, X0, P0, Q, R, Wmean, Vmean, Inits, innov_wlen_s, tau, gamma, r_adapt_wlen_s)
%   [Xekf, Pekf, Xeks, Peks, a] = ecg_den_ekf_smoother(..., flag)
%
% Inputs:
%   Y: Observations, 2 x N: phase in rad (row 1) and noisy ECG (row 2; any
%       amplitude unit, called the ECG unit below).
%   X0: Initial state vector [theta; z] (2 x 1 or 1 x 2): phase (rad) and ECG
%       (ECG unit).
%   P0: Covariance matrix of the initial state (2 x 2; diagonal in rad^2 and
%       ECG unit^2).
%   Q: Covariance matrix of the process noise (3L+2 x 3L+2), in the order
%       [alpha_1..L, b_1..L, theta_1..L, w, eta] (alpha and eta: ECG unit^2;
%       b and theta: rad^2; w: (rad/s)^2).
%   R: Covariance matrix of the observation noise (2 x 2; diagonal in rad^2
%       and ECG unit^2); R(2,2) is the initial ECG noise variance when adapted.
%   Wmean: Mean process noise vector (3L+2 x 1), same order as Q (units of
%       the square roots of the diagonal of Q).
%   Vmean: Mean observation noise vector (2 x 1; rad and ECG unit).
%   Inits: Model parameters [alpha_1..L, b_1..L, theta_1..L, w, fs]: kernel
%       amplitudes (ECG unit), widths (rad) and centers (rad), angular heart
%       rate (rad/s) and sampling frequency (Hz).
%   innov_wlen_s: Innovation monitoring window length (s; required),
%       converted to ceil(innov_wlen_s*fs) samples with fs = Inits(end); 0
%       monitors the last sample only.
%   tau: Forgetting time of the filter (s); [] for no forgetting factor.
%   gamma: Observation covariance adaptation rate, 0 < gamma <= 1 (1: no
%       adaptation): R(2,2) <- gamma*R(2,2) + (1-gamma)*(mean squared ECG
%       innovation of the adaptation window).
%   r_adapt_wlen_s: Observation covariance adaptation window length (s;
%       required), converted to ceil(r_adapt_wlen_s*fs) samples with
%       fs = Inits(end); 0 adapts to the last sample only.
%   flag (optional): 1 shows a progress bar, 0 (default) does not.
%
% Outputs:
%   Xekf: EKF state estimates (2 x N): phase (row 1, rad) and denoised ECG
%       (row 2, units of Y(2,:)).
%   Pekf: EKF state covariance matrices (2 x 2 x N; units of P0).
%   Xeks: EKS state estimates (2 x N): phase (row 1, rad) and denoised ECG
%       (row 2, units of Y(2,:)).
%   Peks: EKS state covariance matrices (2 x 2 x N; units of P0).
%   a: Innovation consistency measure (2 x N, dimensionless): the moving
%       average, over the innovation monitoring window (innov_wlen_s), of
%       the normalized innovation squared (NIS) of each observation row:
%       its squared innovation (observation minus prediction, before the
%       row's own update) divided by its predicted variance (the
%       denominator of the Kalman gain, C*P*C' + alpha*R(j,j)). Each row's
%       expected value is 1 when the filter is consistent.
%       a(1,:), phase consistency: above 1 when the heart rate changes
%       faster than the phase model (w) and Q allow, or at R-peak detection
%       errors. The phase innovation is at most pi (and 0 at the beat
%       boundaries), because of the phase wrap reset (see Notes).
%       a(2,:), ECG model consistency: above 1 when the beat morphology
%       departs from the Gaussian kernel model or R(2,2) is underestimated.
%
% Notes:
%   - A Q or R of zero (all entries) gives a warning (not an error): with
%     Q = 0 the states evolve deterministically and the measurements only
%     correct the initial uncertainty P0 (the gain tends to zero, unless the
%     model is unstable); with R = 0 the measurements are taken as exact. A
%     partly zero Q (e.g. fixed kernel parameters) does not warn, and the
%     adapted R may become zero internally without a warning.
%   - When the predicted and observed phases differ by more than pi (a
%     wrap at the beat boundary), the predicted phase is reset to the
%     observed one.
%
% Example:
%   % 0.5 s innovation monitoring and 3 s observation covariance adaptation
%   % windows, adaptation rate 0.95, no forgetting factor:
%   [~, ~, Xeks] = ecg_den_ekf_smoother(Y, X0, P0, Q, R, Wmean, Vmean, Inits, 0.5, [], 0.95, 3);
%   ecg_denoised = Xeks(2, :);
%
% References:
%   R. Sameni, M. B. Shamsollahi, C. Jutten, and G. D. Clifford, "A
%   nonlinear Bayesian filtering framework for ECG denoising," IEEE
%   Transactions on Biomedical Engineering, 54(12), 2172-2185, 2007, doi:10.1109/TBME.2007.897817.
%
%   McSharry, P. E., Clifford, G. D., Tarassenko, L., and Smith, L. A.
%   (2003). A dynamical model for generating synthetic electrocardiogram
%   signals. IEEE Transactions on Biomedical Engineering, 50(3), 289-294,
%   doi:10.1109/TBME.2003.808805.
%
%   Y. Bar-Shalom, X. R. Li, and T. Kirubarajan, Estimation with
%   Applications to Tracking and Navigation, Wiley, 2001 (normalized
%   innovation squared consistency test).
%
% Revision History:
%   2006: First release (EKSmoother).
%   2026: Renamed from EKSmoother (EKSmoother remains as a deprecated
%       wrapper that converts its sample counts to seconds). The
%       observations are documented as 2 x N. The window lengths are
%       required inputs in seconds (innov_wlen_s, r_adapt_wlen_s; were
%       VarWinlen1 and VarWinlen2 in samples). The ECG observation noise
%       adaptation uses the ECG innovations of the whole adaptation window
%       (it averaged one column of the memory). Warning when Q or R is zero.
%   2026: The innovation consistency measure a is the normalized
%       innovation squared of each row. The 2006 normalization was wrong:
%       row 1 divided the post-update phase residual by the ECG innovation
%       variance, and row 2 used the prior covariance without the
%       forgetting factor. The estimates are unchanged.
%   2026: The phase distance to each kernel center is fully wrapped to
%       [-pi, pi) (mod), as in ecg_gen_from_phase; the 2006 rem left it in
%       (-2*pi, 2*pi), so a kernel near +-pi lost its part across the phase
%       wrap in the state equation and its Jacobians.
%   2026 (v5.1.0): Phase distance of the amplitude update taken at theta(k),
%       matching the paper. X0, Wmean and Vmean are accepted as rows or
%       columns (a row X0 gave a size error).
%   2026 (v5.1.1): Help and warning text of a zero Q or R corrected: with Q
%       = 0 the measurements still correct the initial uncertainty P0.
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 9 || isempty(innov_wlen_s)
    error('ecg_den_ekf_smoother:innov_wlen_s', 'innov_wlen_s (the innovation monitoring window length, in seconds) is required');
end
if nargin < 12 || isempty(r_adapt_wlen_s)
    error('ecg_den_ekf_smoother:r_adapt_wlen_s', 'r_adapt_wlen_s (the observation covariance adaptation window length, in seconds) is required');
end
if all(Q(:) == 0)
    warning('ecg_den_ekf_smoother:zeroQ', 'ecg_den_ekf_smoother: Q (process noise) is zero, so the states evolve deterministically and the measurements only correct the initial uncertainty P0 (the gain tends to zero, unless the model is unstable); give Q > 0');
end
if all(R0(:) == 0)
    warning('ecg_den_ekf_smoother:zeroR', 'ecg_den_ekf_smoother: R (observation noise) is zero, so the measurements are taken as exact; give R > 0');
end
% Optional progress bar
plotflag = 0;
if(nargin==13)
    plotflag = varargin{1};
end
if(plotflag==1)
    wtbar = waitbar(0,'Forward filtering in progress. Please wait...');
end
% Store the model parameters in the local functions (persistent variables)
StateProp(Inits);           % Initialize state equation
ObservationProp(Inits);     % Initialize output equation
Linearization(Inits);       % Initialize linearization

X0 = X0(:); % row or column
Wmean = Wmean(:);
Vmean = Vmean(:);
Samples = size(Y, 2);
L = length(X0);
Pminus = P0;
Xminus = X0;
Xbar = zeros(L,Samples);
Pbar = zeros(L,L,Samples);
Xhat = zeros(L,Samples);
Phat = zeros(L,L,Samples);
fs = Inits(end); % the last init is fs
dt = 1/fs;
% Innovation memories (window lengths in samples): mem1 holds the normalized
% squared innovations for the whiteness measure, mem2 the squared
% innovations for the R adaptation (initialized at the given ECG variance)
VarWinlen1 = ceil(innov_wlen_s*fs);
VarWinlen2 = ceil(r_adapt_wlen_s*fs);
mem2 = zeros(size(Y,1),VarWinlen2) + R0(2,2);
mem1 = ones(size(Y,1),VarWinlen1);
a = zeros(L,Samples);
% Forgetting factor: dividing the covariance by alpha < 1 at each step
% discounts old samples with the time constant tau
if(~isempty(tau))
    alpha = exp(-dt/tau);
else
    alpha = 1;
end

R = R0;
% Forward pass: extended Kalman filter
for k = 1 : Samples

    % Phase wrap: at a beat boundary the prediction and the observed phase
    % can lie on opposite sides of +/-pi; reset the prediction to the
    % observation to avoid a 2*pi innovation
    if(abs(Xminus(1)-Y(1,k))>pi)
        Xminus(1) = Y(1,k);
    end

    % Store results
    Xbar(:,k) = Xminus';
    Pbar(:,:,k) = Pminus';

    XX = Xminus;
    PP = Pminus;
    inov = zeros(size(Y,1),1); % innovation of each row before its own update
    S = zeros(size(Y,1),1);    % its predicted variance
    % Sequential scalar measurement updates (phase, then ECG): with a
    % diagonal R and no forgetting factor this equals the joint update, and
    % it avoids a matrix inverse; the forgetting factor alpha is applied at
    % each scalar update
    for jj = 1 : size(Y,1)
        Yminus = ObservationProp(XX,Vmean);
        YY = Yminus(jj);
        [CC,GG] = Linearization(XX,Wmean,1);                                % Linearized observation eq.
        C = CC(jj,:);
        G = GG(jj,:);

        inov(jj) = Y(jj,k)-YY;                                              % Innovation of row jj
        S(jj) = C*PP*C' + alpha*G*R(jj,jj)*G';                              % Its predicted variance
        K = PP*C'/S(jj);                                                    % Kalman gain
        PP   = ( (eye(L)-K*C)*PP*(eye(L)-K*C)' + K*G*R(jj,jj)*G'*K' )/alpha;% Stabilized Kalman cov. matrix
        XX = XX + K*(Y(jj,k)-YY);                                           % A posteriori state estimate
    end
    % Innovation monitoring: normalized innovation squared of each row (its
    % squared innovation divided by its predicted variance, the denominator
    % of the gain)
    mem1 = [inov.^2./S , mem1(:,1:end-1)];
    mem2 = [inov.^2 , mem2(:,1:end-1)];

    a(:,k) = mean(mem1,2);

    % Adapt the ECG observation noise variance toward the windowed mean
    % squared ECG innovation
    R(2,2) = gamma*R(2,2) + (1-gamma)*mean(mem2(2,:)); % ECG row: squared innovations of the last VarWinlen2 samples

    Xplus = XX;
    Pplus = (PP + PP')/2; % enforce symmetry against round-off

    % Time update: propagate the state with the nonlinear model and the
    % covariance with its Jacobians (A w.r.t. the state, F w.r.t. the noise)

    Xminus = StateProp(Xplus,Wmean);                                        % State update
    [A,F] = Linearization(Xplus,Wmean,0);                                   % Linearized equations
    Pminus = A*Pplus*A' + F*Q*F';                                           % Cov. matrix update

    % Store results
    Xhat(:,k) = Xplus';
    Phat(:,:,k) = Pplus';

    if(plotflag==1 && mod(k,Samples/5)==0)
        waitbar(k/Samples,wtbar);
    end
end

if (plotflag == 1)
    waitbar(0,wtbar,'Backward smoothing in progress. Please wait...');
end

% Backward pass: Rauch-Tung-Striebel smoother over the EKF estimates, with
% the state Jacobian evaluated at the filtered estimate
PSmoothed = zeros(size(Phat));
X = zeros(size(Xhat));
PSmoothed(:,:,Samples) = Phat(:,:,Samples);
X(:,Samples) = Xhat(:,Samples);
for k = Samples-1 : -1 : 1
    [A] = Linearization(Xhat(:,k),Wmean,0);
    S = Phat(:,:,k) * A' / Pbar(:,:,k+1); % smoother gain
    X(:,k) = Xhat(:,k) + S * (X(:,k+1) - Xbar(:,k+1));
    PSmoothed(:,:,k) = Phat(:,:,k) - S * (Pbar(:,:,k+1) - PSmoothed(:,:,k+1)) * S';

    if(plotflag==1 && mod(k,Samples/5)==0)
        waitbar(1-k/Samples,wtbar);
    end
end

if (plotflag == 1)
    close(wtbar);
end

function xout = StateProp(x,Wmean)
% StateProp - State equation of the phase-domain ECG model. Called with
% Inits only, it stores the kernel parameters, w and fs in persistent
% variables; called with a state x, it returns the predicted state
% [theta; z] one sample ahead (phase advanced by w*dt and wrapped, amplitude
% advanced by the derivative of the sum of Gaussians). The process noise is
% taken at its mean through the stored parameters (Wmean is not used).

persistent tetai alphai bi fs w dt;

% Check if variables should be initialized
if nargin==1
    % mean of the noise parameters
    % Inits = [alphai bi tetai w fs];
    L = (length(x)-2)/3;
    alphai = x(1:L);
    bi = x(L+1:2*L);
    tetai = x(2*L+1:3*L);
    w = x(3*L+1);
    fs = x(3*L+2);

    dt = 1/fs;
    return
end

xout(1,1) = x(1) + w*dt;                                                    % teta state variable
if(xout(1,1)>pi)
    xout(1,1) = xout(1,1) - 2*pi;
end

% Phase distance to each kernel center, wrapped to [-pi, pi)
% dtetai = mod(xout(1,1) - tetai + pi, 2*pi) - pi;   % v5.0.0
dtetai = mod(x(1) - tetai + pi, 2*pi) - pi;           % v5.1.0: phase distance at theta(k), as in the paper (eq. 7)
xout(2,1) = x(2) - dt*sum(w*alphai./(bi.^2).*dtetai.*exp(-dtetai.^2./(2*bi.^2))); % z state variable

function y = ObservationProp(x,v)
% ObservationProp - Observation equation: both states are observed with
% additive noise, y = x + v (here v = Vmean). The one-input call is the
% initialization (nothing to store).

% Check if variables should be initialized
if nargin==1
    return
end

% Calculate output estimate
y = zeros(2,1);
y(1) = x(1) + v(1);   % teta observation
y(2) = x(2) + v(2);   % amplitude observation

function [M,N] = Linearization(x,Wmean,flag)
% Linearization - Jacobians of the model at the state x. Called with Inits
% only, it stores the model parameters. flag = 0: Jacobians of the state
% equation w.r.t. the state (M, 2 x 2) and the process noise
% [alpha_1..L, b_1..L, theta_1..L, w, eta] (N, 2 x 3L+2). flag = 1:
% Jacobians of the observation equation w.r.t. the state and the
% observation noise (both identity).

persistent tetai alphai bi fs w dt L;

% Check if variables should be initialized
if nargin==1
    % Inits = [alphai bi tetai w fs];
    L = (length(x)-2)/3;
    alphai = x(1:L);
    bi = x(L+1:2*L);
    tetai = x(2*L+1:3*L);
    w = x(3*L+1);
    fs = x(3*L+2);

    dt = 1/fs;
    return
end
% Linearize state equation
if flag==0
    dtetai = mod(x(1) - tetai + pi, 2*pi) - pi; % wrapped to [-pi, pi)

    M(1,1) = 1;                                                                     % dF1/dteta
    M(1,2) = 0;                                                                     % dF1/dz

    M(2,1) = -dt*sum( w*alphai./(bi.^2).*(1 - dtetai.^2./bi.^2).*exp(-dtetai.^2./(2*bi.^2)) ) ;    % dF2/dteta
    M(2,2) = 1 ;                                                                    % dF2/dz

    % Noise Jacobian, W = [alpha_1..L, b_1..L, theta_1..L, w, eta]
    N(1,1:3*L) = 0;
    N(1,3*L+1) = dt;
    N(1,3*L+2) = 0;

    N(2,1:L) = -dt*w./(bi.^2).*dtetai .* exp(-dtetai.^2./(2*bi.^2));
    N(2,L+1:2*L) = 2*dt.*alphai.*w.*dtetai./bi.^3.*(1 - dtetai.^2./(2*bi.^2)).*exp(-dtetai.^2./(2*bi.^2));
    N(2,2*L+1:3*L) = dt*w*alphai./(bi.^2).*exp(-dtetai.^2./(2*bi.^2)) .* (1 - dtetai.^2./bi.^2);
    N(2,3*L+1) = -sum(dt*alphai.*dtetai./(bi.^2).*exp(-dtetai.^2./(2*bi.^2)));
    N(2,3*L+2) = 1;

    % Linearize output equation
elseif flag==1
    M(1,1) = 1;
    M(1,2) = 0;
    M(2,1) = 0;
    M(2,2) = 1;

    N(1,1) = 1;
    N(1,2) = 0;
    N(2,1) = 0;
    N(2,2) = 1;
end
