function [y_smoothed, a, y_hat, y_bar] = lp_filter_kalman(y, fc, r_adapt_wlen, innov_wlen, varargin)
% lp_filter_kalman - Lowpass filtering with a first-order Kalman filter and smoother.
%
%   Each channel (made zero-mean) is modeled as a first-order lowpass
%   (autoregressive) process observed in white noise:
%
%       x(n+1) = alpha*x(n) + (1 - alpha)*w(n),    y(n) = x(n) + v(n)
%
%   where alpha is the pole of the first-order lowpass filter
%   (1 - alpha)/(1 - alpha*z^-1) whose forward-backward (zero-phase)
%   response |H|^2 is -3 dB at fc. The noise variances are estimated from the
%   data: Q from the variance of the zero-phase lowpass filtered channel
%   (see q_mode) and R the variance of its residual (the highpass part).
%   A scalar Kalman filter
%   runs forward and a Rauch-Tung-Striebel smoother backward; the smoother
%   output is the lowpass filtered signal. With gamma = 1 (default) the
%   gain settles to that of a fixed filter after the initial transient;
%   with gamma < 1 the observation noise variance R is tracked by an
%   exponential average of the mean squared innovation over r_adapt_wlen
%   samples, so the Kalman gain follows the local balance of signal and
%   noise.
%
%   The whiteness of the innovations is monitored by 'a', the mean of the
%   squared innovations normalized by their nominal variance H*P*H' + R
%   over innov_wlen samples (about 1 when the model fits the data). Typical
%   uses are the extraction of slow trends or baseline wander from
%   biosignals with a data-driven, adaptively weighted lowpass filter.
%
% Syntax:
%   [y_smoothed, a, y_hat, y_bar] = lp_filter_kalman(y, fc, r_adapt_wlen, innov_wlen)
%   [y_smoothed, a, y_hat, y_bar] = lp_filter_kalman(y, fc, r_adapt_wlen, innov_wlen, gamma)
%   [y_smoothed, a, y_hat, y_bar] = lp_filter_kalman(y, fc, r_adapt_wlen, innov_wlen, gamma, X0, P0)
%   [y_smoothed, a, y_hat, y_bar] = lp_filter_kalman(y, fc, r_adapt_wlen, innov_wlen, gamma, X0, P0, q_mode)
%
% Inputs:
%   y: Input data, vector or matrix (channels x samples), in any units. A
%       vector in any orientation is one channel, and the outputs have the
%       orientation of the input.
%   fc: -3 dB cut-off frequency of the zero-phase first-order prototype,
%       normalized by the sampling frequency (cut-off in Hz divided by the
%       sampling frequency in Hz). It is the design cut-off of the model, not
%       the cut-off of the smoother output (see Notes).
%   r_adapt_wlen: Length of the window used for adapting the observation
%       noise variance (samples; required).
%   innov_wlen: Length of the window used for monitoring the whiteness of
%       the innovations signal (samples; required).
%   gamma (optional): Forgetting factor of the observation noise variance
%       update, R <- gamma*R + (1 - gamma)*mean(innovations.^2) over the last
%       r_adapt_wlen samples. Default: 1 (no adaptation, R fixed).
%       The adapted R is the average of the squared innovations, whose
%       expected value is H*P*H' + R (the prior part included), so it is
%       biased upward by H*P*H' (arma_filter_kalman subtracts it).
%   X0 (optional): Initial state, in the units of y (the lowpass signal at
%       the first sample, channel mean included): a scalar for all channels
%       or one value per channel. Default ([]): the first sample of the
%       zero-phase lowpass filtered channel (filtfilt of the first-order
%       lowpass at fc).
%   P0 (optional): Initial state variance (units of y^2): a scalar for all
%       channels or one value per channel. Default ([]): 1000*Q, with Q the
%       driving-noise variance of the model selected by q_mode (so it
%       scales with the chosen Q): large, so the first samples set the
%       state.
%   q_mode (optional): How the driving-noise variance Q of the model is
%       set from var(bw), the variance of the zero-phase lowpass filtered
%       channel ([] for the default 'lowpass-variance'):
%       'lowpass-variance': Q = var(bw) (the 2006 heuristic). The
%           stationary variance of the model, (1 - alpha)/(1 + alpha)*Q, is
%           then smaller than var(bw) (0.053*var(bw) for alpha = 0.9).
%       'stationary-variance': Q = var(bw)*(1 + alpha)/(1 - alpha), so the
%           stationary variance of the model equals var(bw).
%   The process and observation noise variances Q and R are estimated from
%   the data (not inputs).
%
% Outputs:
%   y_smoothed: Kalman smoother output, the lowpass filtered data (channels x
%       samples; units of y).
%   a: Innovation whiteness measure (channels x samples; dimensionless): the mean
%       normalized squared innovation over the last innov_wlen samples. It
%       should be close to 1; values that stay between about 0.5 and 2
%       indicate a relatively white innovation and a well-tuned filter.
%   y_hat: Kalman filter a posteriori estimate (channels x samples; units of y).
%   y_bar: Kalman filter a priori estimate (channels x samples; units of y).
%   The filter runs on the zero-mean channels; the channel means are added
%   back to all three estimates (y_smoothed, y_hat, y_bar).
%
% Requirements:
%   Signal Processing Toolbox (filtfilt)
%
% Notes:
%   - Effective response. In steady state (gamma = 1) the smoother is the
%       noncausal Wiener filter of the model: the driving noise w of
%       variance Q gives the power spectrum (1 - alpha)^2*Q/|1 - alpha*exp(-j*2*pi*f)|^2
%       = Q*Hzp(f), with Hzp(f) = (1 - alpha)^2/(1 - 2*alpha*cos(2*pi*f) + alpha^2)
%       the zero-phase prototype response (Hzp(fc) = 1/sqrt(2)), so the
%       smoother response is
%           G(f) = rho*Hzp(f)/(1 + rho*Hzp(f)),   rho = Q/R.
%       Its passband (zero frequency) gain is rho/(1 + rho) < 1, and it is
%       -3 dB below that gain (G(f) = G(0)/sqrt(2)) where
%       Hzp(f) = (1/sqrt(2))/(1 + rho*(1 - 1/sqrt(2))): the effective
%       cut-off is above fc and tends to fc as rho tends to 0. With the
%       default Q, rho = var(bw)/R is the ratio of the lowpass and highpass
%       powers of the data; 'stationary-variance' multiplies it by
%       (1 + alpha)/(1 - alpha), which brings the passband gain closer to 1
%       and raises the effective cut-off. For fc = 0.01 (alpha = 0.907) and
%       rho = 1: 'lowpass-variance' gives a passband gain of 0.5 and an
%       effective cut-off of 0.014; 'stationary-variance' (rho = 20.5)
%       gives 0.954 and 0.047 (cut-offs normalized by the sampling
%       frequency). With gamma < 1, R and hence rho change over time.
%
% Example:
%   % Slow trend of a biosignal: 0.2 Hz cut-off, R adapted over 3 s and the
%   % innovations monitored over 0.5 s at the sampling frequency fs
%   y_smoothed = lp_filter_kalman(y, 0.2/fs, round(3*fs), round(0.5*fs));
%
% References:
%   H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates
%   of linear dynamic systems," AIAA Journal, vol. 3, no. 8,
%   pp. 1445-1450, 1965, doi:10.2514/3.3166.
%
% Revision History:
%   2006: First release.
%   2023: Renamed from deprecated version KLPFilter.
%   2026: The observation noise adaptation and innovation monitoring windows
%       are required inputs in samples (r_adapt_wlen, innov_wlen; were the
%       optional VarWinlen and VarWinlen1, by default 1/10 of the signal
%       length). The deprecated KLPFilter keeps the legacy defaults.
%   2026: The channel mean is added back to y_hat and y_bar too (it was
%       added to y_smoothed only). Optional initial state X0 and variance P0
%       (6th and 7th inputs; defaults unchanged). Help: the adapted R is
%       biased upward by H*P*H' (no code change).
%   2026: Optional q_mode (8th input): 'stationary-variance' sets the
%       driving-noise variance Q so that the stationary variance of the
%       model equals that of the lowpass filtered data (default
%       'lowpass-variance', Q = var(bw), unchanged). Help: fc is the design
%       cut-off of the prototype; the effective response of the smoother
%       (passband gain and cut-off) is stated in the Notes.
%   2026 (v5.1.0): A column vector is one channel, processed along its
%       length and returned as a column (it stopped with a filtfilt length
%       error).
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A vector in any orientation is one channel: a column is processed along its length and returned
% as a column
col_in = iscolumn(y) && ~isscalar(y);
if col_in, y = y.'; end

% Parse the input arguments
if nargin < 3 || isempty(r_adapt_wlen)
    error('lp_filter_kalman:r_adapt_wlen', 'r_adapt_wlen (the observation noise adaptation window length, in samples) is required');
end
if nargin < 4 || isempty(innov_wlen)
    error('lp_filter_kalman:innov_wlen', 'innov_wlen (the innovation monitoring window length, in samples) is required');
end
VarWinlen = r_adapt_wlen;
VarWinlen1 = innov_wlen;

if nargin > 4 && ~isempty(varargin{1})
    gamma = varargin{1};
else
    gamma = 1; % Default: no adaptation of R
end
n_channels = size(y, 1);
X0_user = [];
if nargin > 5 && ~isempty(varargin{2})
    X0_user = varargin{2}(:);
    if ~any(numel(X0_user) == [1, n_channels])
        error('lp_filter_kalman:X0', 'X0 should be a scalar or a vector with one value per channel');
    end
    X0_user = X0_user .* ones(n_channels, 1);
end
P0_user = [];
if nargin > 6 && ~isempty(varargin{3})
    P0_user = varargin{3}(:);
    if ~any(numel(P0_user) == [1, n_channels])
        error('lp_filter_kalman:P0', 'P0 should be a scalar or a vector with one value per channel');
    end
    P0_user = P0_user .* ones(n_channels, 1);
end
if nargin > 7 && ~isempty(varargin{4})
    q_mode = varargin{4};
else
    q_mode = 'lowpass-variance'; % Default: the 2006 heuristic Q = var(bw)
end
if ~any(strcmpi(q_mode, {'lowpass-variance', 'stationary-variance'}))
    error('lp_filter_kalman:q_mode', 'q_mode should be ''lowpass-variance'' or ''stationary-variance''');
end

% First-order lowpass model: pole alpha such that the forward-backward response
% |H|^2 = (1 - alpha)^2/(1 - 2*alpha*cos(2*pi*fc) + alpha^2) equals k = 1/sqrt(2) (-3 dB) at fc
L = 1;
k = sqrt(2) / 2; % -3 dB level of |H|^2
alpha = (1 - k * cos(2 * pi * fc) - sqrt(2 * k * (1 - cos(2 * pi * fc)) - k^2 * sin(2 * pi * fc)^2)) / (1 - k);
A = alpha;
B = (1 - alpha);
H = 1;
y_smoothed = zeros(size(y));
y_hat = zeros(size(y));
y_bar = zeros(size(y));

Samples = size(y, 2);

a = zeros(size(y));
for i = 1 : size(y, 1)
    % The filter runs on the zero-mean channel; the mean is added back to the outputs
    ymean = mean(y(i, :));
    y(i, :) = y(i, :) - ymean;

    % Noise variances from the data: Q from the zero-phase lowpass part, R from the residual
    bw = filtfilt(1 - alpha, [1, -alpha], y(i, :));
    Q = var(bw);
    if strcmpi(q_mode, 'stationary-variance')
        % the stationary variance (1 - alpha)/(1 + alpha)*Q of the model equals var(bw)
        Q = Q * (1 + alpha) / (1 - alpha);
    end
    R = var(y(i, :) - bw);

    Wmean = 0; % zero-mean process and observation noises
    Vmean = 0;
    if isempty(X0_user)
        X0 = bw(1);
    else
        X0 = X0_user(i) - ymean; % the filter runs on the zero-mean channel
    end
    if isempty(P0_user)
        P0 = 1000 * Q; % large relative to the chosen Q
    else
        P0 = P0_user(i);
    end

    Xminus = X0;
    Pminus = P0;
    Xhat = zeros(1, Samples);
    Phat = zeros(1, Samples);
    Xbar = zeros(1, Samples);
    Pbar = zeros(1, Samples);
    obs = y(i, :);
    mem = zeros(1, VarWinlen) + R; % squared innovations for the R update, primed with R
    mem1 = ones(VarWinlen1, 1); % normalized squared innovations, primed with their nominal value 1
    % Forward Kalman filter
    for k = 1 : Samples
        % Store results
        Xbar(k) = Xminus';
        Pbar(k) = Pminus';

        % Measurement update (every sample is observed)
        Yminus = H * Xminus + Vmean;
        K = Pminus * H' / (H * Pminus * H' + R'); % Kalman gain
        Pplus = (eye(L) - K * H) * Pminus * (eye(L) - K * H)' + K * R * K'; % Joseph form (stays nonnegative)
        innovations = obs(k) - Yminus;
        Xplus = Xminus + K * innovations; % A posteriori state estimate

        % Innovation whiteness (normalized by the nominal innovation variance) and the
        % R update from the mean squared innovation (no change for gamma = 1)
        Yk = H * Pminus * H' + R;
        mem1 = [innovations.^2 / Yk ; mem1(1:end - 1, :)];
        a(i, k) = mean(mem1);
        mem = [innovations^2 mem(1:end - 1)];
        R = gamma * R + (1 - gamma) * mean(mem);

        % Time update (A priori updates)
        Xminus = A * Xplus + Wmean; % State update
        Pminus = A * Pplus * A' + B * Q * B'; % Cov. matrix update

        % Store results
        Xhat(k) = Xplus';
        Phat(k) = Pplus';
    end

    % Backward Rauch-Tung-Striebel smoother
    PSmoothed = zeros(size(Phat));
    X = zeros(size(Xhat));
    PSmoothed(Samples) = Phat(Samples);
    X(Samples) = Xhat(Samples);
    for k = Samples - 1 : -1 : 1
        S = Phat(k) * A' / Pbar(k + 1);
        X(k) = Xhat(k) + S * (X(k + 1) - Xbar(k + 1));
        PSmoothed(k) = Phat(k) - S * (Pbar(k + 1) - PSmoothed(k + 1)) * S';
    end

    y_smoothed(i, :) = X + ymean;
    y_hat(i, :) = Xhat + ymean;
    y_bar(i, :) = Xbar + ymean;
end
if col_in, y_smoothed = y_smoothed.'; end
if col_in, a = a.'; end
if col_in, y_hat = y_hat.'; end
if col_in, y_bar = y_bar.'; end

