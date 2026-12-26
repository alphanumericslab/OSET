function [x_smoothed1, x_smoothed2, optim_lambdas1, optim_lambdas2, cc1, ee1, cc2, ee2, L_curveC1, L_curveE1, L_curveC2, L_curveE2, knots0, knots] = ecg_den_seg_wise_smoother_adaptive(x, SmoothnessFactor, varargin)
% ecg_den_seg_wise_smoother_adaptive - Segment-wise (block-wise) ECG denoising with smoothness
%   priors and an adaptive (optimized) smoothness factor per segment.
%
%   The signal is divided into segments between knots. Each segment x is
%   smoothed by Tikhonov regularization with a finite-difference
%   smoothness prior D,
%     y = argmin ||x - y||^2 + lambda * ||D y + b||^2
%       = (I + lambda D'D) \ (x - lambda D'b),
%   where the smoothness factor lambda of each segment is chosen by
%   optimal_smoothness_factor according to mode (fixed, constrained by a
%   target smoothness or noise level, adapted to the segment energy, or
%   L-curve based). The factor selection works in the SVD coordinates of D,
%   where the costs of any lambda are closed-form sums. Two rounds are run:
%   the first on segments between the mid-points of the knots, without
%   boundary conditions (b = 0), and the second on the segments between
%   the knots, whose borders therefore lie inside the first-round
%   segments; there, the L - 1 samples on each side (L: filter length) are
%   fixed to the first-round output and enter through b, which removes the
%   discontinuities at the segment borders. ecg_den_seg_wise_smoother is
%   the fixed-lambda version and ecg_den_seg_wise_smoother_filtfilt the
%   variant with a zero-phase IIR filter per segment.
%
% Syntax:
%   [x_smoothed1, x_smoothed2] = ecg_den_seg_wise_smoother_adaptive(x, SmoothnessFactor)
%   [x_smoothed1, x_smoothed2, optim_lambdas1, optim_lambdas2, cc1, ee1, cc2, ee2, L_curveC1, L_curveE1, L_curveC2, L_curveE2, knots0, knots] = ...
%       ecg_den_seg_wise_smoother_adaptive(x, SmoothnessFactor, mode, FilterParam, KnotsParam, ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, LCurveSweepLength, LCurveSweepFactor, legacy)
%
% Inputs:
%   x: Noisy signal (channels x samples; any amplitude unit).
%   SmoothnessFactor: Smoothness factor; its meaning and unit depend on mode:
%       dimensionless in modes 0, 1, 4 and 5 (lambda or gamma, for a
%       finite-difference D), (units of x)^2 in modes 2, 3, 6 and 7 (epsilon^2
%       or sigma^2; mode 2 and 6: units of D*x squared for another D).
%   mode (optional): Smoothness factor selection (see optimal_smoothness_factor). Default: 0.
%       0: y = argmin(||x - y||^2 + lambda*||D*y + b||^2), fixed smoothness penalty (lambda)
%       1: y = argmin(||D*y + b||^2 + gamma*||x - y||^2), fixed MSE penalty (gamma)
%       2: y = argmin(||x - y||^2), s.t. ||D*y + b||^2 = epsilon^2, fixed smoothness (SmoothnessFactor = epsilon^2)
%       3: y = argmin(||D*y + b||^2), s.t. ||x - y||^2 = N*sigma^2, fixed noise variance (SmoothnessFactor = sigma^2)
%       4: as 0, with naive lambda adaptation (lambda proportional to
%          the signal RMS over the segment RMS)
%       5: as 1, with naive gamma adaptation (gamma proportional to the
%          segment RMS, lambda = 1/gamma)
%       6: as 2, then L-curve based lambda selection (needs LCurveSweepLength >= 1)
%       7: as 3, then L-curve based gamma selection (needs LCurveSweepLength >= 1)
%   FilterParam (optional): Order of the finite-difference smoothness prior,
%       or the impulse response of D. Default: 2 (second-order difference).
%   KnotsParam (optional): Segment length (scalar, samples) or vector of
%       knot sample indexes. Default: 10 segments. Segments must not be
%       shorter than the filter.
%   ACCURACY (optional): Bisection accuracy. Default: 1e-8.
%   MAX_ITERATION (optional): Maximum bisection iterations. Default: 250.
%   FORGETTING_FACTOR (optional): Forgetting factor of the smoothness factor
%       between consecutive segments (1: no memory). Default: 1.
%   LCurveSweepLength (optional): Number of L-curve points per segment (0: no
%       L-curves; modes 6 and 7 need at least 1). Default: 0.
%   LCurveSweepFactor (optional): Range factor of the L-curve sweep. Default: 25.
%   legacy (optional): true keeps the implementation before 2026: the mode 5
%       factor (gamma used as lambda; see optimal_smoothness_factor), the
%       segment mean for an infinite first-round factor, and, for
%       multichannel x, one smoothness factor carried from channel to channel
%       with the matrix 2-norm of x as the reference RMS. Default: false.
%
% Outputs:
%   x_smoothed1: First-round output (discontinuous at the segment borders;
%       units of x).
%   x_smoothed2: Second-round (final) output (units of x).
%   optim_lambdas1, optim_lambdas2: Smoothness factor of each sample, first
%       and second rounds (channels x samples).
%   cc1, ee1, cc2, ee2: Costs of each segment, first and second rounds
%       (channels x segments): cc is the smoothness cost and ee the fidelity
%       cost in the lambda modes (0, 2, 4, 6); cc is the fidelity cost per
%       sample and ee the smoothness cost in the gamma modes (1, 3, 5, 7); see
%       optimal_smoothness_factor. All in (units of x)^2.
%   L_curveC1, L_curveE1, L_curveC2, L_curveE2: L-curves of each segment
%       (channels x segments x LCurveSweepLength; (units of x)^2).
%   knots0, knots: Knots of the first and second rounds (sample indexes;
%       the last one is the number of samples plus one).
%
% Notes:
%   - Channels are smoothed independently. The reference RMS of modes 4
%     and 5 is that of each channel, norm(x(ch,:))/sqrt(N), and each channel
%     carries its own smoothness factor from one segment to the next (and
%     from the last first-round segment to the second round), for the
%     forgetting factor and the bisection bracket of modes 2, 3, 6 and 7.
%     legacy = true keeps the former coupling (one factor carried from
%     channel to channel and the matrix 2-norm of the multichannel x).
%   - Zero energy: an all-zero channel is returned as zeros, with zero costs,
%     in every mode (in modes 4 and 5 the ratio of the signal RMS to the
%     segment RMS, 0/0, is taken as 1; see optimal_smoothness_factor). An
%     all-zero segment of a nonzero channel gets an infinite factor in modes
%     4 and 5 (the limit below); with FORGETTING_FACTOR = 0 the previous
%     factor is kept.
%   - An infinite factor (lambda = Inf: mode 0 with SmoothnessFactor = Inf,
%     mode 3 when even maximal smoothing stays within the noise level,
%     modes 4 and 5 on an all-zero segment) gives the limit of the
%     finite-lambda solution as lambda -> Inf. In the SVD D = U*S*V', the
%     solution has the components (x~_i - lambda*s_i*b~_i)/(1 + lambda*s_i^2)
%     on the nonzero singular values s_i (x~ = V'*x, b~ = U'*b) and x~_i on
%     the null space of D; as lambda -> Inf the first tend to -b~_i/s_i and
%     the second are unchanged. In the first round (b = 0, D with a null
%     space of dimension L - 1) the limit is the projection of x onto the
%     null space of D: for a difference prior, the least-squares polynomial
%     of degree DiffOrder - 1 (the mean for DiffOrder = 1, a line for 2, a
%     parabola for 3). In the second round D has full column rank (the
%     guards add L - 1 rows) and the limit is the least-squares solution of
%     D*y = -b, the smoothest segment that joins the first-round boundary
%     samples. Large finite factors approach these limits continuously; Inf
%     is computed in closed form only because Inf*D'*D cannot be evaluated.
%     Singular values below the rank tolerance max(size(D))*eps(max(s)) (as
%     in rank and pinv) count as zero.
%
% Example:
%   % Smooth a noisy ECG with a second-order prior in 0.5 s segments, with
%   % the factor set by a known noise variance (mode 3):
%   [~, y] = ecg_den_seg_wise_smoother_adaptive(x, noise_var, 3, 2, round(0.5*fs));
%
% References:
%   Sameni, R. (2017). Online filtering using piecewise smoothness priors:
%   Application to normal and abnormal electrocardiogram denoising. Signal
%   Processing, 133, 52-63. https://doi.org/10.1016/j.sigpro.2016.10.019
%
% Revision History:
%   2015: First release
%   2026: Renamed from ECGSmoothnessPriorsDenoiserBW (snake_case);
%       ECGSmoothnessPriorsDenoiserBW remains as a deprecated wrapper.
%       Modes 4 and 5 work (optimal_smoothness_factor assigns their costs);
%       modes 6 and 7 with LCurveSweepLength = 0 (the default) give a clear
%       error instead of a size-mismatch error. Mode 5 uses lambda = 1/gamma
%       (it used gamma as lambda); new optional input legacy (default false;
%       true keeps the former mode 5). An infinite first-round factor gives
%       the limit of the finite-factor solution as lambda -> Inf, the
%       projection onto the null space of D (the segment mean before, the
%       limit for DiffOrder = 1 only); legacy = true keeps the mean.
%   2026: Multichannel x: the channels are independent, each with its own
%       carried smoothness factor (1 x M) and reference RMS
%       norm(x(ch,:))/sqrt(N); a channel's factor depended on the other
%       channels (with FORGETTING_FACTOR < 1, in modes 4 and 5, and through
%       the bisection bracket of modes 2, 3, 6 and 7). Single-channel results
%       are unchanged; legacy = true keeps the former coupling.
%   2026 (v5.1.0): The second-round smoothness costs (cc2/ee2 and the
%       L-curves) include the boundary residual, the part of b that no
%       segment can cancel (see optimal_smoothness_factor); they were too
%       small, and in modes 2 and 6 the second-round factor was selected
%       for a smoothness cost above the target, so x_smoothed2 changes in
%       these modes. An all-zero channel (modes 4 and 5) or a zero segment
%       with FORGETTING_FACTOR = 0 returned NaN: a zero channel is returned
%       as zeros with zero costs.
%
% Authors:
%   Reza Sameni, 2015-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin > 2 && ~isempty(varargin{1})
    mode = varargin{1};
else
    mode = 0;
end

if nargin > 3
    FilterParam = varargin{2};
else
    FilterParam = [];
end

if nargin > 4
    KnotsParam = varargin{3};
else
    KnotsParam = [];
end

if nargin > 5 && ~isempty(varargin{4})
    ACCURACY = varargin{4};
else
    ACCURACY = 1e-8;
end

if nargin > 6 && ~isempty(varargin{5})
    MAX_ITERATION = varargin{5};
else
    MAX_ITERATION = 250;
end

if nargin > 7 && ~isempty(varargin{6})
    FORGETTING_FACTOR = varargin{6};
else
    FORGETTING_FACTOR = 1.0; % forget the previous blocks
end

if nargin > 8 && ~isempty(varargin{7})
    LCurveSweepLength = varargin{7};
else
    LCurveSweepLength = 0; % No L-curves
end

if nargin > 9 && ~isempty(varargin{8})
    LCurveSweepFactor = varargin{8};
else
    LCurveSweepFactor = 25;
end

if nargin > 10 && ~isempty(varargin{9})
    legacy = varargin{9};
else
    legacy = false;
end

% Smoothness prior: the given impulse response or a finite difference of
% the given order
if isempty(FilterParam)
    DiffOrder = 2;
    h = diff([zeros(1, DiffOrder) 1 zeros(1, DiffOrder)], DiffOrder);
elseif isscalar(FilterParam)
    DiffOrder = FilterParam;
    h = diff([zeros(1, DiffOrder) 1 zeros(1, DiffOrder)], DiffOrder);
else
    h = FilterParam(:)';
end

M = size(x,1);
N = size(x,2);
L = length(h);
% Guard lengths of the second round: L - 1 samples on each side are all
% the difference filter reaches across a segment border
guardlen_l = L - 1; % left guard window length
guardlen_r = L - 1; % right guard window length
orvlp = 0; % segment overlap (kept at 0)
x_smoothed1 = zeros(size(x));
x_smoothed2 = zeros(size(x));

% Knots (segment borders) and the difference matrices of full-length
% segments (first round: wlen columns; second round: wlen plus guards),
% reused for every segment of that length
if isempty(KnotsParam)
    wlen = round(N/10); % 10 segments by default, if not specified by user
    knots = 1 : round(wlen) : N + 1;
    D0 = toeplitz([h(1) zeros(1, wlen - L + orvlp)], [h zeros(1, wlen - L + orvlp)]);
    D1 = toeplitz([h(1) zeros(1, wlen + guardlen_l + guardlen_r - L + orvlp)], [h zeros(1, wlen + guardlen_l + guardlen_r - L + orvlp)]);
elseif isscalar(KnotsParam)
    wlen = KnotsParam;
    knots = 1 : round(wlen) : N + 1;
    D0 = toeplitz([h(1) zeros(1, wlen - L + orvlp)], [h zeros(1, wlen - L + orvlp)]);
    D1 = toeplitz([h(1) zeros(1, wlen + guardlen_l + guardlen_r - L + orvlp)], [h zeros(1, wlen + guardlen_l + guardlen_r - L + orvlp)]);
else
    wlen = 0;
    knots = KnotsParam;
end

% Preprocess the knots sequence
% remove illegal knots
knots(knots < 1) = [];
knots(knots > (N + 1 - orvlp)) = [];
knots = sort(knots); % sort the knots if they are not sorted
% add the first and last samples as knots to avoid end-point discontinuities
if knots(1) > 1
    knots = [1, knots];
end
if knots(end) < (N + 1 - orvlp)
    knots = [knots, (N + 1 - orvlp)];
end

% Knots of the first round: the mid-points of the knots, so the second-round
% borders fall inside the first-round segments
knots0 = round((knots(1:end-1) + knots(2:end))/2);
if knots0(1) > 1
    knots0 = [1, knots0];
end
if knots0(end) < (N + 1 - orvlp)
    knots0 = [knots0, (N + 1 - orvlp)];
end

% Reference RMS of modes 4 and 5 and the smoothness factor carried from
% segment to segment: per channel (legacy: one factor carried from channel
% to channel, and the matrix 2-norm of x)
if legacy
    signorm = repmat(norm(x)/sqrt(N), 1, M);
else
    signorm = zeros(1, M);
    for ch = 1 : M
        signorm(ch) = norm(x(ch, :))/sqrt(N);
    end
end
lambdas = zeros(1, M);
lambda = 0;

% First round of smoothing (without any boundary conditions)
Dd_pre = [];
optim_lambdas1 = zeros(size(x));
cc1 = zeros(M, length(knots0)-1);
ee1 = zeros(M, length(knots0)-1);
L_curveC1 = zeros(M, length(knots0)-1, LCurveSweepLength);
L_curveE1 = zeros(M, length(knots0)-1, LCurveSweepLength);
for k = 1 : length(knots0) - 1
    indexes = knots0(k) : knots0(k + 1) - 1 + orvlp;
    % Pad a segment shorter than the filter by repeating its last sample
    if(length(indexes) < L)
        pad = L - length(indexes);
        indexes_extended = [indexes indexes(zeros(1, pad) + length(indexes))];
        indexes = indexes_extended;
    end
    Nk = length(indexes);
    if Nk == wlen + orvlp
        Dd = D0;
    else
        Dd = toeplitz([h(1) zeros(1, Nk - L)], [h zeros(1, Nk - L)]);
    end
    
    for ch = 1 : M
        % take a segment
        xx = x(ch, indexes)';
        mn = mean(xx); % the segment is not mean-removed: that causes discontinuities at the borders

        % SVD of D (recomputed only when the segment length changes); the
        % factor selection works in its coordinates
        if ~isequal(Dd, Dd_pre)
            [~, S, V] = svd(Dd);
            Dd_pre = Dd;
        end
        xx_tilde = V.'*xx;
        b_tilde = zeros(size(Dd, 1), 1);
        s_tilde = diag(S);
        % Smoothness factor of the segment (the previous factor is passed
        % for the forgetting factor and the bisection bracket)
        if legacy % former coupling: the last factor, of the previous channel or segment
            lambda0 = lambda;
        else
            lambda0 = lambdas(ch);
        end
        [lambda, cc, ee, L_curveC, L_curveE] = optimal_smoothness_factor(xx_tilde, b_tilde, s_tilde, mode, SmoothnessFactor, lambda0, signorm(ch), ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, LCurveSweepLength, LCurveSweepFactor, legacy);
        lambdas(ch) = lambda;

        optim_lambdas1(ch, indexes) = lambda;
        cc1(ch, k) = cc;
        ee1(ch, k) = ee;
        L_curveC1(ch, k, :) = L_curveC;
        L_curveE1(ch, k, :) = L_curveE;
        
        % Smoothing: (I + lambda D'D) y = x; for lambda = Inf, its limit (the
        % projection of x onto the null space of D; legacy: the segment mean)
        if isinf(lambda)
            if legacy
                x_smoothed1(ch, indexes) = mn;
            else
                x_smoothed1(ch, indexes) = infinite_factor_limit(xx_tilde, s_tilde, V, size(Dd));
            end
        else                % use lambda-based formulation
            x_smoothed1(ch, indexes) = (eye(size(Dd, 2)) + lambda*(Dd'*Dd))\xx;
            % equivalent form in the SVD coordinates (see the reference):
            % y = V * [xx_tilde(1:n)./(1 + lambda*s_tilde(1:n).^2); xx_tilde(n+1:end)], n = min(size(S))
        end
    end
end

D_pre = [];
optim_lambdas2 = zeros(size(x));
cc2 = zeros(M, length(knots)-1);
ee2 = zeros(M, length(knots)-1);
L_curveC2 = zeros(M, length(knots)-1, LCurveSweepLength);
L_curveE2 = zeros(M, length(knots)-1, LCurveSweepLength);
% Second round of smoothing (with boundary conditions from the first round)
for k = 1 : length(knots) - 1
    indexes = knots(k) : knots(k + 1) - 1 + orvlp;
    Nk = length(indexes);
    if(Nk == wlen + orvlp)
        Dd = D1;
    else
        Dd = toeplitz([h(1) zeros(1, Nk + guardlen_l + guardlen_r - L)], [h zeros(1, Nk + guardlen_l + guardlen_r - L)]);
    end
    
    % Difference matrix over [left guard, segment, right guard], split into
    % the columns acting on the guards (D_l, D_r) and on the segment (D)
    D_l = Dd(:, 1 : guardlen_l);
    D = Dd(:, guardlen_l + 1 : end - guardlen_r);
    D_r = Dd(:, end - guardlen_r + 1 : end);
    
    indxl = indexes(1) - guardlen_l : indexes(1) - 1;
    indxl(indxl < 1) = 1; % prevent out of range indexes
    
    indxr = indexes(end) + 1 : indexes(end) + guardlen_r;
    indxr(indxr > N) = N; % prevent out of range indexes
    
    for ch = 1 : M
        % take a segment
        xx = x(ch, indexes)';

        % Boundary term from the first-round output on the guard samples
        l = x_smoothed1(ch, indxl)';
        r = x_smoothed1(ch, indxr)';
        b = D_l*l + D_r*r;
        
        if ~isequal(D, D_pre)
            [U, S, V] = svd(D);
            D_pre = D;
        end
        xx_tilde = V.'*xx;
        b_tilde = U.'*b;
        s_tilde = diag(S);
        % Smoothness factor of the segment, now with the boundary term
        if legacy % former coupling: the last factor, of the previous channel or segment
            lambda0 = lambda;
        else
            lambda0 = lambdas(ch);
        end
        [lambda, cc, ee, L_curveC, L_curveE] = optimal_smoothness_factor(xx_tilde, b_tilde, s_tilde, mode, SmoothnessFactor, lambda0, signorm(ch), ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, LCurveSweepLength, LCurveSweepFactor, legacy);
        lambdas(ch) = lambda;

        optim_lambdas2(ch, indexes) = lambda;
        cc2(ch, k) = cc;
        ee2(ch, k) = ee;
        L_curveC2(ch, k, :) = L_curveC;
        L_curveE2(ch, k, :) = L_curveE;
        % Smoothing: (I + lambda D'D) y = x - lambda D'b; for lambda = Inf, its
        % limit: D has full column rank (the guards add L - 1 rows), so the
        % limit is the least-squares solution of D y = -b
        if isinf(lambda)
            x_smoothed2(ch, indexes) = -D\b;
        else                % use lambda-based formulation
            x_smoothed2(ch, indexes) = (eye(size(D, 2)) + lambda*(D'*D))\(xx - lambda*D'*b);
            % equivalent form in the SVD coordinates (see the reference):
            % y = V * [(xx_tilde(1:n) - lambda*s_tilde(1:n).*b_tilde(1:n))./(1 + lambda*s_tilde(1:n).^2); xx_tilde(n+1:end)], n = min(size(S))
        end
    end
end
end

function y = infinite_factor_limit(xx_tilde, s_tilde, V, sizeD)
% Limit of y = (I + lambda D'D) \ x as lambda -> Inf, in the SVD
% coordinates of D = U*S*V' (xx_tilde = V'*x): the components on the nonzero
% singular values, xx_tilde_i/(1 + lambda*s_i^2), tend to 0 and those on the
% null space of D keep their value: the projection of x onto the null space
% of D. Singular values below the rank tolerance of rank() and pinv() count
% as zero. s_tilde(:): for a one-row D (a segment padded to the filter
% length), diag(S) is a diagonal matrix whose only nonzero is s_1.
s = s_tilde(:);
tol = max(sizeD)*eps(max(s));
n = sum(s > tol);
y = V(:, n+1:end)*xx_tilde(n+1:end);
end
