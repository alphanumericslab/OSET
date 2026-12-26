function [x_smoothed1, x_smoothed2, x_smoothed3, optim_gammas1, optim_gammas2] = ecg_den_seg_wise_smoother_filtfilt(x, SmoothnessFactor, varargin)
% ecg_den_seg_wise_smoother_filtfilt - Segment-wise (block-wise) ECG denoising with smoothness
%   priors, with the segment-wise solution and its equivalent forward-backward recursive filter.
%
%   Same two-round segment-wise smoother as ecg_den_seg_wise_smoother_adaptive:
%   each segment x is smoothed by Tikhonov regularization with a
%   finite-difference smoothness prior D,
%     y = argmin ||x - y||^2 + lambda * ||D y + b||^2,
%   with the factor lambda of each segment selected by
%   optimal_smoothness_factor; the first round (segments between the knot
%   mid-points, b = 0) provides the boundary samples b of the second round
%   (segments between the knots). The second round is computed both by
%   the matrix solution (x_smoothed2) and by a recursive filter
%   (x_smoothed3): for a long segment, the solution tends to the LTI filter
%   1 / (1 + lambda*D(z)D(1/z)) (see ecg_den_lti_smoother), whose stable
%   causal factor p(z) (the roots inside the unit circle) is run forward
%   and then backward over the segment, with the filter states initialized
%   by the first-round samples on each side. This is a low-cost,
%   streaming-friendly approximation of the matrix solution.
%
% Syntax:
%   [x_smoothed1, x_smoothed2, x_smoothed3, optim_gammas1, optim_gammas2] = ...
%       ecg_den_seg_wise_smoother_filtfilt(x, SmoothnessFactor, mode, FilterParam, KnotsParam, ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, legacy)
%
% Inputs:
%   x: Noisy signal (channels x samples; any amplitude unit).
%   SmoothnessFactor: Smoothness factor; its meaning and unit depend on mode
%       (see optimal_smoothness_factor; modes 0 to 5): dimensionless in modes
%       0, 1, 4 and 5, (units of x)^2 in modes 2 and 3. The recursive filter of
%       x_smoothed3 is designed with SmoothnessFactor as a fixed lambda.
%   mode (optional): Smoothness factor selection, 0 to 5. Default: 0. The
%       L-curve modes 6 and 7 are not available here (no L-curve sweep is
%       computed: error); use ecg_den_seg_wise_smoother_adaptive for them.
%   FilterParam (optional): Order of the finite-difference smoothness prior,
%       or the impulse response of D. Default: 2.
%   KnotsParam (optional): Segment length (scalar, samples) or vector of
%       knot sample indexes. Default: 10 segments.
%   ACCURACY (optional): Bisection accuracy. Default: 1e-8.
%   MAX_ITERATION (optional): Maximum bisection iterations. Default: 250.
%   FORGETTING_FACTOR (optional): Forgetting factor of the smoothness factor
%       between segments (1: no memory). Default: 1.
%   legacy (optional): true keeps the implementation before 2026: an
%       infinite factor leaves the segment unfiltered in all three outputs,
%       mode 5 uses gamma as lambda (see optimal_smoothness_factor), and, for
%       multichannel x, one smoothness factor is carried from channel to
%       channel with the matrix 2-norm of x as the reference RMS. Default:
%       false.
%
% Outputs:
%   x_smoothed1: First-round output (discontinuous at the segment borders;
%       units of x).
%   x_smoothed2: Second-round output (matrix solution; units of x).
%   x_smoothed3: Second-round output (forward-backward recursive filter;
%       units of x).
%   optim_gammas1, optim_gammas2: Smoothness factor (the lambda returned by
%       optimal_smoothness_factor; dimensionless) of each sample, first and
%       second rounds (channels x samples).
%
% Notes:
%   - An infinite smoothness factor (mode 3 when even maximal smoothing
%     stays within the requested noise level; modes 4 and 5 on an all-zero
%     segment) means
%     maximum smoothing; as in ecg_den_seg_wise_smoother_adaptive, both
%     rounds then give the limit of the finite-factor solution as lambda ->
%     Inf, which large finite factors approach continuously (Inf is computed
%     in closed form only because Inf*D'*D cannot be evaluated): the
%     projection of the segment onto the null space of D in the first round
%     (for a difference prior, the least-squares polynomial of degree
%     DiffOrder - 1: the mean for 1, a line for 2, a parabola for 3), and
%     the least-squares solution of D*y = -b in the second round (D has full
%     column rank there: the smoothest segment that joins the first-round
%     boundary samples). See ecg_den_seg_wise_smoother_adaptive for the
%     derivation. The factor carried to the next segment is then reset to 0.
%     x_smoothed3 does not depend on the per-segment factor (its filter is
%     designed for SmoothnessFactor) and is computed as for any segment.
%   - x_smoothed3 is meaningful as the counterpart of x_smoothed2 in mode 0,
%     where SmoothnessFactor is lambda.
%   - Channels are smoothed independently. The reference RMS of modes 4
%     and 5 is that of each channel, norm(x(ch,:))/sqrt(N), and each channel
%     carries its own smoothness factor from one segment to the next (and
%     from the last first-round segment to the second round), for the
%     forgetting factor and the bisection bracket of modes 2 and 3.
%     legacy = true keeps the former coupling (one factor carried from
%     channel to channel and the matrix 2-norm of the multichannel x).
%
% Example:
%   % Second-order prior, fixed lambda = 10, 1 s segments at fs Hz:
%   [~, y_matrix, y_recursive] = ecg_den_seg_wise_smoother_filtfilt(x, 10, 0, 2, round(fs));
%
% References:
%   Sameni, R. (2017). Online filtering using piecewise smoothness priors:
%   Application to normal and abnormal electrocardiogram denoising. Signal
%   Processing, 133, 52-63. https://doi.org/10.1016/j.sigpro.2016.10.019
%
% Revision History:
%   2015: First release
%   2026: Renamed from ECGSmoothnessPriorsDenoiserBWFiltFilt (snake_case);
%       ECGSmoothnessPriorsDenoiserBWFiltFilt remains as a deprecated wrapper.
%       Calls optimal_smoothness_factor (formerly OptimalSmoothnessFactor)
%       with all its inputs (the former call had too few and failed), without
%       L-curves: modes 0 to 5. An infinite smoothness factor gives the limits of
%       ecg_den_seg_wise_smoother_adaptive (segment mean in the first round,
%       -D\b in the second) and the recursive filter output in x_smoothed3;
%       the unfiltered segment was returned. Mode 5 uses lambda = 1/gamma.
%       New optional input legacy (default false; true keeps both former
%       behaviors). An infinite first-round factor gives the limit of the
%       finite-factor solution as lambda -> Inf, the projection onto the
%       null space of D (the segment mean before, the limit for DiffOrder =
%       1 only).
%   2026: Multichannel x: the channels are independent, each with its own
%       carried smoothness factor (1 x M) and reference RMS
%       norm(x(ch,:))/sqrt(N); a channel's factor depended on the other
%       channels (with FORGETTING_FACTOR < 1, in modes 4 and 5, and through
%       the bisection bracket of modes 2 and 3). Single-channel results are
%       unchanged; legacy = true keeps the former coupling.
%   2026 (v5.1.0): In mode 2 the second-round factor is selected with the
%       complete smoothness cost (the boundary residual was omitted by
%       optimal_smoothness_factor, so the cost reached was above the
%       target): x_smoothed2 and x_smoothed3 change in this mode. An
%       all-zero channel in modes 4 and 5 is returned as zeros (it was NaN).
%
% Authors:
%   Reza Sameni, 2015-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if(nargin > 2 && ~isempty(varargin{1}))
    mode = varargin{1};
else
    mode = 0;
end

if(nargin > 3)
    FilterParam = varargin{2};
else
    FilterParam = [];
end

if(nargin > 4)
    KnotsParam = varargin{3};
else
    KnotsParam = [];
end

if(nargin > 5 && ~isempty(varargin{4}))
    ACCURACY = varargin{4};
else
    ACCURACY = 1e-8;
end

if(nargin > 6 && ~isempty(varargin{5}))
    MAX_ITERATION = varargin{5};
else
    MAX_ITERATION = 250;
end

if(nargin > 7 && ~isempty(varargin{6}))
    FORGETTING_FACTOR = varargin{6};
else
    FORGETTING_FACTOR = 1.0; % forget the previous blocks
end

if(nargin > 8 && ~isempty(varargin{7}))
    legacy = varargin{7};
else
    legacy = false;
end

% Smoothness prior: the given impulse response or a finite difference of
% the given order
if(isempty(FilterParam))
    DiffOrder = 2;
    h = diff([zeros(1, DiffOrder) 1 zeros(1, DiffOrder)], DiffOrder);
elseif(length(FilterParam) == 1)
    DiffOrder = FilterParam;
    h = diff([zeros(1, DiffOrder) 1 zeros(1, DiffOrder)], DiffOrder);
else
    h = FilterParam(:)';
end

% Recursive (filtfilt) form for the fixed factor SmoothnessFactor: the
% denominator 1 + lambda*D(z)D(1/z) has reciprocal root pairs; the roots
% inside the unit circle give the stable causal factor p_causal
phi = conv(h, h(end:-1:1));
gg = phi*SmoothnessFactor;
midindex = (length(phi)+1)/2;
gg(midindex) = gg(midindex) + 1;
r = roots(gg);
r_abs = abs(r);
I_causal = r_abs < 1;
r_causal = r(I_causal);
p_causal = poly(r_causal);

M = size(x,1);
N = size(x,2);
L = length(h);
% Guard lengths of the second round: L - 1 samples on each side are all
% the difference filter reaches across a segment border (and the order of
% the recursive filter)
guardlen_l = L - 1; % left guard window length
guardlen_r = L - 1; % right guard window length
orvlp = 0; % segment overlap (kept at 0)
x_smoothed1 = zeros(size(x));
x_smoothed2 = zeros(size(x));
x_smoothed3 = zeros(size(x));

% Knots (segment borders) and the difference matrices of full-length
% segments, reused for every segment of that length
if(isempty(KnotsParam))
    wlen = round(N/10); % 10 segments by default, if not specified by user
    knots = 1 : round(wlen) : N + 1;
    D0 = toeplitz([h(1) zeros(1, wlen - L + orvlp)], [h zeros(1, wlen - L + orvlp)]);
    D1 = toeplitz([h(1) zeros(1, wlen + guardlen_l + guardlen_r - L + orvlp)], [h zeros(1, wlen + guardlen_l + guardlen_r - L + orvlp)]);
elseif(length(KnotsParam) == 1)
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
if(knots(1) > 1)
    knots = [1, knots];
end
if(knots(end) < (N + 1 - orvlp))
    knots = [knots, (N + 1 - orvlp)];
end

% Knots of the first round: the mid-points of the knots, so the second-round
% borders fall inside the first-round segments
knots0 = round((knots(1:end-1) + knots(2:end))/2);
if(knots0(1) > 1)
    knots0 = [1, knots0];
end
if(knots0(end) < (N + 1 - orvlp))
    knots0 = [knots0, (N + 1 - orvlp)];
end

% Reference RMS of modes 4 and 5 and the smoothness factor carried from
% segment to segment: per channel (legacy: one factor carried from channel
% to channel, and the matrix 2-norm of x)
if(legacy)
    signorm = repmat(norm(x)/sqrt(N), 1, M);
else
    signorm = zeros(1, M);
    for ch = 1 : M
        signorm(ch) = norm(x(ch, :))/sqrt(N);
    end
end
gammas = zeros(1, M);
gamma = 0;

% First round of smoothing (without any boundary conditions)
Dd_pre = [];
optim_gammas1 = zeros(size(x));
for k = 1 : length(knots0) - 1
    indexes = knots0(k) : knots0(k + 1) - 1 + orvlp;
    % Pad a segment shorter than the filter by repeating its last sample
    if(length(indexes) < L)
        pad = L - length(indexes);
        indexes_extended = [indexes indexes(zeros(1, pad) + length(indexes))];
        indexes = indexes_extended;
    end
    Nk = length(indexes);
    if(Nk == wlen + orvlp)
        Dd = D0;
    else
        Dd = toeplitz([h(1) zeros(1, Nk - L)], [h zeros(1, Nk - L)]);
    end
    
    for ch = 1 : M
        % take a segment
        xx = x(ch, indexes)';

        % SVD of D (recomputed only when the segment length changes); the
        % factor selection works in its coordinates
        if(~isequal(Dd, Dd_pre))
            [~, S, V] = svd(Dd);
            Dd_pre = Dd;
        end
        xx_ = V.'*xx;
        b_ = zeros(size(Dd, 1), 1);
        s_ = diag(S);
        % Smoothness factor (lambda) of the segment, without L-curve sweep
        if(~legacy) % this channel's factor (legacy: the last factor, of the previous channel or segment)
            gamma = gammas(ch);
        end
        gamma = optimal_smoothness_factor(xx_, b_, s_, mode, SmoothnessFactor, gamma, signorm(ch), ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, 0, 25, legacy);
        optim_gammas1(ch, indexes) = gamma;
        
        % Smoothing: (I + lambda D'D) y = x; for lambda = Inf, its limit (the
        % projection of x onto the null space of D, as
        % ecg_den_seg_wise_smoother_adaptive), and the carried factor is reset to 0
        if(isinf(gamma))
            if(legacy)
                x_smoothed1(ch, indexes) = xx; % before 2026: unfiltered
            else
                x_smoothed1(ch, indexes) = infinite_factor_limit(xx_, s_, V, size(Dd));
            end
            gamma = 0;
        else
            x_smoothed1(ch, indexes) = (eye(size(Dd, 2)) + gamma*(Dd'*Dd))\xx;
        end
        gammas(ch) = gamma; % carried to the next segment of this channel
    end
end

D_pre = [];
optim_gammas2 = zeros(size(x));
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
        
        if(~isequal(D, D_pre))
            [U, S, V] = svd(D);
            D_pre = D;
        end
        xx_ = V.'*xx;
        b_ = U.'*b;
        s_ = diag(S);
        % Smoothness factor (lambda) of the segment, now with the boundary term
        if(~legacy) % this channel's factor (legacy: the last factor, of the previous channel or segment)
            gamma = gammas(ch);
        end
        gamma = optimal_smoothness_factor(xx_, b_, s_, mode, SmoothnessFactor, gamma, signorm(ch), ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, 0, 25, legacy);
        optim_gammas2(ch, indexes) = gamma;
        
        % Matrix solution: (I + lambda D'D) y = x - lambda D'b
        if(isinf(gamma) && legacy) % before 2026: unfiltered
            x_smoothed2(ch, indexes) = xx;
            x_smoothed3(ch, indexes) = xx;
            gamma = 0;
        else
            if(isinf(gamma)) % limit for lambda -> Inf (D has full column rank): least squares of D y = -b
                x_smoothed2(ch, indexes) = -D\b;
                gamma = 0;
            else
                x_smoothed2(ch, indexes) = (eye(size(D, 2)) + gamma*(D'*D))\(xx - gamma*D'*b);
            end
            % Recursive filter of the fixed factor SmoothnessFactor: forward
            % pass of sum(p)/p(z) (unit DC gain), with the past outputs
            % initialized by the left first-round boundary samples
            forward = [l ; zeros(length(indexes),1)];
            for m = 1 : length(indexes)
                for p = 2 : length(p_causal)
                    forward(m + length(l)) = forward(m + length(l)) - p_causal(p)*forward(m + length(l) - (p-1));
                end
                forward(m + length(l)) = (forward(m + length(l)) + sum(p_causal)*xx(m)) / p_causal(1);
            end
            forward = forward(length(l)+1 : end);
            
            % Backward pass on the time-reversed forward output, initialized by
            % the right first-round boundary samples (also reversed)
            forward = forward(end: -1 : 1);

            backward = [r(end:-1:1) ; zeros(length(indexes),1)];
            for m = 1 : length(indexes)
                for p = 2 : length(p_causal)
                    backward(m + length(r)) = backward(m + length(r)) - p_causal(p)*backward(m + length(r) - (p-1));
                end
                backward(m + length(r)) = (backward(m + length(r)) + sum(p_causal)*forward(m)) / p_causal(1);
            end
            backward = backward(length(r)+1 : end);
            
            % flip back the signal
            backward = backward(end: -1 : 1);
            
            x_smoothed3(ch, indexes) = backward;
        end
        gammas(ch) = gamma; % carried to the next segment of this channel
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
