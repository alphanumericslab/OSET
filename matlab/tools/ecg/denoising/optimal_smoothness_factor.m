function [penalty_factor, cc, ee, L_curveC, L_curveE] = optimal_smoothness_factor(xx, bb, ss, mode, SmoothnessFactor, penalty_factor0, signorm, ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, LCurveSweepLength, LCurveSweepFactor, legacy)
% optimal_smoothness_factor - Calculate the optimal smoothness factor for a piece-wise Tikhonov regularization algorithm.
%
%   Used by the segment-wise smoothness-prior ECG denoisers
%   (ecg_den_seg_wise_smoother_adaptive, ecg_den_seg_wise_smoother_filtfilt)
%   to select, segment by segment, the factor lambda of
%     y = argmin ||x - y||^2 + lambda * ||D y + b||^2,
%   where D is a finite-difference (smoothness) matrix and b carries the
%   boundary conditions from the neighboring segments. With the SVD
%   D = U S V', the problem is diagonal in the rotated coordinates
%   xx = V'x, bb = U'b and the singular values ss of D: for any lambda
%   (gamma = 1/lambda) the smoothness and fidelity costs are the sums
%     ||D y + b||^2 = sum(((ss.*xx + bb) ./ (1 + lambda*ss.^2)).^2) + sum(bb_r.^2),
%     ||x - y||^2   = sum(((ss.^2.*xx + ss.*bb) ./ (gamma + ss.^2)).^2),
%   over the paired components, where bb_r are the entries of bb beyond the
%   singular values (the part of b outside the range of a tall D, e.g. the
%   second round of the segment-wise smoothers, where the guard samples add
%   rows to D): no y can cancel them, so their squared norm, the boundary
%   residual, is a constant part of the smoothness cost. The costs are thus
%   evaluated without solving the linear system. The factor is chosen
%   according to mode:
%     - fixed factor (modes 0, 1);
%     - constrained least squares (modes 2, 3): the factor for which the
%       smoothness cost equals SmoothnessFactor (mode 2) or the fidelity
%       cost equals N*SmoothnessFactor, i.e. a known noise variance per
%       sample (mode 3, discrepancy principle), found by bisection; both
%       costs are monotonic in the factor;
%     - naive adaptation (modes 4, 5): the factor scaled by the ratio of
%       the signal RMS (signorm) to the segment RMS, so high-energy
%       segments (e.g. QRS complexes) are smoothed less;
%     - L-curve (modes 6, 7): starting from the bisection solution of
%       mode 2 or 3, the factor that minimizes the sum of the two costs on
%       a linear sweep around it.
%   A forgetting factor blends the new factor with the previous segment's
%   factor (penalty_factor0), which limits abrupt changes between segments.
%
% Syntax:
%   [penalty_factor, cc, ee, L_curveC, L_curveE] = optimal_smoothness_factor(xx, bb, ss, mode, SmoothnessFactor)
%   [...] = optimal_smoothness_factor(xx, bb, ss, mode, SmoothnessFactor, penalty_factor0, signorm, ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, LCurveSweepLength, LCurveSweepFactor, legacy)
%
% Inputs:
%   xx: Segment rotated by the right singular vectors of D (V'*x, vector; any
%       amplitude unit, the units of x).
%   bb: Boundary term rotated by the left singular vectors of D (U'*b with
%       the full U, vector; zeros without boundary conditions). For a tall D
%       it is longer than ss: its entries beyond the singular values are the
%       boundary residual of the smoothness cost.
%   ss: Singular values of D (vector; zero values allowed: the components
%       in the null space of D are not smoothed).
%   mode: Mode of operation (0 to 7); SmoothnessFactor means:
%       - Mode 0: lambda (fixed smoothness penalty).
%       - Mode 1: gamma (fixed fidelity penalty); lambda = 1/gamma.
%       - Mode 2: epsilon^2, the target smoothness cost ||D y + b||^2
%         (bisection on lambda).
%       - Mode 3: sigma^2, the noise variance per sample; target fidelity
%         cost ||x - y||^2 = N*sigma^2 (bisection on gamma).
%       - Mode 4: Naive lambda adaptation: lambda = SmoothnessFactor *
%         signorm / rms(xx) (a segment with more energy is smoothed less).
%       - Mode 5: Naive gamma adaptation: gamma = SmoothnessFactor *
%         rms(xx) / signorm and lambda = 1/gamma (as mode 1, SmoothnessFactor
%         is gamma; mode 5 with SmoothnessFactor = g equals mode 4 with
%         SmoothnessFactor = 1/g).
%       - Mode 6: as mode 2, then the lambda minimizing the sum of the costs
%         on a sweep of LCurveSweepLength points over
%         [lambda/LCurveSweepFactor, LCurveSweepFactor*lambda].
%       - Mode 7: as mode 3, then the same sweep on gamma.
%   SmoothnessFactor: The user-specified smoothness factor (see mode):
%       dimensionless in modes 0, 1, 4 and 5 (for a finite-difference D),
%       (units of x)^2 in modes 2, 3, 6 and 7 (mode 2 and 6: units of D*x
%       squared for another D).
%   penalty_factor0 (optional): Factor of the previous segment (Inf if
%       none); used by the forgetting factor and as the initial bisection
%       bracket. Default: Inf.
%   signorm (optional): RMS level of the whole signal (units of x), the
%       reference of modes 4 and 5; required in these modes (error
%       optimal_smoothness_factor:signorm when missing), not used in the
%       others.
%   ACCURACY (optional): Convergence accuracy of the bisection (on the
%       factor). Default: 1e-8.
%   MAX_ITERATION (optional): Maximum number of bisection iterations, and of
%       decades of the bracket expansion. Default: 250.
%   FORGETTING_FACTOR (optional): Forgetting factor, 0 to 1 (1: no memory;
%       0: the previous factor is kept): the returned factor is
%       FORGETTING_FACTOR*factor + (1 - FORGETTING_FACTOR)*penalty_factor0
%       when penalty_factor0 is finite (not applied in modes 0 and 1).
%       Default: 1.
%   LCurveSweepLength (optional): Number of points of the L-curve sweep
%       (modes 6 and 7 need >= 1). Default: 0 (no sweep: empty L-curves).
%   LCurveSweepFactor (optional): Range factor of the L-curve sweep (> 1).
%       Default: 25. (Named LCurveSweepFator before v5.1.0; the argument is
%       positional, so existing calls are unchanged.)
%   legacy (optional): true returns, in mode 5, gamma itself as the factor
%       (the implementation before 2026: lambda = SmoothnessFactor *
%       rms(xx) / signorm, which smooths a segment with more energy more),
%       and, in modes 4 and 5, applies the forgetting factor also when
%       penalty_factor0 is infinite (NaN for FORGETTING_FACTOR = 1). Other
%       modes are not affected. Default: false.
%
% Outputs:
%   penalty_factor: Optimal smoothness factor (penalty factor) value; the
%       segment-wise smoothers use it in all modes as the lambda of
%       y = argmin ||x - y||^2 + lambda*||D*y + b||^2. Inf means maximal
%       smoothing (gamma = 0). Dimensionless (for a finite-difference D).
%   cc: Lambda modes (0, 2, 4, 6): smoothness cost ||D*y + b||^2. Gamma modes
%       (1, 3, 5, 7): fidelity cost per sample ||x - y||^2/N.
%   ee: Lambda modes: fidelity cost ||x - y||^2. Gamma modes: smoothness cost
%       ||D*y + b||^2. cc and ee are in (units of x)^2.
%   L_curveC: The cost cc along the L-curve sweep (1 x LCurveSweepLength,
%       empty for LCurveSweepLength = 0; zeros in modes 0, 1, 4 and 5).
%   L_curveE: The cost ee along the L-curve sweep.
%
% Notes:
%   - cc and ee are evaluated at the returned factor in modes 0, 1, 4 and 5,
%     and at the bisection solution (before the forgetting factor and the
%     L-curve selection) in modes 2, 3, 6 and 7.
%   - Modes 6 and 7 select the factor on the L-curve sweep and therefore need
%     LCurveSweepLength >= 1 (error otherwise).
%   - In modes 2 and 6, a segment already smoother than the target gives
%     lambda = 0 (no smoothing). A target that no factor can reach, i.e. not
%     above the irreducible smoothness cost (the boundary residual plus
%     bb.^2 on the zero singular values, the value of the cost at
%     lambda = Inf), is applied to the reducible part of the cost instead:
%     the factor for which the smoothness cost minus the irreducible cost
%     equals SmoothnessFactor (the factor selected before v5.1.0, which
%     keeps a segment between steep boundary samples, e.g. a QRS complex,
%     from being smoothed maximally); the returned cc is the complete cost,
%     above the target. A target <= 0 gives lambda = Inf. In modes 3 and 7, a segment whose maximal smoothing
%     already meets the noise target gives gamma = 0 (lambda = Inf), and a
%     zero noise target gives gamma = Inf (lambda = 0). A root beyond
%     MAX_ITERATION decades of the initial bracket is also returned as Inf.
%   - At lambda = Inf the costs are the limits of the finite-lambda costs:
%     the smoothness cost is the irreducible cost above (the components on
%     the nonzero singular values vanish) and the fidelity cost is evaluated
%     at gamma = 0. With a sweep centered on an infinite factor, all the
%     sweep points are Inf.
%   - Zero-energy convention of modes 4 and 5: for a segment of zero energy
%     (norm(xx) = 0) the ratio signorm/rms(xx) is infinite, i.e.
%     lambda = Inf (maximal smoothing); when signorm is also zero (an
%     all-zero signal) the ratio is taken as 1, i.e. lambda =
%     SmoothnessFactor in mode 4 and 1/SmoothnessFactor in mode 5 (the
%     smoothers return a zero waveform and zero costs for it, whatever the
%     factor). With the forgetting factor, an infinite new factor stays
%     infinite for FORGETTING_FACTOR > 0 and the previous factor is kept for
%     FORGETTING_FACTOR = 0.
%
% References:
%   Sameni, R. (2017). Online filtering using piecewise smoothness priors:
%   Application to normal and abnormal electrocardiogram denoising. Signal
%   Processing, 133, 52-63. https://doi.org/10.1016/j.sigpro.2016.10.019
%
% Revision History:
%   2015: First release
%   2023: Documented and renamed from deprecated version OptimalSmoothnessFactor
%   2026: The L-curve modes (6, 7) minimize L_curveC + L_curveE (they
%       minimized L_curveC + L_curveC; fix by the maintainer) and give a
%       clear error when LCurveSweepLength < 1. Modes 4 and 5 assign cc, ee
%       (the costs at the returned factor) and zero L-curves (they were
%       left unassigned). Mode 1 evaluates cc and ee at the returned factor
%       (gamma and lambda were interchanged); the factor is unchanged.
%       Mode 5 returns lambda = 1/gamma, as the other gamma modes (1, 3, 7)
%       do (it returned gamma, so that a segment with more energy was
%       smoothed more, the opposite of mode 4), and modes 4 and 5 apply the
%       forgetting factor only when penalty_factor0 is finite (an infinite
%       previous factor gave NaN for all later segments); new optional
%       input legacy (default false) keeps the former behavior of both.
%       A zero singular value in ss (a component in the null space of D,
%       e.g. the DC term of a DCT basis) no longer makes the fidelity cost
%       NaN at gamma = 0 (0/0): it contributes 0, so the bisection of modes
%       3 and 7 converges to the discrepancy factor (with a NaN it returned
%       gamma = 1, lambda = 1, whatever the noise level).
%   2026 (v5.1.0): The smoothness cost includes the components of bb beyond
%       the singular values (the part of b outside the range of a tall D,
%       as in the second round of the segment-wise smoothers): it was
%       omitted, so that cc/ee and the L-curves were too small and modes 2
%       and 6 stopped at a factor whose true cost exceeded the target. The
%       smoothness cost at lambda = Inf is the finite limit (it was NaN
%       with a zero singular value). A target of modes 2 and 6 that no
%       factor can reach (not above the irreducible cost) is applied to the
%       reducible part of the cost, and the bracket expansion is limited to
%       MAX_ITERATION decades. The trailing
%       arguments have defaults (all were required); signorm is required in
%       modes 4 and 5 (named error); LCurveSweepFator is renamed
%       LCurveSweepFactor. Zero-energy convention of modes 4 and 5 (the
%       ratio was 0/0 = NaN); the forgetting factor no longer gives NaN
%       (0*Inf) for an infinite new factor.
%
% Authors:
%   Reza Sameni, 2015-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 6 || isempty(penalty_factor0)
    penalty_factor0 = Inf;
end
if nargin < 7
    signorm = [];
end
if nargin < 8 || isempty(ACCURACY)
    ACCURACY = 1e-8;
end
if nargin < 9 || isempty(MAX_ITERATION)
    MAX_ITERATION = 250;
end
if nargin < 10 || isempty(FORGETTING_FACTOR)
    FORGETTING_FACTOR = 1;
end
if nargin < 11 || isempty(LCurveSweepLength)
    LCurveSweepLength = 0;
end
if nargin < 12 || isempty(LCurveSweepFactor)
    LCurveSweepFactor = 25;
end
if nargin < 13 || isempty(legacy)
    legacy = false;
end
if any(mode == [4 5]) && isempty(signorm)
    error('optimal_smoothness_factor:signorm', 'Modes 4 and 5 need signorm (the RMS level of the whole signal)');
end
if any(mode == [6 7]) && LCurveSweepLength < 1
    error('optimal_smoothness_factor:LCurveSweepLength', 'Modes 6 and 7 need LCurveSweepLength >= 1');
end
xx = xx(:);
bb = bb(:);
ss = ss(:);
N = length(xx);
L_curveC = zeros(1, LCurveSweepLength);
L_curveE = zeros(1, LCurveSweepLength);

switch mode
    case 0
        penalty_factor = SmoothnessFactor; % lambda
        cc = cost_lambda(xx, bb, ss, 0, penalty_factor);
        ee = cost_gamma(xx, bb, ss, 0, 1/penalty_factor);
    case 1
        penalty_factor = 1/SmoothnessFactor; % lambda = 1/gamma
        cc = cost_gamma(xx, bb, ss, 0, SmoothnessFactor)/N; % gamma = 1/penalty_factor
        ee = cost_lambda(xx, bb, ss, 0, penalty_factor);
    case {2, 6}
        % Bisection on lambda for ||D y + b||^2 = SmoothnessFactor; the
        % smoothness cost decreases with lambda. A segment already smooth
        % enough at lambda = 0 is not smoothed. Mode 6 then takes the
        % factor of the sweep with the smallest total (smoothness +
        % fidelity) cost
        lambda = bisect_factor(true, xx, bb, ss, SmoothnessFactor, penalty_factor0, ACCURACY, MAX_ITERATION);
        cc = cost_lambda(xx, bb, ss, 0, lambda);
        ee = cost_gamma(xx, bb, ss, 0, 1/lambda);
        sweep = sweep_points(lambda, LCurveSweepFactor, LCurveSweepLength);
        for pp = 1 : LCurveSweepLength
            L_curveC(pp) = cost_lambda(xx, bb, ss, 0, sweep(pp));
            L_curveE(pp) = cost_gamma(xx, bb, ss, 0, 1 / sweep(pp));
        end
        if mode == 6
            [~, ind] = min(L_curveC + L_curveE);
            lambda = sweep(ind);
        end
        penalty_factor = forget(lambda, penalty_factor0, FORGETTING_FACTOR, false);
    case {3, 7}
        % Bisection on gamma for ||x - y||^2 = N*SmoothnessFactor (noise
        % variance per sample); the fidelity cost decreases with gamma. If
        % even maximal smoothing (gamma = 0) stays within the noise level,
        % gamma = 0 (lambda = Inf). Mode 7 then sweeps gamma
        gamma = bisect_factor(false, xx, bb, ss, N * SmoothnessFactor, penalty_factor0, ACCURACY, MAX_ITERATION);
        cc = cost_gamma(xx, bb, ss, 0, gamma) / N;
        ee = cost_lambda(xx, bb, ss, 0, 1 / gamma);
        sweep = sweep_points(gamma, LCurveSweepFactor, LCurveSweepLength);
        for pp = 1 : LCurveSweepLength
            L_curveC(pp) = cost_gamma(xx, bb, ss, 0, sweep(pp)) / N;
            L_curveE(pp) = cost_lambda(xx, bb, ss, 0, 1 / sweep(pp));
        end
        if mode == 7
            [~, ind] = min(L_curveC + L_curveE);
            gamma = sweep(ind);
        end
        penalty_factor = forget(1 / gamma, penalty_factor0, FORGETTING_FACTOR, false); % lambda
    case 4 % naive lambda adaptation: lambda scaled by signorm / rms(xx)
        % Zero-energy convention: a ratio of 1 when both the segment and
        % the signal are zero (0/0); a zero segment of a nonzero signal
        % gives lambda = Inf
        if ~legacy && norm(xx) == 0 && signorm == 0
            penalty_factor = SmoothnessFactor;
        else
            penalty_factor = signorm * sqrt(N) / norm(xx) * SmoothnessFactor; % (gamma0/(sqrt(N/Nk)*norm(xx)/norm(x)));
        end
        penalty_factor = forget(penalty_factor, penalty_factor0, FORGETTING_FACTOR, legacy); % legacy: also with an infinite previous factor (NaN)
        cc = cost_lambda(xx, bb, ss, 0, penalty_factor);
        ee = cost_gamma(xx, bb, ss, 0, 1/penalty_factor);
    case 5 % naive gamma adaptation: gamma scaled by rms(xx) / signorm
        if ~legacy && norm(xx) == 0 && signorm == 0
            gamma = SmoothnessFactor; % zero-energy convention, as mode 4
        else
            gamma = 1 / signorm * sqrt(1 / N) * norm(xx) * SmoothnessFactor; % gamma0 * rms(xx) / signorm
        end
        if legacy
            penalty_factor = gamma; % legacy: gamma itself used as lambda
        else
            penalty_factor = 1 / gamma; % lambda
        end
        penalty_factor = forget(penalty_factor, penalty_factor0, FORGETTING_FACTOR, legacy); % legacy: also with an infinite previous factor (NaN)
        cc = cost_gamma(xx, bb, ss, 0, 1/penalty_factor)/N;
        ee = cost_lambda(xx, bb, ss, 0, penalty_factor);
    otherwise
        error('Invalid mode');
end

end

function p = forget(p, p0, ff, always)
% forget - Forgetting factor: blend of the new factor p with the previous
% segment's factor p0 when p0 is finite (ff = 0 keeps the previous factor,
% also for an infinite new one: not 0*Inf). always = true (legacy) applies
% the plain blend whatever p0 (NaN for Inf - Inf or 0*Inf).
if always
    p = ff * p + (1 - ff) * p0;
elseif ~isinf(p0)
    if ff == 0
        p = p0;
    else
        p = ff * p + (1 - ff) * p0;
    end
end
end

function sweep = sweep_points(c, fct, len)
% sweep_points - Linear L-curve sweep of len points over [c/fct, fct*c]
% around the factor c; all points Inf for an infinite factor.
if isinf(c)
    sweep = Inf(1, len);
else
    sweep = linspace(c / fct, fct * c, len);
end
end

function p = bisect_factor(is_lambda, x, b, s, target, p0, ACCURACY, MAX_ITERATION)
% bisect_factor - Root of the decreasing cost (cost_lambda if is_lambda,
% else cost_gamma, minus target) in p >= 0. When the target cannot be
% reached (the cost is still non-negative in the limit p -> Inf: the target
% is not above the irreducible cost), the target is applied to the
% reducible part of the cost (the cost minus the irreducible cost); Inf for
% a target <= 0. Returns 0 when the cost is already non-positive at p = 0;
% otherwise the bracket starts at [0, p0] (or [0, 1]
% when p0 is infinite or below the accuracy), is expanded by decades (at
% most MAX_ITERATION times; Inf if the root is still not bracketed) and is
% bisected to the accuracy or the iteration limit.
if is_lambda
    cost = @(p) cost_lambda(x, b, s, target, p);
else
    cost = @(p) cost_gamma(x, b, s, target, p);
end
c_inf = cost(Inf);
if c_inf >= 0
    if target <= 0
        p = Inf;
        return
    end
    full_cost = cost;
    irreducible = c_inf + target;
    cost = @(p) full_cost(p) - irreducible; % the target applies to the reducible part
end
if cost(0) <= 0
    p = 0;
    return
end
p_min = 0;
if isinf(p0) || p0 < ACCURACY
    p_max = 1;
else
    p_max = p0;
end
% Expand the bracket by decades until it contains the root
iteration_counter = 0;
while cost(p_max) > 0
    if iteration_counter >= MAX_ITERATION
        p = Inf;
        return
    end
    p_min = p_max;
    p_max = 10 * p_max;
    iteration_counter = iteration_counter + 1;
end
% bisection
iteration_counter = 0;
while abs(p_max - p_min) > ACCURACY && iteration_counter < MAX_ITERATION
    p_mid = (p_min + p_max) / 2;
    if cost(p_min) * cost(p_mid) <= 0
        p_max = p_mid;
    else
        p_min = p_mid;
    end
    iteration_counter = iteration_counter + 1;
end
p = (p_min + p_max) / 2;
end

function C = cost_gamma(x, b, s, sigma2, gamma)
% cost_gamma - Fidelity cost ||x - y||^2 of the regularized solution with
% gamma = 1/lambda, in the SVD coordinates of D, minus the target sigma2.
% Only the first min(length) components contribute: the components of x in
% the null space of D are not smoothed (x - y = 0 there). gamma = Inf
% (lambda = 0, y = x) gives 0.
if isinf(gamma)
    C = 0 - sigma2;
    return
end
n = min([length(x), length(b), length(s)]);
x = x(1:n);
b = b(1:n);
s = s(1:n);
num = s.^2.*x + s.*b;
den = gamma + s.^2;
r = zeros(size(num));
nz = den ~= 0; % den = 0 only where s = 0 and gamma = 0: x - y = 0 there (not 0/0)
r(nz) = num(nz)./den(nz);
C = sum(r.^2) - sigma2;
end

function C = cost_lambda(x, b, s, epsilon2, lambda)
% cost_lambda - Smoothness cost ||D y + b||^2 of the regularized solution
% with factor lambda, in the SVD coordinates of D, minus the target
% epsilon2. The paired components contribute ((s.*x + b)./(1 + lambda*s.^2)).^2:
% b.^2 for a zero singular value (whatever lambda), and 0 at lambda = Inf
% for a nonzero one. The entries of b beyond the paired ones (the part of b
% outside the range of a tall D, which no y can cancel) add their squared
% norm, a constant: the boundary residual.
n = min([length(x), length(b), length(s)]);
b_res = b(length(s) + 1 : end);
x = x(1:n);
b = b(1:n);
s = s(1:n);
den = ones(size(s));
nz = s ~= 0;
den(nz) = 1 + lambda.*s(nz).^2;
C = sum(((s.*x + b)./den).^2) + sum(b_res.^2) - epsilon2;
end
