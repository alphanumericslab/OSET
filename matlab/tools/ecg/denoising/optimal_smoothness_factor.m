function [penalty_factor, cc, ee, L_curveC, L_curveE] = optimal_smoothness_factor(xx, bb, ss, mode, SmoothnessFactor, penalty_factor0, signorm, ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, LCurveSweepLength, LCurveSweepFator, legacy)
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
%     ||D y + b||^2 = sum(((ss.*xx + bb) ./ (1 + lambda*ss.^2)).^2),
%     ||x - y||^2   = sum(((ss.^2.*xx + ss.*bb) ./ (gamma + ss.^2)).^2),
%   so they are evaluated without solving the linear system. The factor is
%   chosen according to mode:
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
%   [penalty_factor, cc, ee, L_curveC, L_curveE] = optimal_smoothness_factor(xx, bb, ss, mode, SmoothnessFactor, penalty_factor0, signorm, ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, LCurveSweepLength, LCurveSweepFator)
%   [...] = optimal_smoothness_factor(..., LCurveSweepFator, legacy)
%
% Inputs:
%   xx: Segment rotated by the right singular vectors of D (V'*x, vector; any
%       amplitude unit, the units of x).
%   bb: Boundary term rotated by the left singular vectors of D (U'*b,
%       vector; zeros without boundary conditions).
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
%         [lambda/LCurveSweepFator, LCurveSweepFator*lambda].
%       - Mode 7: as mode 3, then the same sweep on gamma.
%   SmoothnessFactor: The user-specified smoothness factor (see mode):
%       dimensionless in modes 0, 1, 4 and 5 (for a finite-difference D),
%       (units of x)^2 in modes 2, 3, 6 and 7 (mode 2 and 6: units of D*x
%       squared for another D).
%   penalty_factor0: Factor of the previous segment (Inf if none); used by
%       the forgetting factor and as the initial bisection bracket.
%   signorm: RMS level of the whole signal (units of x), the reference of
%       modes 4 and 5.
%   ACCURACY: Convergence accuracy of the bisection.
%   MAX_ITERATION: Maximum number of bisection iterations.
%   FORGETTING_FACTOR: Forgetting factor, 0 to 1 (1: no memory): the
%       returned factor is FORGETTING_FACTOR*factor +
%       (1 - FORGETTING_FACTOR)*penalty_factor0 when penalty_factor0 is
%       finite (not applied in modes 0 and 1).
%   LCurveSweepLength: Number of points of the L-curve sweep (modes 6 and 7
%       need >= 1; 0 for no sweep in the other modes).
%   LCurveSweepFator: Range factor of the L-curve sweep (> 1).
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
%   L_curveC: The cost cc along the L-curve sweep (1 x LCurveSweepLength;
%       zeros in modes 0, 1, 4 and 5).
%   L_curveE: The cost ee along the L-curve sweep.
%
% Notes:
%   - cc and ee are evaluated at the returned factor in modes 0, 1, 4 and 5,
%     and at the bisection solution (before the forgetting factor and the
%     L-curve selection) in modes 2, 3, 6 and 7.
%   - Modes 6 and 7 select the factor on the L-curve sweep and therefore need
%     LCurveSweepLength >= 1 (error otherwise).
%   - In modes 2 and 6, a segment already smoother than the target gives
%     lambda = 0 (no smoothing); in modes 3 and 7, a segment whose maximal
%     smoothing already meets the noise target gives gamma = 0 (lambda = Inf).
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
%       input legacy (default false) keeps the former behaviour of both.
%       A zero singular value in ss (a component in the null space of D,
%       e.g. the DC term of a DCT basis) no longer makes the fidelity cost
%       NaN at gamma = 0 (0/0): it contributes 0, so the bisection of modes
%       3 and 7 converges to the discrepancy factor (with a NaN it returned
%       gamma = 1, lambda = 1, whatever the noise level).
%
% Authors:
%   Reza Sameni, 2015-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 13 || isempty(legacy)
    legacy = false;
end

switch mode
    case 0
        penalty_factor = SmoothnessFactor; % lambda
        cc = cost_lambda(xx, bb, ss, 0, penalty_factor);
        ee = cost_gamma(xx, bb, ss, 0, 1/penalty_factor);
        L_curveC = zeros(1, LCurveSweepLength);
        L_curveE = zeros(1, LCurveSweepLength);
    case 1
        penalty_factor = 1/SmoothnessFactor; % lambda = 1/gamma
        cc = cost_gamma(xx, bb, ss, 0, SmoothnessFactor)/length(xx); % gamma = 1/penalty_factor
        ee = cost_lambda(xx, bb, ss, 0, penalty_factor);
        L_curveC = zeros(1, LCurveSweepLength);
        L_curveE = zeros(1, LCurveSweepLength);
    case 2
        % Bisection on lambda for ||D y + b||^2 = SmoothnessFactor; the
        % smoothness cost decreases with lambda. A segment already smooth
        % enough at lambda = 0 is not smoothed.
        if (cost_lambda(xx, bb, ss, SmoothnessFactor, 0) <= 0)
            lambda = 0;
        else
            min_lambda = 0;
            if (isinf(penalty_factor0))
                max_lambda = 1;
            elseif (penalty_factor0 >= ACCURACY)
                max_lambda = penalty_factor0;
            else
                max_lambda = 1;
            end
            % Expand the bracket by decades until it contains the root
            while (cost_lambda(xx, bb, ss, SmoothnessFactor, max_lambda) > 0)
                min_lambda = max_lambda;
                max_lambda = 10 * max_lambda;
            end
            % bisection
            iteration_counter = 0;
            while (abs(max_lambda - min_lambda) > ACCURACY  && iteration_counter < MAX_ITERATION)
                mid_lambda = (min_lambda + max_lambda) / 2;
                c_min = cost_lambda(xx, bb, ss, SmoothnessFactor, min_lambda);
                c_mid = cost_lambda(xx, bb, ss, SmoothnessFactor, mid_lambda);
                if (c_min * c_mid <= 0)
                    max_lambda = mid_lambda;
                else
                    min_lambda = mid_lambda;
                end
                iteration_counter = iteration_counter + 1;
            end
            lambda = (min_lambda + max_lambda) / 2;
        end
        penalty_factor = lambda;
        if (~isinf(penalty_factor0))
            penalty_factor = FORGETTING_FACTOR * penalty_factor + (1 - FORGETTING_FACTOR) * penalty_factor0;
        end
        cc = cost_lambda(xx, bb, ss, 0, lambda);
        ee = cost_gamma(xx, bb, ss, 0, 1/lambda);
        sweep = linspace(lambda / LCurveSweepFator, LCurveSweepFator * lambda, LCurveSweepLength);
        L_curveC = zeros(1, LCurveSweepLength);
        L_curveE = zeros(1, LCurveSweepLength);
        for pp = 1 : LCurveSweepLength
            L_curveC(pp) = cost_lambda(xx, bb, ss, 0, sweep(pp));
            L_curveE(pp) = cost_gamma(xx, bb, ss, 0, 1 / sweep(pp));
        end
    case 3
        % Bisection on gamma for ||x - y||^2 = N*SmoothnessFactor (noise
        % variance per sample); the fidelity cost decreases with gamma. If
        % even maximal smoothing (gamma = 0) stays within the noise level,
        % gamma = 0 (lambda = Inf).
        if (cost_gamma(xx, bb, ss, length(xx) * SmoothnessFactor, 0) <= 0)
            gamma = 0;
        else
            min_gamma = 0;
            if (isinf(penalty_factor0))
                max_gamma = 1;
            elseif (penalty_factor0 >= ACCURACY)
                max_gamma = penalty_factor0;
            else
                max_gamma = 1;
            end
            % Expand the bracket by decades until it contains the root
            while (cost_gamma(xx, bb, ss, length(xx) * SmoothnessFactor, max_gamma) > 0)
                min_gamma = max_gamma;
                max_gamma = 10 * max_gamma;
            end
            % bisection
            iteration_counter = 0;
            while (abs(max_gamma - min_gamma) > ACCURACY && iteration_counter < MAX_ITERATION)
                mid_gamma = (min_gamma + max_gamma) / 2;
                c_min = cost_gamma(xx, bb, ss, length(xx) * SmoothnessFactor, min_gamma);
                c_mid = cost_gamma(xx, bb, ss, length(xx) * SmoothnessFactor, mid_gamma);
                if (c_min * c_mid <= 0)
                    max_gamma = mid_gamma;
                else
                    min_gamma = mid_gamma;
                end
                iteration_counter = iteration_counter + 1;
            end
            gamma = (min_gamma + max_gamma) / 2;
        end
        penalty_factor = 1 / gamma; % lambda
        if (~isinf(penalty_factor0))
            penalty_factor = FORGETTING_FACTOR * penalty_factor + (1 - FORGETTING_FACTOR) * penalty_factor0;
        end
        cc = cost_gamma(xx, bb, ss, 0, gamma) / length(xx);
        ee = cost_lambda(xx, bb, ss, 0, 1 / gamma);
        sweep = linspace(gamma / LCurveSweepFator, LCurveSweepFator * gamma, LCurveSweepLength);
        L_curveC = zeros(1, LCurveSweepLength);
        L_curveE = zeros(1, LCurveSweepLength);
        for pp = 1 : LCurveSweepLength
            L_curveC(pp) = cost_gamma(xx, bb, ss, 0, sweep(pp)) / length(xx);
            L_curveE(pp) = cost_lambda(xx, bb, ss, 0, 1 / sweep(pp));
        end
    case 4 % naive lambda adaptation: lambda scaled by signorm / rms(xx)
        penalty_factor = signorm * sqrt(length(xx)) / norm(xx) * SmoothnessFactor; % (gamma0/(sqrt(N/Nk)*norm(xx)/norm(x)));
        if legacy || ~isinf(penalty_factor0) % legacy: also with an infinite previous factor (NaN)
            penalty_factor = FORGETTING_FACTOR * penalty_factor + (1 - FORGETTING_FACTOR) * penalty_factor0;
        end
        cc = cost_lambda(xx, bb, ss, 0, penalty_factor);
        ee = cost_gamma(xx, bb, ss, 0, 1/penalty_factor);
        L_curveC = zeros(1, LCurveSweepLength);
        L_curveE = zeros(1, LCurveSweepLength);
    case 5 % naive gamma adaptation: gamma scaled by rms(xx) / signorm
        gamma = 1 / signorm * sqrt(1 / length(xx)) * norm(xx) * SmoothnessFactor; % gamma0 * rms(xx) / signorm
        if legacy
            penalty_factor = gamma; % legacy: gamma itself used as lambda
        else
            penalty_factor = 1 / gamma; % lambda
        end
        if legacy || ~isinf(penalty_factor0) % legacy: also with an infinite previous factor (NaN)
            penalty_factor = FORGETTING_FACTOR * penalty_factor + (1 - FORGETTING_FACTOR) * penalty_factor0;
        end
        cc = cost_gamma(xx, bb, ss, 0, 1/penalty_factor)/length(xx);
        ee = cost_lambda(xx, bb, ss, 0, penalty_factor);
        L_curveC = zeros(1, LCurveSweepLength);
        L_curveE = zeros(1, LCurveSweepLength);
    case 6 % L-curve based lambda: bisection as in mode 2, then a sweep around it
        if LCurveSweepLength < 1
            error('optimal_smoothness_factor:LCurveSweepLength', 'Modes 6 and 7 need LCurveSweepLength >= 1');
        end
        if (cost_lambda(xx, bb, ss, SmoothnessFactor, 0) <= 0)
            lambda = 0;
        else
            min_lambda = 0;
            if (isinf(penalty_factor0))
                max_lambda = 1;
            elseif (penalty_factor0 >= ACCURACY)
                max_lambda = penalty_factor0;
            else
                max_lambda = 1;
            end
            while (cost_lambda(xx, bb, ss, SmoothnessFactor, max_lambda) > 0)
                min_lambda = max_lambda;
                max_lambda = 10 * max_lambda;
            end
            % bisection
            iteration_counter = 0;
            while (abs(max_lambda - min_lambda) > ACCURACY  && iteration_counter < MAX_ITERATION)
                mid_lambda = (min_lambda + max_lambda) / 2;
                c_min = cost_lambda(xx, bb, ss, SmoothnessFactor, min_lambda);
                c_mid = cost_lambda(xx, bb, ss, SmoothnessFactor, mid_lambda);
                if (c_min * c_mid <= 0)
                    max_lambda = mid_lambda;
                else
                    min_lambda = mid_lambda;
                end
                iteration_counter = iteration_counter + 1;
            end
            lambda = (min_lambda + max_lambda) / 2;
        end
        cc = cost_lambda(xx, bb, ss, 0, lambda);
        ee = cost_gamma(xx, bb, ss, 0, 1 / lambda);
        sweep = linspace(lambda / LCurveSweepFator, LCurveSweepFator * lambda, LCurveSweepLength);
        L_curveC = zeros(1, LCurveSweepLength);
        L_curveE = zeros(1, LCurveSweepLength);
        for pp = 1 : LCurveSweepLength
            L_curveC(pp) = cost_lambda(xx, bb, ss, 0, sweep(pp));
            L_curveE(pp) = cost_gamma(xx, bb, ss, 0, 1 / sweep(pp));
        end
        % Factor of the sweep with the smallest total (smoothness + fidelity) cost
        sm = L_curveC + L_curveE;
        [~, ind] = min(sm);
        penalty_factor = sweep(ind);
        if (~isinf(penalty_factor0))
            penalty_factor = FORGETTING_FACTOR * penalty_factor + (1 - FORGETTING_FACTOR) * penalty_factor0;
        end
    case 7 % L-curve based gamma: bisection as in mode 3, then a sweep around it
        if LCurveSweepLength < 1
            error('optimal_smoothness_factor:LCurveSweepLength', 'Modes 6 and 7 need LCurveSweepLength >= 1');
        end
        if (cost_gamma(xx, bb, ss, length(xx) * SmoothnessFactor, 0) <= 0)
            gamma = 0;
        else
            min_gamma = 0;
            if (isinf(penalty_factor0))
                max_gamma = 1;
            elseif (penalty_factor0 >= ACCURACY)
                max_gamma = penalty_factor0;
            else
                max_gamma = 1;
            end
            while (cost_gamma(xx, bb, ss, length(xx) * SmoothnessFactor, max_gamma) > 0)
                min_gamma = max_gamma;
                max_gamma = 10 * max_gamma;
            end
            % bisection
            iteration_counter = 0;
            while (abs(max_gamma - min_gamma) > ACCURACY && iteration_counter < MAX_ITERATION)
                mid_gamma = (min_gamma + max_gamma) / 2;
                c_min = cost_gamma(xx, bb, ss, length(xx) * SmoothnessFactor, min_gamma);
                c_mid = cost_gamma(xx, bb, ss, length(xx) * SmoothnessFactor, mid_gamma);
                if (c_min * c_mid <= 0)
                    max_gamma = mid_gamma;
                else
                    min_gamma = mid_gamma;
                end
                iteration_counter = iteration_counter + 1;
            end
            gamma = (min_gamma + max_gamma) / 2;
        end
        penalty_factor = 1 / gamma; % lambda
        if (~isinf(penalty_factor0))
            penalty_factor = FORGETTING_FACTOR * penalty_factor + (1 - FORGETTING_FACTOR) * penalty_factor0;
        end
        cc = cost_gamma(xx, bb, ss, 0, gamma) / length(xx);
        ee = cost_lambda(xx, bb, ss, 0, 1 / gamma);
        sweep = linspace(gamma / LCurveSweepFator, LCurveSweepFator * gamma, LCurveSweepLength);
        L_curveC = zeros(1, LCurveSweepLength);
        L_curveE = zeros(1, LCurveSweepLength);
        for pp = 1 : LCurveSweepLength
            L_curveC(pp) = cost_gamma(xx, bb, ss, 0, sweep(pp)) / length(xx);
            L_curveE(pp) = cost_lambda(xx, bb, ss, 0, 1 / sweep(pp));
        end
        sm = L_curveC + L_curveE;
        [~, ind] = min(sm);
        penalty_factor = 1 / sweep(ind); % lambda
        if (~isinf(penalty_factor0))
            penalty_factor = FORGETTING_FACTOR * penalty_factor + (1 - FORGETTING_FACTOR) * penalty_factor0;
        end
    otherwise
        error('Invalid mode');
end

end

function C = cost_gamma(x, b, s, sigma2, gamma)
% cost_gamma - Fidelity cost ||x - y||^2 of the regularized solution with
% gamma = 1/lambda, in the SVD coordinates of D, minus the target sigma2.
% Only the first min(length) components contribute: the components of x in
% the null space of D are not smoothed (x - y = 0 there).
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
% epsilon2.
n = min([length(x), length(b), length(s)]);
x = x(1:n);
b = b(1:n);
s = s(1:n);
C = sum(((s.*x + b)./(1 + lambda.*s.^2)).^2) - epsilon2;
end
