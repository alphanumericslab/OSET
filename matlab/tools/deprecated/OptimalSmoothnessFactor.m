function [penalty_factor, cc, ee, L_curveC, L_curveE] = OptimalSmoothnessFactor(xx, bb, ss, mode, SmoothnessFactor, penalty_factor0, signorm, ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, LCurveSweepLength, LCurveSweepFator)
% OptimalSmoothnessFactor - Deprecated: use optimal_smoothness_factor instead.
%
%   Calls optimal_smoothness_factor with legacy = true: the implementation
%   before 2026 (mode 5 returns gamma, used as lambda by the smoothers). The
%   other modes are the same as optimal_smoothness_factor.
%
% Revision History:
%   2026: Calls optimal_smoothness_factor with legacy = true (matlab_issues
%       item 71).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('OptimalSmoothnessFactor has been deprecated. Use optimal_smoothness_factor instead.');
[penalty_factor, cc, ee, L_curveC, L_curveE] = optimal_smoothness_factor(xx, bb, ss, mode, SmoothnessFactor, penalty_factor0, signorm, ACCURACY, MAX_ITERATION, FORGETTING_FACTOR, LCurveSweepLength, LCurveSweepFator, true);
