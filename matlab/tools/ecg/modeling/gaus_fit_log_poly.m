function p = gaus_fit_log_poly(t, x, threshold, num_iter)
% gaus_fit_log_poly - Closed-form fit of one Gaussian kernel, from a parabola fitted to the logarithm of the samples.
%
%   The logarithm of a Gaussian kernel is a parabola,
%
%       log(a exp(-(t - c)^2 / (2 b^2))) = c0 + c1 t + c2 t^2,
%       b = sqrt(-1 / (2 c2)),   c = -c1 / (2 c2),   a = exp(c0 - c1^2 / (4 c2)),
%
%   so the amplitude a, width b and center c follow from a linear
%   least-squares fit of the logarithm of the samples, without an initial
%   guess or iterations of a nonlinear solver (Caruana et al., 1986). The
%   logarithm amplifies the noise of the small samples; the regression is
%   therefore weighted by the squared samples and repeated with the squared
%   values of the fitted kernel as weights (Guo, 2011), and only the samples
%   of the wave above a fraction of its peak are used. The result is a fast
%   estimate of a well-sampled wave (for example a T or P wave on a removed
%   baseline), or the starting point of the maximum-likelihood fit gaus_fit.
%
% Syntax:
%   p = gaus_fit_log_poly(t, x)
%   p = gaus_fit_log_poly(t, x, threshold, num_iter)
%
% Inputs:
%   t: Sample times (vector, any orientation; any time unit).
%   x: Samples of one positive or negative wave on a zero baseline (vector,
%       same length as t; any amplitude unit). The polarity is that of the
%       sample of largest magnitude.
%   threshold (optional): Fraction of the peak, in [0, 1): the fit uses the
%       consecutive samples around the peak that exceed threshold times the
%       peak. Default 0.2.
%   num_iter (optional): Number of weighted regressions, >= 1 (1: weights
%       from the samples only). Default 5.
%
% Outputs:
%   p: [a; b; c] (3 x 1): amplitude a (units of x, signed), width b
%       (standard deviation) and center c (units of t), as the parameters of
%       gaus_val. NaN when fewer than three samples exceed the threshold or
%       the samples are not concave (no Gaussian fits them).
%
% Notes:
%   - The estimate is biased when the wave stands on an offset or overlaps
%     another wave, and its variance is above the Cramer-Rao bound, which
%     the least-squares fit gaus_fit reaches at a high signal-to-noise
%     ratio.
%   - Errors: 'gaus_fit_log_poly:size' (t and x of different lengths),
%     'gaus_fit_log_poly:threshold', 'gaus_fit_log_poly:num_iter'.
%   - The Python gaus_fit_log_poly gives the same results (as a 1-D array).
%
% Example:
%   t = (0 : 199) / 500;
%   x = 0.3 * exp(-(t - 0.2).^2 / (2 * 0.04^2));
%   p = gaus_fit_log_poly(t, x)   % [0.3; 0.04; 0.2]
%
% References:
%   R. A. Caruana, R. B. Searle, T. Heller and S. I. Shupack, "Fast
%   algorithm for the resolution of spectra," Analytical Chemistry, vol. 58,
%   no. 6, pp. 1162-1167, 1986, doi:10.1021/ac00297a041.
%
%   H. Guo, "A simple algorithm for fitting a Gaussian function," IEEE
%   Signal Processing Magazine, vol. 28, no. 5, pp. 134-137, 2011,
%   doi:10.1109/MSP.2011.941846.
%
% Revision History:
%   2021: First release.
%   2026 (v5.1.0): First version in OSET: the logarithm of the samples is
%       fitted (an offset of 3 was added to them, which biased the three
%       parameters); iteratively reweighted regression (Guo, 2011) on the
%       samples of the wave above a fraction of its peak.
%
% Authors:
%   Davood Fattahi, 2021
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(threshold), threshold = 0.2; end
if nargin < 4 || isempty(num_iter), num_iter = 5; end
t = double(t(:));
x = double(x(:));
if numel(t) ~= numel(x)
    error('gaus_fit_log_poly:size', 't and x should have the same length.');
end
if ~(threshold >= 0 && threshold < 1)
    error('gaus_fit_log_poly:threshold', 'threshold should be in [0, 1).');
end
if ~isscalar(num_iter) || num_iter ~= round(num_iter) || num_iter < 1
    error('gaus_fit_log_poly:num_iter', 'num_iter should be a positive integer.');
end
p = nan(3, 1);
if numel(x) < 3 || ~all(isfinite(x)) || ~all(isfinite(t))
    return
end

% Work on a positive wave
[~, peak] = max(abs(x));
if x(peak) >= 0, sgn = 1; else, sgn = -1; end
y = sgn * x;
if y(peak) <= 0
    return
end

% Consecutive samples around the peak above the threshold: the tails, where the logarithm
% amplifies the noise (or does not exist), and the neighboring waves are left out
above = y > threshold * y(peak);
first = peak;
while first > 1 && above(first - 1)
    first = first - 1;
end
last = peak;
while last < numel(y) && above(last + 1)
    last = last + 1;
end
if last - first + 1 < 3
    return
end
y = y(first : last);

% Centered and scaled time, for a well-conditioned regression
t0 = mean(t(first : last));
scale = max(t(first : last)) - min(t(first : last));
if ~(scale > 0)
    return
end
tn = (t(first : last) - t0) / scale;
log_y = log(y);
basis = [ones(size(tn)), tn, tn.^2];

% The noise of log(y) has a standard deviation proportional to 1 / y: weight the residuals
% by the amplitude, first of the samples, then of the fitted kernel
weight = y;
for it = 1 : num_iter %#ok<NASGU>
    c = (basis .* weight) \ (log_y .* weight);
    if ~(c(3) < 0)
        return % a Gaussian needs a downward parabola
    end
    weight = exp(basis * c);
end

% Amplitude, width and center from the parabola coefficients, back in the units of t
p(1) = sgn * exp(c(1) - c(2)^2 / (4 * c(3)));
p(2) = scale * sqrt(-0.5 / c(3));
p(3) = t0 - scale * c(2) / (2 * c(3));
end
