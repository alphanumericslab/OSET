function [e, n] = adaptive_filter_lms(x, delay, taps, mu)
% adaptive_filter_lms - LMS adaptive noise canceller / line enhancer with a delayed self-reference.
%
%   Adapts an L-tap FIR filter, sample by sample with the least-mean-squares
%   (LMS) rule, to predict the signal from its own past delayed by 'delay'
%   samples (Widrow et al., 1975). At sample i the filter output is
%
%       n(i) = sum_k w(k+1) * x(i - delay - k),   k = 0, ..., L-1
%       e(i) = x(i) - n(i)
%
%   and the weights follow the steepest descent of e(i)^2:
%
%       w <- w + 2*mu*e(i)*[x(i - delay); x(i - delay - 1); ...; x(i - delay - L + 1)]
%
%   The delay decorrelates the broadband part of x from the reference while
%   the periodic (narrowband) part stays correlated with it. The filter
%   therefore learns to predict only the periodic component: n is the periodic
%   part and e the unpredictable (broadband) part. Typical uses are removing
%   powerline or other periodic interference from a biosignal, or enhancing a
%   periodic component buried in broadband noise.
%
% Syntax:
%   [e, n] = adaptive_filter_lms(x, delay, taps, mu)
%
% Inputs:
%   x: Input signal (vector, any orientation; any amplitude unit).
%   delay: Delay of the reference signal (the signal itself), in samples,
%       integer >= 0. It should exceed the correlation length of the broadband
%       part; delay = 0 makes the filter reproduce x itself.
%   taps: Number of filter taps L (positive integer).
%   mu: Adaptation rate (step size, positive scalar; units of 1/x^2, since
%       the weights are dimensionless). Larger values track faster with more
%       misadjustment; mu must be small with respect to 1/(L*power of x) for
%       the update to remain stable, so the same mu adapts differently to the
%       same record in another amplitude unit.
%
% Outputs:
%   e: Residual x - n (row vector, same length and units as x).
%   n: Filter output, the prediction of x from the delayed reference (row
%       vector, same length and units as x).
%
% Modes of operation:
%   Noise canceller (signal in periodic noise):
%       e = output (cleaned signal), n = periodic noise estimate
%   Adaptive line enhancer (periodic signal in noise):
%       e = noise, n = output (enhanced periodic signal)
%
% Notes:
%   - Samples before the start of the record (index < 1) are taken as zero.
%   - The weights start at ones(L, 1), not zeros, so the first output samples
%     carry a transient of the order of the sum of L reference samples until
%     the weights adapt.
%   - Outputs are row vectors whatever the input orientation.
%
% Example:
%   % Separate a 50 Hz interference (n) from broadband noise (e).
%   fs = 500; t = (0 : 10*fs - 1) / fs;
%   x = 0.5 * sin(2*pi*50*t) + 0.1 * randn(size(t));
%   [e, n] = adaptive_filter_lms(x, 5, 20, 1e-3);
%
% References:
%   B. Widrow, J. R. Glover, J. M. McCool, J. Kaunitz, C. S. Williams,
%   R. H. Hearn, J. R. Zeidler, E. Dong and R. C. Goodlin, "Adaptive noise
%   cancelling: Principles and applications," Proceedings of the IEEE,
%   vol. 63, no. 12, pp. 1692-1716, 1975, doi:10.1109/PROC.1975.10036.
%
% Revision History:
%   2007: First release.
%   2018: Updated.
%   2023: Renamed from deprecated version AdaptiveFilter().
%   2026: Renamed from adaptive_filter (purpose-based names); adaptive_filter
%       remains as a deprecated wrapper.
%   2026: Fixed the reference indexing: tap k now sees x(i - delay - k); it
%       saw x(i - delay - L + 1 - k), an effective delay of delay + L - 1 (the
%       old results are those of delay + L - 1 with the new code).
%
% Authors:
%   Reza Sameni, 2007-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET


x = x(:);   % Ensure input is a column vector
% Delayed reference, zero-padded so that xref(m) = x(m - delay - taps + 1):
% the L taps of every sample then index inside it (zero before the start)
xref = [zeros(delay+taps-1, 1); x(1:end-delay)];
w = ones(taps, 1);   % Initial weights: all ones

n = zeros(size(x));   % Initialize noise signal
e = zeros(size(x));   % Initialize output signal

% Sample-by-sample LMS: predict, compute the error, step along -grad(e(i)^2)
for i = 1:length(x)
    xr = xref(i+taps-1 : -1 : i);   % [x(i-delay); x(i-delay-1); ...; x(i-delay-taps+1)]
    n(i) = w(:)' * xr;   % Filtered reference signal (noise)
    e(i) = x(i) - n(i);   % Output signal (residual or enhanced)
    w = w + 2 * mu * e(i) * xr;   % Update filter coefficients using LMS algorithm
end

n = n(:)';   % Row-vector outputs
e = e(:)';
