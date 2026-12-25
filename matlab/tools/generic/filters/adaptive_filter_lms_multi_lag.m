function [e, n] = adaptive_filter_lms_multi_lag(x, mindelay, maxdelay, taps, mu)
% adaptive_filter_lms_multi_lag - Adaptive Noise-Canceller/Line-Enhancer with variable delay line length.
%
%   Runs a bank of LMS adaptive filters on the same signal, one per reference delay
%   d = mindelay, ..., maxdelay. Each filter predicts x(i) from a delayed copy of the signal itself
%   (the reference), n_d(i) = sum_k w_d(k+1) x(i - d - k), and outputs the prediction error
%   e_d(i) = x(i) - n_d(i). Components that stay correlated over the delay (periodic interference
%   such as powerline noise, or a periodic signal) are predictable and appear in n; broadband
%   components decorrelate over the delay and remain in e. At each sample, the delay whose residual
%   |e_d(i)| is smallest is selected, and its residual drives the LMS update of all the filters:
%       w_d <- w_d + 2*mu*e_best(i)*[x(i - d); x(i - d - 1); ...; x(i - d - L + 1)].
%   Scanning a range of delays lets the user pick the delay that best decorrelates the
%   broadband part of the signal from the periodic part (adaptive line enhancement).
%
% Syntax:
%   [e, n] = adaptive_filter_lms_multi_lag(x, mindelay, maxdelay, taps, mu)
%
% Inputs:
%   x: Input signal (vector, any orientation; any amplitude unit).
%   mindelay: Minimum delay in samples of the reference signal, integer >= 0.
%   maxdelay: Maximum delay in samples of the reference signal, integer >= mindelay.
%   taps: Number of filter taps L.
%   mu: Step size or adaptation rate (small positive value, in units of 1/x^2; for this LMS
%       update a common stability guideline is mu < 1/(L * mean(x.^2))).
%
% Outputs:
%   e: Residual signals, T x D matrix (T = length(x), D = maxdelay - mindelay + 1); column j is the
%       filter of delay mindelay + j - 1 (enhanced or residual signal; units of x).
%   n: Filtered reference signals, T x D (noise or enhanced signal; units of x).
%
% Modes of operation:
%   Noise Canceller (Signal in periodic noise):
%       e = output, n = noise
%   Adaptive Line Enhancement Algorithm (Periodic signal in noise):
%       e = noise, n = output
%
% Notes:
%   Reference samples seen by the taps: at sample i, tap k (k = 0, ..., L-1) of the filter of delay d
%   multiplies x(i - d - k), i.e. the same reference samples as adaptive_filter_lms(x, d, taps, mu).
%   Samples before the start of the record (index < 1) are zero. All weights start at ones. With
%   mindelay = maxdelay = d the output equals that of adaptive_filter_lms(x, d, taps, mu), as a
%   column, to rounding.
%
% References:
%   Widrow B, Glover JR, McCool JM, Kaunitz J, Williams CS, Hearn RH, Zeidler JR, Dong E,
%   Goodlin RC. Adaptive noise cancelling: Principles and applications. Proceedings of the IEEE,
%   63(12):1692-1716, 1975, doi:10.1109/PROC.1975.10036.
%
% Revision History:
%   2007: First release
%   2018: Updated
%   2023: Renamed from deprecated version AdaptiveFilterMultipleDelay()
%   2026: Renamed from adaptive_filter_multi_lag (purpose-based names); adaptive_filter_multi_lag
%       remains as a deprecated wrapper
%   2026: Fixed the reference indexing: tap k of delay d now sees x(i - d - k); it saw
%       x(i - d - L + 1 - k), an effective delay of d + L - 1
%
% Authors:
%   Reza Sameni, 2020-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET


x = x(:);   % Ensure input is a column vector
delay = mindelay : maxdelay;   % Generate a range of delay values
xref = zeros(length(delay), length(x) + taps - 1);   % Initialize reference signal matrix

% Delayed reference of each delay value, front-padded with taps - 1 extra zeros so that the tap
% window of the first samples needs no special case: xref(j, m) = x(m - delay(j) - taps + 1)
for i = 1:length(delay)
    xref(i,:) = [zeros(delay(i) + taps - 1, 1); x(1:end-delay(i))];
end

w = ones(length(delay), taps);   % Initialize filter coefficients matrix

n = zeros(length(delay), length(x));   % Initialize noise signal matrix
e = zeros(length(delay), length(x));   % Initialize output signal matrix

% Sample-by-sample LMS: predict every delay, select the best one, update all the filters
for i = 1:length(x)
    xr = xref(:, i+taps-1 : -1 : i);   % row j: [x(i-d_j), x(i-d_j-1), ..., x(i-d_j-taps+1)]
    n(:, i) = sum(w .* xr, 2);   % Filtered reference signal (noise)
    e(:, i) = x(i) * ones(length(delay), 1) - n(:, i);   % Output signal (residual or enhanced)
    % The delay with the smallest residual magnitude drives the common LMS update
    [~, I] = min(abs(e(:, i)));
    w = w + 2 * mu * e(I, i) * xr;   % Update filter coefficients using LMS algorithm
end

% Transpose noise signal and output signal to match dimensions
n = n.';
e = e.';
