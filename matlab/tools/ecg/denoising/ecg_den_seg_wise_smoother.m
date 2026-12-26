function [x_filtered, x_filtered1] = ecg_den_seg_wise_smoother(x, varargin)
% ecg_den_seg_wise_smoother - Implementation of the piece-wise ECG filter using smoothness priors.
%
%   The signal is split into consecutive segments of wlen samples, and
%   each segment is smoothed by penalized least squares with a smoothness
%   prior: the estimate y of the segment x minimizes
%     (x - y)' W (x - y) + lambda^2 * ||D y||^2,
%   where D is the finite difference matrix of order DiffOrder and W is the
%   identity (or a Hamming window that down-weights the segment borders),
%   i.e. y = (W + lambda^2 D'D) \ (W x). Smoothing segment by segment keeps
%   the linear systems small and allows a segment-dependent lambda, but the
%   segments are solved independently, so the first-round output is
%   discontinuous at the segment borders. A second round therefore smooths
%   segments shifted by half a segment, whose borders lie in the middle of
%   the first-round segments: each segment is extended by guardlen_l and
%   guardlen_u guard samples on each side, fixed to the first-round
%   estimate, which ties the second-round solution continuously to its
%   neighbors. With adapt, the second-round lambda is divided by the ratio
%   of the segment RMS to the whole-signal RMS, so high-energy segments
%   (e.g. QRS complexes) are smoothed less than the low-amplitude segments.
%
% Syntax:
%   [x_filtered, x_filtered1] = ecg_den_seg_wise_smoother(x, DiffOrder, wlen, lambda, guardlen_l, guardlen_u, adapt, withwindow)
%
% Inputs:
%   x: Matrix of input signal (channels x samples; any amplitude unit).
%   DiffOrder: Order of the finite difference in the smoothness prior
%       (>= 1). Default: 2, with a warning.
%   wlen: Segment length (samples). Default: ceil(T/10) (T: number of
%       samples), with a warning.
%   lambda: Smoothness regularization factor (dimensionless; the penalty is
%       lambda^2 * ||D y||^2). Default: 1.0, with a warning.
%   guardlen_l: Number of guard samples to the left of each segment in the
%       second round. Default: 3.
%   guardlen_u: Number of guard samples to the right of each segment in the
%       second round. Default: 3.
%   adapt: true for a segment-adaptive lambda in the second round,
%       lambda * RMS(x) / RMS(segment). Default: false.
%   withwindow: true to weight the data term of each segment with a
%       Hamming window. Default: false.
%
% Outputs:
%   x_filtered: Signal matrix after the second (border-correcting) round
%       of filtering (channels x samples; units of x).
%   x_filtered1: Signal matrix after the first round of filtering (has
%       discontinuities across segment borders; units of x).
%
% Requirements:
%   Signal Processing Toolbox, optional (hamming): only when withwindow is set
%
% Notes:
%   - Segments should be longer than DiffOrder. At the signal borders the
%     guard samples are clipped to the first or last sample.
%   - Zero-energy segments with adapt: the adaptive lambda of an all-zero
%     segment (a blanked or lead-off interval, zero padding) is infinite;
%     the segment is then given the limit of the solution as lambda -> Inf,
%     the minimum-norm least-squares solution of D y = -(D_l l + D_u u),
%     i.e. the smoothest segment that joins the first-round guard samples.
%     For an all-zero channel (0/0) the ratio is taken as 1 (the fixed
%     lambda) and the channel is returned as zeros.
%   - This is the fixed-lambda (optionally RMS-adapted) piece-wise smoother
%     of the reference; see ecg_den_seg_wise_smoother_adaptive for the
%     variant with a data-driven lambda per segment.
%
% Example:
%   % Smooth a noisy ECG sampled at fs Hz in 1 s segments, second-order
%   % prior, lambda = 10:
%   y = ecg_den_seg_wise_smoother(x, 2, round(fs), 10);
%
% References:
%   Sameni, R. (2017). Online filtering using piecewise smoothness priors:
%   Application to normal and abnormal electrocardiogram denoising. Signal
%   Processing, 133, 52-63 (Section 2). https://doi.org/10.1016/j.sigpro.2016.10.019
%
% Revision History:
%   2015: First release
%   2023: Renamed from deprecated version ECGSmoothingPriors and added
%       multichannel feature
%   2026: The second filtering round covers the last half segment (it was
%       left at zero). DiffOrder = 1 is supported (the difference matrices
%       were built with a row count that only fits DiffOrder >= 2); no
%       change for DiffOrder >= 2. The default-lambda warning shows the value.
%   2026: The right guard samples are clipped to the number of samples (they
%       were clipped to max(channels, samples))
%   2026 (v5.1.0): adapt = true with an all-zero segment or channel returned
%       NaN (an infinite or 0/0 adaptive lambda): a zero segment now gets
%       the limit solution for lambda -> Inf and a zero channel is returned
%       as zeros.
%
% Authors:
%   Reza Sameni, 2015-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Handle optional input arguments
if nargin > 1 && ~isempty(varargin{1})
    DiffOrder = varargin{1};
else
    DiffOrder = 2;
    warning(['Unspecified smoothness order set to: ', num2str(DiffOrder)]);
end

if nargin > 2 && ~isempty(varargin{2})
    wlen = varargin{2};
else
    wlen = ceil(size(x, 2)/10.0);
    warning(['Unspecified wlen set to: ', num2str(wlen)]);
end

if nargin > 3 && ~isempty(varargin{3})
    lambda = varargin{3};
else
    lambda = 1.0;
    warning(['Unspecified lambda set to: ', num2str(lambda)]);
end

if nargin > 4 && ~isempty(varargin{4})
    guardlen_l = varargin{4};
else
    guardlen_l = 3;
end

if nargin > 5 && ~isempty(varargin{5})
    guardlen_u = varargin{5};
else
    guardlen_u = 3;
end

if nargin > 6 && ~isempty(varargin{6})
    adapt = varargin{6};
else
    adapt = false;
end

if nargin > 7 && ~isempty(varargin{7})
    withwindow = varargin{7};
else
    withwindow = false;
end

N = size(x, 1); % Number of channels
T = size(x, 2); % Number of samples

x_filtered1 = zeros(N, T); % Initialize the matrix to store the results after the first round
x_filtered = zeros(N, T); % Initialize the matrix to store the results after the second round

% First-round knots (segment borders): every wlen samples, with the first
% and last samples added so the segments cover the whole signal
knots1 = 1 : round(wlen) : T;
if knots1(1) > 1
    knots1 = cat(2, 1, knots1);
end
if knots1(end) < T
    knots1 = cat(2, knots1, T);
end

% Second-round knots: shifted by half a segment, so the second-round
% borders fall in the middle of the first-round segments
knots2 = round(wlen / 2) : round(wlen) : T;

if knots2(1) > 1
    knots2 = cat(2, 1, knots2);
end
if knots2(end) < T
    knots2 = cat(2, knots2, T);
end

for ch = 1:N % Loop through each channel

    xx = x(ch, :)'; % Extract the data for the current channel

    % First round: independent smoothing of each segment (consecutive
    % segments share their border sample, which the later one overwrites)
    for n = 1:length(knots1) - 1
        indexes = knots1(n):knots1(n + 1); % Get the current segment
        indexes_len = length(indexes);
        I = speye(indexes_len); % Identity matrix for the current segment
        % Finite difference matrix of order DiffOrder ((L - DiffOrder) x L)
        Dd = spdiags(ones(indexes_len - DiffOrder, 1) * diff([zeros(1, DiffOrder) 1 zeros(1, DiffOrder)], DiffOrder), 0:DiffOrder, indexes_len - DiffOrder, indexes_len);

        % Penalized least squares: (W + lambda^2 D'D) y = W x
        if withwindow
            W = diag(hamming(length(I))); % Apply a Hamming window on each segment
        else
            W = I;
        end
        x_filtered1(ch, indexes) = (W + lambda^2 * (Dd' * Dd)) \ (W * xx(indexes));
    end

    % Second round: smooth the half-segment-shifted segments, with guard
    % samples on both sides fixed to the first-round estimate
    for n = 1:length(knots2) - 1
        indexes = knots2(n):knots2(n + 1); % Get the current segment
        indexes_len = length(indexes);
        I = speye(indexes_len); % Identity matrix for the current segment size

        % Difference matrix over [left guard, segment, right guard], split
        % into the columns acting on the guards (D_l, D_u) and on the
        % segment (D)
        Dd = spdiags(ones(indexes_len - DiffOrder + guardlen_l + guardlen_u, 1) * diff([zeros(1, DiffOrder) 1 zeros(1, DiffOrder)], DiffOrder), 0:DiffOrder, indexes_len + guardlen_l + guardlen_u - DiffOrder, indexes_len + guardlen_l + guardlen_u);
        D_l = Dd(:, 1:guardlen_l);
        D = Dd(:, guardlen_l + 1:end - guardlen_u);
        D_u = Dd(:, end - guardlen_u + 1:end);

        % Guard sample indexes, clipped to the signal borders
        indxl = indexes(1) - guardlen_l : indexes(1) - 1;
        indxl(indxl < 1) = 1;

        indxu = indexes(end) + 1 : indexes(end) + guardlen_u;
        indxu(indxu > T) = T;

        % Extract the guard samples
        l = x_filtered1(ch, indxl)';
        u = x_filtered1(ch, indxu)';

        % Adaptive lambda: lambda * RMS(x) / RMS(segment), less smoothing
        % on high-energy segments
        % (zero-energy convention: lambda for an all-zero channel, Inf for
        % a zero segment)
        lambda_adaptive = lambda; % Fixed version
        if adapt && norm(xx) > 0
            if norm(xx(indexes)) > 0
                lambda_adaptive = (lambda / (sqrt(T / indexes_len) * norm(xx(indexes)) / norm(xx))); % Adaptive version
            else
                lambda_adaptive = Inf;
            end
        end
        if isinf(lambda_adaptive)
            % Limit for lambda -> Inf on a zero segment: the minimum-norm
            % least-squares solution of D y = -(D_l l + D_u u)
            b = D_l(:, 1:length(l)) * l + D_u(:, 1:length(u)) * u;
            x_filtered(ch, indexes) = -pinv(full(D)) * b;
            continue
        end

        % Minimize (x - y)' W (x - y) + lambda^2 ||D_l l + D y + D_u u||^2
        % over y with the guards l, u fixed: the guard terms move to the
        % right-hand side
        if withwindow
            W = diag(hamming(length(I))); % Apply a Hamming window on each segment
        else
            W = I;
        end
        x_filtered(ch, indexes) = (W + lambda_adaptive^2 * (D' * D)) \ ...
            (W * xx(indexes) - lambda_adaptive^2 * (D' * D_l(:, 1:length(l))) * l - lambda_adaptive^2 * (D' * D_u(:, 1:length(u))) * u);
    end

end
