function [time_offset, amp_offset, amp_offset_mean] = signal_offset_image_xcorr(x_ref, x, num_levels, sigma, amp_range)
% signal_offset_image_xcorr - Time and amplitude offsets of a signal relative to a reference, by matching waveform images.
%
%   Each signal is drawn as a binary image (amplitude level x sample: one
%   pixel per sample, at the level of its amplitude), slightly blurred, and
%   the two offsets are the lags of the maximum of the two-dimensional
%   cross-correlation of the images. Every sample votes for an offset, so
%   missing segments, dropouts and outliers remove votes without biasing the
%   estimate, unlike the difference of the means or a one-dimensional
%   cross-correlation of signals with unknown offsets. It is used to compare
%   digitized or reconstructed signals with the original.
%
% Syntax:
%   [time_offset, amp_offset, amp_offset_mean] = signal_offset_image_xcorr(x_ref, x)
%   [time_offset, amp_offset, amp_offset_mean] = signal_offset_image_xcorr(x_ref, x, num_levels, sigma, amp_range)
%
% Inputs:
%   x_ref: Reference signal, a row or column vector; NaN where missing.
%   x: Signal, a row or column vector of any length, at the sampling
%       frequency and in the unit of x_ref; NaN where missing. Mark the
%       dropouts as NaN: a run of a constant value is matched as part of
%       the signal.
%   num_levels (optional): Number of amplitude levels of the images, at
%       least 2. Default 512. The resolution of amp_offset is the amplitude
%       range divided by num_levels - 1.
%   sigma (optional): Standard deviation of the Gaussian blur of the
%       images, in pixels (samples and levels): the tolerance of the match
%       to noise. Default 0.5; 0: no blur.
%   amp_range (optional): Amplitude range [min max] of the levels, in the
%       unit of the signals; the samples outside it are ignored in the
%       three outputs. Default []: the range of the finite samples of both
%       signals. [] takes the default of any optional input.
%
% Outputs:
%   time_offset: Delay of x relative to x_ref in samples:
%       x(n + time_offset) matches x_ref(n).
%   amp_offset: Amplitude of x minus that of x_ref (unit of the signals),
%       from the cross-correlation, a multiple of the level spacing.
%   amp_offset_mean: The same offset as the mean difference of the
%       overlapping samples after the time alignment, over the pairs whose
%       two samples are inside the amplitude range: not quantized, but
%       sensitive to the outliers inside the range. NaN without such a pair.
%
% Notes:
%   - The images have num_levels rows and one column per sample, and the
%     correlation is computed with two-dimensional FFTs of
%     (2 num_levels - 1) x (samples of x + samples of x_ref - 1) points:
%     reduce num_levels or cut long signals into segments to limit the
%     memory. When several offsets give the same largest correlation
%     (within a relative tolerance of 1e-9), the one with the smallest time
%     offset, then the smallest amplitude offset, is returned.
%   - Errors (identifier signal_offset_image_xcorr:<tag>): x_ref or x is
%     not a vector (input), or has no valid sample or no sample inside
%     amp_range (empty); num_levels (num_levels), sigma (sigma) or
%     amp_range (amp_range) out of range.
%
% Example:
%   x_ref = sin(2*pi*(0 : 199).^2/8000);  % rising frequency: one alignment
%   [time_offset, amp_offset, amp_offset_mean] = signal_offset_image_xcorr(x_ref, x_ref(31 : end) + 0.5)
%   % time_offset = -30, amp_offset = 0.5 (within the level spacing), amp_offset_mean = 0.5
%
% Revision History:
%   2024: First release (script for the comparison of digitized ECG images
%       with their signals)
%   2026 (v5.1.0): First version in OSET, in MATLAB and Python: missing
%       samples are NaN (they were zeros, which were matched as part of the
%       signal); the two signals can have different lengths; equal maxima
%       of the correlation are resolved by the smallest offsets.
%   2026 (v5.1.1): amp_range also applies to the mean offset; a signal
%       without a sample inside it is an error; the default range is that of
%       the finite samples.
%
% Authors:
%   Reza Sameni, 2024-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(num_levels), num_levels = 512; end
if nargin < 4 || isempty(sigma), sigma = 0.5; end
if nargin < 5, amp_range = []; end
if ~(isnumeric(x_ref) && isvector(x_ref) && isnumeric(x) && isvector(x))
    error('signal_offset_image_xcorr:input', 'x_ref and x must be vectors');
end
x_ref = double(x_ref(:)');
x = double(x(:)');
if ~(isscalar(num_levels) && num_levels == fix(num_levels) && num_levels >= 2)
    error('signal_offset_image_xcorr:num_levels', 'num_levels must be an integer of at least 2');
end
if ~(isscalar(sigma) && sigma >= 0)
    error('signal_offset_image_xcorr:sigma', 'sigma must be nonnegative (pixels)');
end
if ~(any(isfinite(x_ref)) && any(isfinite(x)))
    error('signal_offset_image_xcorr:empty', 'x_ref and x must each have a valid sample');
end
if isempty(amp_range)
    finite = [x_ref(isfinite(x_ref)) x(isfinite(x))];
    lo = min(finite);
    hi = max(finite);
else
    if numel(amp_range) ~= 2
        error('signal_offset_image_xcorr:amp_range', 'amp_range must be [min, max]');
    end
    lo = double(amp_range(1));
    hi = double(amp_range(2));
end
if ~(hi > lo)
    error('signal_offset_image_xcorr:amp_range', 'the amplitude range is empty');
end
step = (hi - lo)/(num_levels - 1);

% Samples used by the images and by the mean difference: inside the range, not NaN
in_ref = x_ref >= lo & x_ref <= hi;
in_x = x >= lo & x <= hi;
if ~(any(in_ref) && any(in_x))
    error('signal_offset_image_xcorr:empty', 'x_ref and x must each have a sample inside amp_range');
end

% Joint search of the time and amplitude shifts: two-dimensional cross-correlation of the
% images, by FFT; entry (i, j) is the lag i - 1 (levels) and j - 1 (samples), negative lags wrapped
rows = 2*num_levels - 1;
cols = numel(x) + numel(x_ref) - 1;
c = real(ifft2(fft2(waveform_image(x, in_x, lo, step, num_levels, sigma), rows, cols) ...
    .*conj(fft2(waveform_image(x_ref, in_ref, lo, step, num_levels, sigma), rows, cols))));
[i, j] = find(c >= max(c(:))*(1 - 1e-9));
level_lag = i - 1;
level_lag(level_lag >= num_levels) = level_lag(level_lag >= num_levels) - rows;
lag = j - 1;
lag(lag >= numel(x)) = lag(lag >= numel(x)) - cols;

% Equal maxima (rounding errors of the FFT included): the smallest time, then amplitude, offset
[~, order] = sortrows([abs(lag), abs(level_lag), lag, level_lag]);
time_offset = lag(order(1));
amp_offset = level_lag(order(1))*step;

% Amplitude offset without quantization, over the aligned samples
n = max(1, 1 - time_offset) : min(numel(x_ref), numel(x) - time_offset);
n = n(in_x(n + time_offset) & in_ref(n));
d = x(n + time_offset) - x_ref(n);
if isempty(d)
    amp_offset_mean = NaN;
else
    amp_offset_mean = mean(d);
end
end

function out = waveform_image(v, used, lo, step, num_levels, sigma)
% Binary image of the samples of a signal selected by used (level x sample), blurred by a separable Gaussian kernel
out = zeros(num_levels, numel(v));
n = find(used);  % the other samples leave an empty column
out(sub2ind(size(out), floor((v(n) - lo)/step + 0.5) + 1, n)) = 1;
if sigma > 0
    % Kernel of 2 ceil(2 sigma) + 1 samples, borders replicated
    half = ceil(2*sigma);
    g = exp(-(-half : half).^2/(2*sigma^2));
    g = g/sum(g);
    padded = out([ones(1, half), 1 : end, end*ones(1, half)], [ones(1, half), 1 : end, end*ones(1, half)]);
    out = conv2(g(:), g, padded, 'valid');
end
end
