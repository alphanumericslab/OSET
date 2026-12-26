function [data_out, data_out_smoothed] = outlier_filter_median(data_in, wlen, threshold, fc)
% outlier_filter_median - Outlier replacement by a conditional median filter, followed by lowpass smoothing.
%
%   A conditional (switching) median filter: unlike a plain median filter,
%   which replaces every sample, it replaces only the samples that deviate
%   from the centered sliding-window median by more than an absolute
%   threshold, and the NaN samples, by that local median; the other samples
%   are kept unchanged. The median ignores NaNs, so isolated spikes and gaps
%   are filled from their neighbors. Samples whose whole window is NaN stay
%   NaN in data_out; in the smoothed output they are replaced by the global
%   median of data_out before a zero-phase lowpass filter
%   (lp_filter_zero_phase) smooths the result. Typical uses are the
%   cleaning of beat-to-beat series (RR intervals, heart rate, QT) and other
%   slowly varying trends with occasional spikes or missing values.
%
% Syntax:
%   [data_out, data_out_smoothed] = outlier_filter_median(data_in, wlen, threshold, fc)
%
% Inputs:
%   data_in: Input data (vector in any orientation; any amplitude unit); may
%       contain outliers and NaNs. The outputs have the size of data_in.
%   wlen: Sliding window length (samples, odd; an even length is incremented
%       with a warning). The window is centered and shrinks at the borders.
%   threshold: Absolute deviation from the local median above which a sample
%       is an outlier (units of data_in).
%   fc: Cut-off frequency of the lowpass filter, normalized by the sampling
%       frequency.
%
% Outputs:
%   data_out: Data with the outliers replaced by the local median (NaN only
%       where the whole window is NaN; units of data_in).
%   data_out_smoothed: data_out after the lowpass filter (no NaN; units of
%       data_in).
%
% Requirements:
%   Signal Processing Toolbox (via lp_filter_zero_phase)
%
% Example:
%   [data_out, data_out_smoothed] = outlier_filter_median([1, 2, 100, 4, 5, NaN, 7, 8, 200], 3, 20, 0.2);
%   % RR-interval series (s): replace beats more than 0.2 s from the median of 5 beats
%   [rr_clean, rr_smooth] = outlier_filter_median(rr, 5, 0.2, 0.1);
%
% Revision History:
%   2024: First release
%   2026: Renamed from conditional_median_filter (purpose-based names); conditional_median_filter
%       remains as a deprecated wrapper
%   2026 (v5.1.0): Help: the vector may have any orientation and the outputs
%       have its size (no change here; the Python version raised an error for a
%       column).
%
% Authors:
%   Reza Sameni, 2024
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Step 1: Ensure the window length 'wlen' is odd (a centered window)

if mod(wlen, 2) == 0
    wlen = wlen + 1;
    warning('wlen needs to be odd, increasing it by 1')
end

% Step 2: Compute the sliding window median (NaNs ignored)
data_sliding_median = movmedian(data_in, wlen, "omitnan");

% Step 3: Identify outliers based on the threshold and NaN values
I_outliers = abs(data_in - data_sliding_median) > threshold | isnan(data_in) | isnan(data_sliding_median);

% Step 4: Replace outliers in the input data with the sliding median
data_out = data_in;
data_out(I_outliers) = data_sliding_median(I_outliers);

% Step 5: Make a copy of data_out and replace any remaining NaNs (all-NaN windows) with the global median of the filtered data
data_out_nanless = data_out;
data_out_nanless(isnan(data_out_nanless)) = median(data_out_nanless, "omitnan");

% Step 6: Apply a low-pass filter to smooth the copy without nans (the filter would spread a NaN over the whole record)
data_out_smoothed = lp_filter_zero_phase(data_out_nanless, fc);
end

