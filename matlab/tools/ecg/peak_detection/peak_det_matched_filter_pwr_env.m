function [rr_interval_corrected, rr_interval_differences, matched_peaks_indexes, smoothed_matched_output] = peak_det_matched_filter_pwr_env(x, matched_template, type, wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs, varargin)
% peak_det_matched_filter_pwr_env - R-peak detection on the power envelope of a matched filter output, with RR-interval outlier correction.
%
%   The ECG is passed through a matched filter whose impulse response is
%   matched_template (normalized by its mean power), which emphasizes the
%   beats that resemble the template. The power of the output is smoothed by
%   a moving average of wlen samples and its square root forms an envelope
%   with one bump per beat. The R-peaks are the local maxima of the envelope
%   found by peak_det_local_search with the expected rate
%   average_peak_det_rate. Finally, the RR intervals between the peaks are
%   smoothed by a sliding trimmed_filter ('mean', 'median', ...) over
%   PP_diff_wlen beats, and every RR interval that deviates from its smoothed
%   value by more than PP_diff_th samples is replaced by the smoothed value,
%   which removes the RR outliers due to missed or extra beats.
%
%   In 'CAUSAL' mode both filters are causal and their delays (half the
%   template length and half the window) are compensated by shifting the
%   outputs left and zero-padding the end; in 'NON-CAUSAL' mode both are
%   applied forward and backward (zero phase, no delay).
%
% Syntax:
%   [rr_interval_corrected, rr_interval_differences, matched_peaks_indexes, smoothed_matched_output] = ...
%       peak_det_matched_filter_pwr_env(x, matched_template, type, wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs)
%   [...] = peak_det_matched_filter_pwr_env(..., mode)
%
% Inputs:
%   x: ECG signal, vector of length N (row or column; any amplitude unit).
%   matched_template: impulse response of the matched filter, vector; for a
%       matched filter it is the time-reversed beat (or QRS) template (any
%       unit, usually that of x).
%   type: smoothing mode of the RR intervals, a trimmed_filter mode ('mean',
%       'median', ...).
%   wlen: moving-average window of the power envelope, in samples (e.g.
%       about the QRS width).
%   PP_diff_wlen: smoothing window of the RR intervals, in beats (limited to
%       the number of RR intervals).
%   PP_diff_th: maximum deviation of an RR interval from its smoothed value,
%       in samples; larger deviations are replaced.
%   average_peak_det_rate: expected heart rate in Hz (beats per second).
%   fs: sampling frequency in Hz.
%   mode (optional): 'CAUSAL' (default) or 'NON-CAUSAL'.
%
% Outputs:
%   rr_interval_corrected: RR intervals in samples, with the outliers
%       replaced by their smoothed values; row vector of length K-1 (1 x 0
%       when fewer than two peaks are detected).
%   rr_interval_differences: raw RR intervals in samples (differences of the
%       peak indexes); row vector of length K-1 (1 x 0 when fewer than two
%       peaks are detected).
%   matched_peaks_indexes: sample indexes (1-based) of the K detected peaks;
%       row vector.
%   smoothed_matched_output: power envelope of the matched filter output,
%       1 x N: the moving RMS of filter(matched_template,
%       mean(matched_template.^2), x), in units of x divided by units of
%       matched_template (dimensionless when the template is in the units of x).
%
% Requirements:
%   Signal Processing Toolbox, optional (filtfilt): only for mode 'NON-CAUSAL'
%
% Notes:
%   - Uses trimmed_filter (pure MATLAB; a C++/MEX version is in
%     cpp/trimmed-mean-filter).
%   - In 'NON-CAUSAL' mode the smoothed power is clipped at zero before the
%     square root: the border extension of filtfilt can make it slightly
%     negative near the edges.
%   - In 'CAUSAL' mode the last samples of the outputs are zeros (lag
%     compensation), so a beat in the last half template may be missed.
%
% Example:
%   % Template: a time-reversed average QRS of 100 ms (fs = 500 Hz)
%   tmpl = flip(avg_qrs);
%   [rr, rr_raw, idx, env] = peak_det_matched_filter_pwr_env(ecg, tmpl, 'median', 25, 5, 50, 1.2, 500);
%
% Revision History:
%   2006: First release.
%   2023: Replaced deprecated version SMFPeakDetector.
%   2026: The smoothed RR series is a row (the MEX trimmed_filter returned a
%       column and the RR gaps of a row input became an N x N matrix);
%       'NON-CAUSAL': the smoothed power is clipped at zero before the square
%       root (the envelope could be complex).
%   2026: A column-vector x errored in 'CAUSAL' mode; x is now read as a row.
%   2026 (v5.1.0): With fewer than two detected peaks the RR outputs are
%       empty (1 x 0) (it errored with "Window length must be greater than 0.").
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Optional mode (default 'CAUSAL')
if nargin > 8 && ~isempty(varargin{1})
    mode = varargin{1};
else
    mode = 'CAUSAL';
end

% Any vector orientation: work on a row
x = x(:).';

% Matched filtering, normalized by the template power; the causal output is
% advanced by half the template length to compensate the filter delay
if strcmp(mode, 'CAUSAL')
    matched_out = filter(matched_template, mean(matched_template.^2), x);
    matched_filter_lag = round(length(matched_template) / 2);
    matched_out = [matched_out(matched_filter_lag:end) zeros(1, matched_filter_lag - 1)];
elseif strcmp(mode, 'NON-CAUSAL')
    matched_out = filtfilt(matched_template, mean(matched_template.^2), x);
end

% Power envelope: moving average of the squared output over wlen samples
% (delay-compensated in causal mode), then square root
if strcmp(mode, 'CAUSAL')
    smoothed_matched_output = sqrt(filter(ones(wlen, 1), wlen, matched_out.^2));
    matched_filter_lag2 = round(wlen / 2);
    smoothed_matched_output = [smoothed_matched_output(matched_filter_lag2:end) zeros(1, matched_filter_lag2 - 1)];
elseif strcmp(mode, 'NON-CAUSAL')
    % the reflected border extension of filtfilt can make the smoothed power
    % slightly negative near the edges: clip at zero before the square root
    smoothed_matched_output = sqrt(max(filtfilt(ones(wlen, 1), wlen, matched_out.^2), 0));
end

% R-peaks: local maxima of the envelope over about one expected beat period
matched_peaks = peak_det_local_search(smoothed_matched_output, average_peak_det_rate / fs, 1);
matched_peaks_indexes = find(matched_peaks);

% RR-interval correction: intervals far from their trimmed-filter smoothed
% value (missed or extra beats) are replaced by it
rr_interval_differences = diff(matched_peaks_indexes);
if numel(matched_peaks_indexes) < 2 % no RR interval
    rr_interval_differences = zeros(1, 0);
    rr_interval_corrected = zeros(1, 0);
    return
end
if length(rr_interval_differences) < PP_diff_wlen
    PP_diff_wlen = length(rr_interval_differences);
end
rr_interval_differences_smoothed = trimmed_filter(rr_interval_differences, type, PP_diff_wlen);
rr_interval_differences_smoothed = rr_interval_differences_smoothed(:)'; % row, as rr_interval_differences

rr_interval_gaps = rr_interval_differences - rr_interval_differences_smoothed;
erroneous_locs = find(abs(rr_interval_gaps) > PP_diff_th);
rr_interval_corrected = rr_interval_differences;
rr_interval_corrected(erroneous_locs) = rr_interval_differences_smoothed(erroneous_locs);
