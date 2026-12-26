function [rr_corrected, rr_intervals, peak_indexes] = peak_det_matched_filter_segment(x, template_start, template_stop, type,  wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs, plotflag)
% peak_det_matched_filter_segment - Matched-filter R-peak detection with a template cut from the signal, and RR-interval outlier correction.
%
%   A segment of the signal itself, x(template_start : template_stop),
%   typically one clean beat or QRS complex chosen by the user, serves as the
%   template: the time-reversed segment is the impulse response of a matched
%   filter, normalized by its mean power, which emphasizes the beats that
%   resemble the chosen one. The power of the output is smoothed by a moving
%   average of wlen samples and its square root forms an envelope with one
%   bump per beat. Both causal filters are delay-compensated (the outputs are
%   advanced by round(L/2) - 1 samples, L the filter length, and
%   zero-padded at the end). The R-peaks are the local maxima of the envelope
%   found by peak_det_local_search with the expected rate
%   average_peak_det_rate. Finally, the RR intervals are smoothed by a
%   sliding trimmed_filter over PP_diff_wlen beats, and every RR interval
%   that deviates from its smoothed value by more than PP_diff_th samples is
%   replaced by the smoothed value (outliers due to missed or extra beats).
%   peak_det_matched_filter_pwr_env is the version with a given template.
%
% Syntax:
%   [rr_corrected, rr_intervals, peak_indexes] = peak_det_matched_filter_segment(x, template_start, template_stop, type, wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs, plotflag)
%
% Inputs:
%   x: ECG signal, vector of length N (row or column; any amplitude unit).
%   template_start, template_stop: first and last samples (1-based) of the
%       template segment of x.
%   type: smoothing mode of the RR intervals, a trimmed_filter mode
%       ('mean' moving average, 'median' moving median, ...).
%   wlen: moving-average window of the matched filter output power, in
%       samples (e.g. about the QRS width).
%   PP_diff_wlen: smoothing window of the RR intervals, in beats (limited to
%       the number of RR intervals).
%   PP_diff_th: maximum deviation of an RR interval from its smoothed value,
%       in samples; larger deviations are replaced.
%   average_peak_det_rate: expected heart rate in Hz (beats per second).
%   fs: sampling frequency in Hz.
%   plotflag: 1 plots the signal, the matched filter output and its
%       envelope; 0 does not.
%
% Outputs:
%   rr_corrected: RR intervals in samples, with the outliers replaced by
%       their smoothed values; row vector of length K-1 (1 x 0 when fewer
%       than two peaks are detected).
%   rr_intervals: raw RR intervals of the detected peaks, in samples; row
%       vector of length K-1 (1 x 0 when fewer than two peaks are detected).
%   peak_indexes: sample indexes (1-based) of the K detected peaks; row
%       vector.
%
% Notes:
%   - For an odd wlen the compensated envelope is the centered moving
%     average; for an even wlen a half-sample delay remains.
%   - The last samples of the outputs are zeros (delay compensation), so a
%     beat at the very end of the record may be missed.
%
% Example:
%   % Template: the beat between samples 1201 and 1300 of an ECG at 500 Hz
%   [rr, rr_raw, idx] = peak_det_matched_filter_segment(ecg, 1201, 1300, 'median', 25, 5, 50, 1.2, 500, 0);
%
% Revision History:
%   2018: First release.
%   2026: Renamed from MFPeakDetector (snake_case); MFPeakDetector remains as
%       a deprecated wrapper. PP_diff_wlen is limited to the number of RR
%       intervals (trimmed_filter errored otherwise); the delay of the causal
%       envelope smoothing is compensated, as in
%       peak_det_matched_filter_pwr_env (the peaks were about wlen/2 samples
%       late).
%   2026: A column-vector x errored; x is now read as a row.
%   2026 (v5.1.0): With fewer than two detected peaks the RR outputs are
%       empty (1 x 0) (it errored with "Window length must be greater than 0.").
%
% Authors:
%   Reza Sameni, 2018-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Any vector orientation: work on a row
x = x(:).';

% Matched filter: the time-reversed template segment
matched_template = x(1,template_stop : -1 : template_start);

% Matched filtering, normalized by the template power
matched_out = filter(matched_template, mean(matched_template.^2), x);

% Delay compensation: advance by round(L/2) - 1 samples, zero-pad the end
matched_filter_lag = round(length(matched_template)/2);
matched_out = [matched_out(matched_filter_lag:end) zeros(1, matched_filter_lag-1)];

% Power envelope: causal moving average of the squared output, square root
smoothed_matched_output = sqrt(filter(ones(wlen,1), wlen, matched_out.^2));
% The causal moving average delays the envelope by (wlen - 1)/2 samples;
% compensated as the matched filter delay
matched_filter_lag2 = round(wlen/2);
smoothed_matched_output = [smoothed_matched_output(matched_filter_lag2:end) zeros(1, matched_filter_lag2-1)];

% R-peaks: local maxima of the envelope over about one expected beat period
matched_peaks = peak_det_local_search(smoothed_matched_output, average_peak_det_rate/fs, 1);
peak_indexes = find(matched_peaks);

% RR-interval correction: intervals far from their trimmed-filter smoothed
% value (missed or extra beats) are replaced by it
rr_intervals = diff(peak_indexes);
if numel(peak_indexes) < 2 % no RR interval
    rr_intervals = zeros(1, 0);
    rr_corrected = zeros(1, 0);
else
    if length(rr_intervals) < PP_diff_wlen
        PP_diff_wlen = length(rr_intervals);
    end
    PeakToPeak_differences_smoothed = trimmed_filter(rr_intervals, type, PP_diff_wlen);

    PeakToPeak_gaps = rr_intervals - PeakToPeak_differences_smoothed;
    erroneous_locs = find(abs(PeakToPeak_gaps) > PP_diff_th);
    rr_corrected = rr_intervals;
    rr_corrected(erroneous_locs) = PeakToPeak_differences_smoothed(erroneous_locs);
end

if(plotflag == 1)
    t = (0:length(x)-1)/fs;
    figure
    hold on;
    plot(t, x);
    plot(t, matched_out, 'r');
    plot(t, smoothed_matched_output, 'k')
    grid
    legend('Input signal', 'Matched filter output', 'Smoothed matched filter output');
    xlabel('time(s)');
    ylabel('Amplitude');
end
