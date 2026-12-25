function [PeakToPeak_corrected, PeakToPeak_differences, matched_peaks_indexes, smoothed_matched_output] = MFPeakDetector2(x, matched_template, type, wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs, plotflag)
% MFPeakDetector2 - Deprecated: use peak_det_matched_filter_pwr_env instead (causal mode).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('MFPeakDetector2 has been deprecated. Use peak_det_matched_filter_pwr_env instead.');
[PeakToPeak_corrected, PeakToPeak_differences, matched_peaks_indexes, smoothed_matched_output] = ...
    peak_det_matched_filter_pwr_env(x, matched_template, type, wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs, 'CAUSAL');
if nargin > 8 && plotflag == 1
    t = (0 : length(x) - 1)/fs;
    figure
    hold on;
    plot(t, x);
    plot(t, smoothed_matched_output, 'k')
    grid
    legend('Input signal', 'Smoothed matched filter output');
    xlabel('time(s)');
    ylabel('Amplitude');
end
end
