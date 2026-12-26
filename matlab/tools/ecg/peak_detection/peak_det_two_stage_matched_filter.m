function [peak_indexes, rr_corrected, peak_indexes_corrected, rr_corrected_rule]=peak_det_two_stage_matched_filter(x, wide_template, narrow_template, type,  wide_wlen, narrow_wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs, flgDbg)
% peak_det_two_stage_matched_filter - Two-stage (wide and narrow template) matched-filter R-peak detector with rule-based correction of the R-peaks.
%
%   1. Detection: the ECG is passed through two matched filters
%      (peak_det_matched_filter_pwr_env, causal mode), one with a wide
%      template (e.g. the whole QRS complex) and one with a narrow template
%      (e.g. the R-wave), and the power envelope of each output is formed.
%      The product of the two envelopes is large only where both templates
%      match, which sharpens the beats and suppresses waves that resemble
%      only one of them. The R-peaks are the local maxima of the product
%      found by peak_det_local_search at the expected rate
%      average_peak_det_rate.
%   2. RR smoothing: the RR intervals are smoothed by a sliding
%      trimmed_filter of type over PP_diff_wlen beats, and every interval
%      that deviates from its smoothed value by more than PP_diff_th samples
%      is replaced by the smoothed value (rr_corrected).
%   3. Rule-based R-peak correction, with T the mean RR interval and the
%      rules applied in turn on the second differences of the peak times
%      (the change of RR from one beat to the next):
%      - misplaced peaks: a large alternating pattern of the second
%        differences (normalized product of successive values below -T/8)
%        marks a peak displaced between two correct ones; it is moved to the
%        midpoint of its neighbors;
%      - extra peaks: a peak whose incoming RR is shorter than the previous
%        RR by more than T/5 and whose outgoing RR is below 0.8*T is
%        deleted;
%      - missing peaks: a peak whose incoming RR is longer than the previous
%        RR by more than T/2.5 and whose outgoing RR is above 1.2*T is
%        replaced by two peaks at one and two thirds of the span between its
%        neighbors, which gives three equal RR intervals.
%
% Syntax:
%   [peak_indexes, rr_corrected, peak_indexes_corrected, rr_corrected_rule] = peak_det_two_stage_matched_filter(x, wide_template, narrow_template, type, wide_wlen, narrow_wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs, flgDbg)
%
% Inputs:
%   x: ECG signal, 1 x N row vector (any amplitude unit).
%   wide_template, narrow_template: impulse responses of the wide and narrow
%       matched filters (time-reversed templates, see
%       peak_det_matched_filter_pwr_env; any unit, usually that of x).
%   type: RR smoothing mode of trimmed_filter, e.g. 'mean' (moving average)
%       or 'median' (moving median).
%   wide_wlen, narrow_wlen: power envelope window lengths (samples) of the
%       wide and narrow matched filters.
%   PP_diff_wlen: RR smoothing window, in beats (limited to the number of RR
%       intervals).
%   PP_diff_th: maximum deviation (samples) of an RR interval from its
%       smoothed value; larger deviations are replaced.
%   average_peak_det_rate: expected heart rate in Hz.
%   fs: sampling frequency in Hz.
%   flgDbg: 1 plots the RR series and the R-peaks after each correction
%       rule, 0 does not.
%
% Outputs:
%   peak_indexes: R-peak sample indexes (1-based) of the two-stage matched
%       filter, row vector of length K.
%   rr_corrected: RR intervals (samples) with the outliers replaced by their
%       smoothed values, row vector of length K-1.
%   peak_indexes_corrected: R-peak sample indexes (1-based) after the
%       rule-based correction, row vector.
%   rr_corrected_rule: RR intervals (samples) of the corrected R-peaks.
%
% Notes:
%   - rr_corrected and peak_indexes_corrected are computed independently:
%     the RR smoothing does not move the peaks.
%   - The correction rules assume a regular rhythm (thresholds relative to
%     the mean RR); in irregular rhythms such as atrial fibrillation they
%     can move, delete or insert correct beats.
%   - With fewer than two detected peaks the RR outputs are empty (1 x 0)
%     and peak_indexes_corrected equals peak_indexes.
%
% Example:
%   % ECG at 500 Hz: wide (QRS, 100 ms) and narrow (R-wave, 30 ms)
%   % time-reversed templates, heart rate ~1.2 Hz
%   [idx, rr, idx_c] = peak_det_two_stage_matched_filter(ecg, flip(qrs), flip(rwave), ...
%       'median', 50, 15, 5, 50, 1.2, 500, 0);
%
% Revision History:
%   2018: First release
%   2026: Renamed from TwoStageSMFPeakDetectorRuleBasedCorrecction
%       (snake_case); the legacy name remains as a deprecated wrapper.
%       PP_diff_wlen is limited to the number of RR intervals, as in
%       peak_det_matched_filter_pwr_env (trimmed_filter errored otherwise)
%   2026 (v5.1.0): With fewer than two detected peaks the RR outputs are
%       empty (1 x 0) and the corrected peaks are the detected ones (it
%       errored with "Window length must be greater than 0.").
%
% Authors:
%   Fahimeh Jamshidian Tehrani and Reza Sameni, 2018
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[~, ~, ~, smoothed_matched_output_wide] = peak_det_matched_filter_pwr_env(x, wide_template, type,  wide_wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs);
[~, ~, ~, smoothed_matched_output_narrow] = peak_det_matched_filter_pwr_env(x, narrow_template, type,  narrow_wlen, PP_diff_wlen, PP_diff_th, average_peak_det_rate, fs);

% R-peaks: local maxima of the product of the two power envelopes
multi_matched_peaks = peak_det_local_search(smoothed_matched_output_wide.*smoothed_matched_output_narrow, average_peak_det_rate/fs, 1);
peak_indexes = find(multi_matched_peaks);

% RR smoothing: outliers replaced by their trimmed-filter value
if numel(peak_indexes) < 2 % no RR interval and nothing to correct
    rr_corrected = zeros(1, 0);
    peak_indexes_corrected = peak_indexes;
    rr_corrected_rule = zeros(1, 0);
    return
end
multi_PeakToPeak_differences = diff(peak_indexes);
if length(multi_PeakToPeak_differences) < PP_diff_wlen
    PP_diff_wlen = length(multi_PeakToPeak_differences);
end
PeakToPeak_differences_smoothed = trimmed_filter(multi_PeakToPeak_differences, type, PP_diff_wlen);
PeakToPeak_gaps = multi_PeakToPeak_differences - PeakToPeak_differences_smoothed;
erroneous_locs = find(abs(PeakToPeak_gaps) > PP_diff_th);
rr_corrected = multi_PeakToPeak_differences;
rr_corrected(erroneous_locs) = PeakToPeak_differences_smoothed(erroneous_locs);

% Rule based R-peak correction
[~, ~, peak_indexes_corrected] = correctPeakLocation(peak_indexes, x, flgDbg);
rr_corrected_rule = diff( peak_indexes_corrected);
end

function [peak_location_c, peak_location_cd, peak_indexes_corrected] = correctPeakLocation(peak_location, x, flgDbg)
% correctPeakLocation - Rule-based R-peak correction from the RR variation.
%   Applies in turn the misplaced-, extra- and missing-peak rules described
%   in the main help to the 1-based peak indexes peak_location. Returns the
%   peaks after the first rule (peak_location_c), after the first two
%   (peak_location_cd) and after all three (peak_indexes_corrected); x is
%   only used for the debug plots (flgDbg).


CorrectedPeakLocation = peak_location;
T = mean(diff(peak_location)); % mean RR interval (samples)
% Misplaced R-peaks: a displaced peak gives second differences of
% alternating sign; their product, normalized to the scale of the second
% differences, flags it, and it is moved to the midpoint of its neighbors
PeakToPeak_2differences = diff(CorrectedPeakLocation, 2);
pow_PeakToPeak_2differences = PeakToPeak_2differences(1:end-1) .* abs(PeakToPeak_2differences(2:end));
pow_pow = pow_PeakToPeak_2differences(1:end-1) .* pow_PeakToPeak_2differences(2:end);
normal_pow_pow = (pow_pow).*std(PeakToPeak_2differences)./std(pow_pow);
errorInd = find(normal_pow_pow < -T/8);
CorrectedPeakLocation(errorInd+2) = round(mean([CorrectedPeakLocation(errorInd+1)', CorrectedPeakLocation(errorInd+3)'],2)');
peak_location_c = CorrectedPeakLocation;

% Extra R-peaks: incoming RR shorter than the previous one by more than T/5
% and outgoing RR below 0.8*T (T updated to the mean RR after the first rule)
PeakToPeak_2differences = diff(CorrectedPeakLocation,2);
ind_2differences = find(PeakToPeak_2differences<-T/5)+2;
PeakToPeak_differences = (diff(CorrectedPeakLocation));
T = mean(PeakToPeak_differences);
th = T-.2*T;
ind_differences = find(PeakToPeak_differences<th);
dell_ind = ind_2differences(ismember(ind_2differences,ind_differences));
CorrectedPeakLocation(dell_ind) = [];
peak_location_cd = CorrectedPeakLocation;

% Missing R-peaks: incoming RR longer than the previous one by more than
% T/2.5 and outgoing RR above 1.2*T; the peak is replaced by two peaks at
% one and two thirds of the span between its neighbors
PeakToPeak_2differences = diff(CorrectedPeakLocation,2);
ind_2differences = find(PeakToPeak_2differences>T/2.5)+2;
PeakToPeak_differences = diff(CorrectedPeakLocation);
th = T+.2*T;
ind_differences = find(PeakToPeak_differences>th);
cpltemp = CorrectedPeakLocation;
insert_ind = ind_2differences(ismember(ind_2differences,ind_differences));
dif = cpltemp(insert_ind+1)-cpltemp(insert_ind-1);
firstPeak =  round(cpltemp(insert_ind-1) + dif*1/3);
secondPeak =  round(cpltemp(insert_ind-1) + dif*2/3);
CorrectedPeakLocation(insert_ind) = [];
CorrectedPeakLocation = sort([CorrectedPeakLocation firstPeak secondPeak]);
peak_indexes_corrected = CorrectedPeakLocation;

if flgDbg
    figure,
    plot(diff(peak_location))
    hold on
    plot(diff(peak_location_c))
    plot(diff(peak_location_cd))
    plot(diff(peak_indexes_corrected))
    xlabel('beat number')
    ylabel('RR interval (samples)')
    legend('RR intervals of the detected peaks','RR after correcting misplaced R-peaks','RR after deleting extra R-peaks','RR after inserting missing R-peaks')
    
    figure,
    plot(x)
    hold on
    plot(peak_location, x(peak_location),'ro')
    plot(peak_location_c, x(peak_location_c),'gs')
    plot(peak_location_cd, x(peak_location_cd),'m*')
    plot(peak_indexes_corrected, x(peak_indexes_corrected),'kd')
    xlabel('sample')
    ylabel('ECG (units of x)')
    legend('ECG data','peak location (PL)','PL after correcting misplaced R-peaks','PL after deleting extra R-peaks','PL after inserting missing R-peaks')
end
end
