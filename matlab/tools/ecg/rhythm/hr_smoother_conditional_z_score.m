function rr_intervals_ecg = hr_smoother_conditional_z_score(ecg_rpeaks_index, thr_max, thr_fast_max, max_lag)
% hr_smoother_conditional_z_score - Robust RR (or any beat-wise) interval series: intervals
%   that deviate from a moving median are replaced in two passes, then by a
%   z-score test, and the gaps are filled by linear interpolation.
%
%   Missed or false R-peaks produce RR intervals that are roughly a multiple
%   or a fraction of their neighbours. The deviation of each interval from a
%   moving median is therefore measured relative to that median
%   (RR/median - 1), which makes the thresholds independent of the heart rate.
%   A long-window pass removes the gross outliers; if any were found, a
%   shorter-window pass with a tighter threshold follows the local rhythm more
%   closely, and a final z-score test removes the remaining intervals whose
%   deviation from the short-window median exceeds 5 moving standard
%   deviations of that deviation. The moving statistics omit NaN intervals,
%   and the NaN intervals left are filled by linear interpolation. The number
%   of intervals is preserved: a missed beat is corrected in its interval
%   value, not re-inserted.
%
%   The function is used by the LSIM-based ECG delineation
%   (ecg_delineate_lsim) and by fiducial_det_ppg to regularize the RR interval
%   series and, with an N x 2 input [zeros(N, 1), x], to smooth beat-wise wave
%   durations.
%
% Syntax:
%   rr_intervals_ecg = hr_smoother_conditional_z_score(ecg_rpeaks_index)
%   rr_intervals_ecg = hr_smoother_conditional_z_score(ecg_rpeaks_index, thr_max)
%   rr_intervals_ecg = hr_smoother_conditional_z_score(ecg_rpeaks_index, thr_max, thr_fast_max)
%   rr_intervals_ecg = hr_smoother_conditional_z_score(ecg_rpeaks_index, thr_max, thr_fast_max, max_lag)
%
% Inputs:
%   ecg_rpeaks_index: Event (R-peak) sample indexes, a row or column vector
%       (the intervals are their differences), or an N x 2 matrix of
%       [start, end] samples (the intervals are end - start; e.g.
%       [zeros(N, 1), x] smooths any beat-wise series x).
%   thr_max: Maximum relative deviation from the moving median in the first
%       pass (default 0.5, i.e. 50%).
%   thr_fast_max: Maximum relative deviation in the second, shorter-window
%       pass (default 0.4).
%   max_lag: Half window of the moving median, in intervals (default 20); the
%       second pass uses ceil(max_lag/3).
%   Empty arguments ([]) take the defaults.
%
% Outputs:
%   rr_intervals_ecg: Corrected intervals (samples, or the units of the
%       input): a column vector, or a row vector for a row vector of R-peaks.
%       Its length is the number of intervals (N - 1 for N R-peaks, N for an
%       N x 2 input).
%
% Method:
%   1. Intervals deviating from the moving median (half window max_lag) by more
%      than thr_max (relative) are replaced by the median.
%   2. Only if step 1 replaced any interval: the same with the half window
%      ceil(max_lag/3) and thr_fast_max, then the intervals whose deviation from
%      that median exceeds 5 moving standard deviations (half window of 100
%      intervals) are replaced by the median.
%   3. Missing (NaN) intervals are filled by linear interpolation (and linear
%      extrapolation at the ends).
%
% Example:
%   % R-peaks every 400 samples (75 BPM at 500 Hz) with one missed beat
%   rpeaks = 400*(1 : 100); rpeaks(50) = [];
%   rr = hr_smoother_conditional_z_score(rpeaks);   % the 800-sample interval becomes 400
%
% Revision History:
%   2024: First release (as em_interval_calc)
%   2026: Renamed from em_interval_calc; em_interval_calc remains as a deprecated wrapper.
%       Help added. Each argument has its own default and [] takes it (a three-input call
%       left max_lag undefined); row vectors of R-peaks are accepted (row in, row out);
%       matrices other than vectors and N x 2 raise an error.
%
% Authors:
%   Sajjad Karimi, Reza Sameni, 2024
%   Reza Sameni, 2026: help and input handling
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Defaults
if nargin < 2 || isempty(thr_max)
    thr_max = 0.5;
end
if nargin < 3 || isempty(thr_fast_max)
    thr_fast_max = 0.4;
end
if nargin < 4 || isempty(max_lag)
    max_lag = 20;
end

% Interval series: end - start for [start, end] pairs, differences of the event indexes otherwise
if size(ecg_rpeaks_index, 2) == 2 && size(ecg_rpeaks_index, 1) > 1 % [start, end] pairs
    rr_intervals_ecg = ecg_rpeaks_index(:,2)-ecg_rpeaks_index(:,1);
elseif isvector(ecg_rpeaks_index) || isempty(ecg_rpeaks_index) % R-peaks (row or column)
    rr_intervals_ecg = diff(ecg_rpeaks_index(:)); % RR-interval time series in samples
else
    error('hr_smoother_conditional_z_score:input', 'ecg_rpeaks_index must be a vector or an N x 2 matrix.');
end

% Pass 1: relative deviation from a long moving median; gross outliers (missed
% or false beats) are replaced by the median
md_rr_intervals_ecg = movmedian(rr_intervals_ecg,[max_lag,max_lag],'omitnan');
diff_outliers = rr_intervals_ecg./md_rr_intervals_ecg-1;
ind_nan_rr = find(abs(diff_outliers)>thr_max);
rr_intervals_ecg(ind_nan_rr) = md_rr_intervals_ecg(ind_nan_rr);

% Pass 2 (only when pass 1 found outliers): a shorter window and a tighter
% threshold follow the local rhythm
if ~isempty(ind_nan_rr)
    md_rr_intervals_ecg = movmedian(rr_intervals_ecg,[ceil(max_lag/3),ceil(max_lag/3)],'omitnan');
    diff_outliers = rr_intervals_ecg./md_rr_intervals_ecg-1;
    ind_nan_rr = find(abs(diff_outliers)>thr_fast_max);
    rr_intervals_ecg(ind_nan_rr) = md_rr_intervals_ecg(ind_nan_rr);

    % z-score test: deviations from the short-window median beyond 5 moving
    % standard deviations (+/-100 intervals) are replaced by the median
    diff_outliers = rr_intervals_ecg-md_rr_intervals_ecg;
    std_rr_intervals_ecg = movstd(diff_outliers,[100,100],'omitnan');
    z_score_rr = abs(diff_outliers./std_rr_intervals_ecg);
    ind_nan_zrr = find(abs(z_score_rr)>5);
    rr_intervals_ecg(ind_nan_zrr) = md_rr_intervals_ecg(ind_nan_zrr);
end

% NaN intervals (e.g. from NaN event indexes) are interpolated linearly
rr_intervals_ecg = fillmissing(rr_intervals_ecg,'linear');
if isrow(ecg_rpeaks_index)
    rr_intervals_ecg = rr_intervals_ecg.'; % row in, row out
end
