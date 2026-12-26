function [feature_vec, feature_info] = ecg_hrv_features( data, R_peaks_indexes, fs, ...
                                                                            MinRPeaks, MinRRFactor, MaxRRFactor, ...
                                                                            MinRRSeconds, MaxRRSeconds, ...
                                                                            MinRRPercentile, MaxRRPercentile, ...
                                                                            MinHRPercentile, MaxHRPercentile)
% ecg_hrv_features - Heart rate variability (HRV) and heart rate fragmentation features.
%
%   Computes 12 rhythm features of an ECG record from its R-peaks: the record
%   length, the number of beats, the time-domain HRV indexes RMSSD and SDNN,
%   heart rate statistics and the four heart rate fragmentation (HRF)
%   indexes.
%
% Syntax:
%   [feature_vec, feature_info] = ecg_hrv_features(data, R_peaks_indexes, fs)
%   [feature_vec, feature_info] = ecg_hrv_features(data, R_peaks_indexes, fs, MinRPeaks, ...
%       MinRRFactor, MaxRRFactor, MinRRSeconds, MaxRRSeconds, MinRRPercentile, ...
%       MaxRRPercentile, MinHRPercentile, MaxHRPercentile)
%
% Inputs:
%   data: Single-lead ECG (vector, any orientation); only its length is used
%       (record length = length(data) / fs).
%   R_peaks_indexes: R-peak sample indexes (1-based, increasing).
%   fs: Sampling frequency (Hz).
%   MinRPeaks (optional): Minimum number of R-peaks; with fewer, all
%       features except the record length and the number of R-peaks are
%       NaN. Default: 4.
%   MinRRFactor, MaxRRFactor (optional): RR bounds as fractions of the median
%       RR interval. Defaults: 0.5 and 2.
%   MinRRSeconds, MaxRRSeconds (optional): Absolute RR bounds (s). Defaults:
%       0.2 and 2.0 (heart rates of 300 and 30 bpm).
%   MinRRPercentile, MaxRRPercentile (optional): Percentile bounds of the
%       in-bounds RR intervals. Defaults: 2.5 and 97.5.
%   MinHRPercentile, MaxHRPercentile (optional): Percentile bounds of the
%       heart rate. Defaults: 2.5 and 97.5.
%   An empty input ([]) selects the default.
%
% Outputs:
%   feature_vec: Row vector of 12 features: [record length (s), number of
%       beats, RMSSD (ms), SDNN (ms), median, mean, upper (95th percentile)
%       and lower (5th percentile) heart rate (bpm), and the fragmentation
%       indexes PIP, IALS, PSS, PAS (hrf_pip, hrf_ials, hrf_pnn_ss,
%       hrf_pnn_as; PIP, PSS and PAS as fractions, IALS in 1 / NN
%       interval; see hrf)]. The values
%       are rounded (3 decimals; 2 for the heart rates) and Inf is replaced
%       by NaN.
%   feature_info: Structure with the names, descriptions and units of the
%       features.
%
% Method:
%   1. The RR intervals are the differences of successive R-peaks (s).
%   2. Outlier rejection (ectopic beats, missed or extra detections): an RR
%      interval is kept when it lies within the physiological bounds
%      [max(MinRRFactor * median RR, MinRRSeconds),
%       min(MaxRRFactor * median RR, MaxRRSeconds)]
%      and within the MinRRPercentile-MaxRRPercentile percentiles of the
%      in-bounds intervals. The rejected intervals are masked, not deleted,
%      so the RR series keeps its time order.
%   3. The distribution features use the kept intervals only: the number of
%      beats (kept intervals + 1), SDNN (standard deviation of the NN
%      intervals) and the heart rate 60 / RR (bpm), trimmed to its
%      MinHRPercentile-MaxHRPercentile percentiles, of which the median,
%      mean, 95th and 5th percentiles are reported.
%   4. RMSSD (root mean square of successive differences) uses the
%      differences of the pairs of adjacent RR intervals that are both
%      kept; no difference is taken across a rejected interval, since
%      splicing non-adjacent intervals would create spurious differences.
%   5. The fragmentation indexes are computed by hrf on all the R-peak
%      times (R_peaks_indexes / fs, s, with time_step = 1 / fs), with the
%      beat that ends each rejected interval marked as non-sinus, so the
%      segments that contain a rejected interval are excluded by its own
%      rules (which also exclude NN intervals out of (0.3, 1.8) s). They are
%      reported as fractions (the percentages of hrf divided by 100). A
%      duplicate or unsorted R-peak (not later than all the beats before
%      it) is left out of these indexes, and the beat after it is marked
%      as non-sinus.
%
% Notes:
%   When the RR bounds reject every interval (e.g. R-peaks 3 s apart), the
%   number of beats is 1 and the HRV and HRF features are NaN. A failure in
%   the computation is turned into the warning
%   ecg_hrv_features:computationFailed; the features other than the record
%   length and the number of R-peaks are then NaN.
%   This function gives a feature vector of a record, with a rejection of the
%   outliers by percentiles. For the complete set of HRV measures (time and
%   frequency domains, entropies, DFA, turbulence) of a series of beats, with
%   beat labels and sliding windows, see hrv.
%
% Example:
%   % HRV features of a single-lead ECG sampled at 500 Hz with detected R-peaks
%   fs = 500;
%   [~, r_peaks] = peak_det_likelihood(ecg, fs);
%   [f, info] = ecg_hrv_features(ecg, r_peaks, fs);
%
% References:
%   Task Force of the European Society of Cardiology and the North American
%   Society of Pacing and Electrophysiology. Heart rate variability:
%   standards of measurement, physiological interpretation and clinical
%   use. Circulation, 93(5):1043-1065, 1996, doi:10.1161/01.CIR.93.5.1043.
%   Costa MD, Davis RB, Goldberger AL. Heart rate fragmentation: a new
%   approach to the analysis of cardiac interbeat interval dynamics.
%   Frontiers in Physiology, 8:255, 2017. doi:10.3389/fphys.2017.00255
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026: Rejected RR intervals are masked instead of deleted: RMSSD over
%       adjacent kept pairs, heart_rate_fragmentation on the contiguous
%       series with beat types
%   2026: The fragmentation indexes come from hrf (beat times in s, time
%       step 1 / fs, the beat that ends each rejected interval marked
%       non-sinus), divided by 100 so that they stay fractions; values
%       unchanged. A duplicate or unsorted R-peak is left out of the
%       fragmentation indexes and the next beat is marked non-sinus
%   2026: The fragmentation indexes use the new hrf default NN bounds,
%       (0.3, 1.8) s, those of the authors' AWK program, instead of
%       (0.3, 1.5) s; stored reference values unchanged
%
% Authors:
%   Seyedeh Somayyeh Mousavi, Sajjad Karimi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Default values for optional parameters
if nargin < 4 || isempty(MinRPeaks)
    MinRPeaks = 4;
end

if nargin < 5 || isempty(MinRRFactor)
    MinRRFactor = 0.5;
end

if nargin < 6 || isempty(MaxRRFactor)
    MaxRRFactor = 2;
end

% Corresponds to HR = 60 / 0.2 = 300 bpm (upper bound, shortest allowed RR)
if nargin < 7 || isempty(MinRRSeconds)
    MinRRSeconds = 0.2;  
end

% Corresponds to HR = 60 / 2.0 = 30 bpm (lower bound, longest allowed RR)
if nargin < 8 || isempty(MaxRRSeconds)
    MaxRRSeconds = 2;
end

if nargin < 9 || isempty(MinRRPercentile)
    MinRRPercentile = 2.5;
end

if nargin < 10 || isempty(MaxRRPercentile)
    MaxRRPercentile = 97.5;
end

if nargin < 11 || isempty(MinHRPercentile)
    MinHRPercentile = 2.5;
end

if nargin < 12 || isempty(MaxHRPercentile)
    MaxHRPercentile = 97.5;
end

% Constant values
convert_s_ms =1000;

% Initialize with NaNs so any early failure still returns a well-formed struct
features.Length_data = length(data)/fs;
features.N_beats = length(R_peaks_indexes);
features.RMSSD = nan;
features.SDNN = nan;
features.HR_median = nan;
features.HR_mean = nan;
features.HR_upper_5  = nan;
features.HR_lower_5   = nan;
features.hrf_pip = nan;
features.hrf_ials  = nan;
features.hrf_pnn_ss  = nan;
features.hrf_pnn_as  = nan;

% Extract features if length(R_peaks) >= MinRPeaks
if length(R_peaks_indexes) >= MinRPeaks

    try     
            % Compute RR intervals in samples
            RR_intervals_samples = diff(R_peaks_indexes); % Time between successive R-peaks in samples
        
            % Convert RR intervals to time in seconds using sampling frequency (fs)
            RR_intervals_seconds = RR_intervals_samples / fs;
            
            % Physiological bounds: relative to the median RR (robust to
            % ectopic beats) and absolute. The rejected intervals are masked,
            % so the intervals keep their order and their neighbors.
            med = median(RR_intervals_seconds);
            min_rr = max(MinRRFactor*med, MinRRSeconds);
            max_rr = min(MaxRRFactor*med, MaxRRSeconds);
            in_bounds = RR_intervals_seconds >= min_rr & RR_intervals_seconds <= max_rr;
        
            % Additional percentile-based outlier filtering (percentiles of
            % the in-bounds intervals)
            RR_percentiles = prctile(RR_intervals_seconds(in_bounds), [MinRRPercentile  MaxRRPercentile]);
            kept = in_bounds & RR_intervals_seconds >= RR_percentiles(1) & ...
                                    RR_intervals_seconds <= RR_percentiles(2);
            filtered_RR_intervals_seconds = RR_intervals_seconds(kept);
        
            % Feature 1: RMSSD (Root Mean Square of Successive Differences),
            % over the pairs of adjacent intervals that are both kept (no
            % difference across a removed interval)
            dRR = diff(RR_intervals_seconds);
            dRR = dRR(kept(1 : end - 1) & kept(2 : end));
            % Convert to milliseconds    
            RMSSD = sqrt(mean(dRR.^2))* convert_s_ms;
        
            % Feature 2: SDNN (Standard Deviation of NN intervals)
            SDNN = std(filtered_RR_intervals_seconds);
            % Convert to milliseconds
            SDNN = SDNN * convert_s_ms;
        
            % Heart rate of the kept intervals, trimmed to its percentile bounds
            HR = 60 ./ filtered_RR_intervals_seconds;  % HR in beats per minute based on RR intervals in seconds
            HR_percentiles = prctile(HR, [MinHRPercentile  MaxHRPercentile]);
            HR = HR(HR >= HR_percentiles(1) & HR <= HR_percentiles(2));  % Filter HR values within the range
            
            % Calculate mean heart rate
            mean_HR = mean(HR);
        
            % Calculate median heart rate
            median_HR = median(HR);
        
            % Calculate heart rate for lower 5% 
            HR_lower_5 = prctile(HR, 5);
        
            % Calculate heart rate for upper 5% 
            HR_upper_5 = prctile(HR, 95);
        
            % Heart rate fragmentation indexes of all the beats (s, on the
            % sampling grid): the beat that ends each rejected interval (beat
            % k + 1 ends interval k) is marked non-sinus, so hrf excludes its
            % segments. A beat that is not later than all the beats before
            % it (duplicate or unsorted R-peak, whose interval is rejected)
            % is left out, since hrf needs increasing times, and the next
            % beat is marked non-sinus. Percentages to fractions.
            is_sinus = true(numel(RR_intervals_seconds) + 1, 1);
            is_sinus([false; ~kept(:)]) = false;
            R_col = R_peaks_indexes(:);
            increasing = R_col > [-inf; cummax(R_col(1 : end - 1))];
            is_sinus([false; ~increasing(1 : end - 1)]) = false;
            [pip, ials, pnn_ss, pnn_as] = hrf(R_col(increasing) / fs, is_sinus(increasing), [], [], 1 / fs);
            pip = pip / 100;
            pnn_ss = pnn_ss / 100;
            pnn_as = pnn_as / 100;

            % Store the HRV features
            features.Length_data = length(data)/fs;
            features.N_beats = length(filtered_RR_intervals_seconds) + 1;
            features.RMSSD = RMSSD;
            features.SDNN = SDNN;
            features.HR_median = median_HR;
            features.HR_mean = mean_HR;
            features.HR_upper_5 = HR_upper_5;
            features.HR_lower_5 = HR_lower_5;
            features.hrf_pip = pip;
            features.hrf_ials = ials;
            features.hrf_pnn_ss = pnn_ss;
            features.hrf_pnn_as = pnn_as;

    catch ME
                warning('ecg_hrv_features:computationFailed', '%s', ME.message);
    end

end


feature_vec = [ ...
    round(features.Length_data, 3), ...
    features.N_beats, ...
    round(features.RMSSD, 3), ...
    round(features.SDNN, 3), ...
    round(features.HR_median, 2), ...
    round(features.HR_mean, 2), ...
    round(features.HR_upper_5, 2), ...
    round(features.HR_lower_5, 2), ...
    round(features.hrf_pip, 3), ...
    round(features.hrf_ials, 3), ...
    round(features.hrf_pnn_ss, 3), ...
    round(features.hrf_pnn_as, 3) ...
];

% Convert Inf to NaN
feature_vec(isinf(feature_vec)) = NaN;

% Define feature info
feature_info.names = {"ECG_len", "n_beats", ...
                                    "rmssd", "sdnn", ...
                                    "hr_median", "hr_mean", ...
                                    "hr_upper_5", "hr_lower_5", ...
                                    "hrf_pip", "hrf_ials", "hrf_pnn_ss", "hrf_pnn_as"};
feature_info.units =   {"s", "scalar", ...
                                   "ms", "ms", ...
                                   "bpm", "bpm", ...
                                   "bpm", "bpm", ...
                                   "scalar","scalar","scalar","scalar"};
feature_info.description = {"ECG length", "Number of ECG beats", ...
                                           "Root Mean Square of Successive Differences for HRV", ...
                                           "Standard Deviation of Normal-to-Normal Intervals", ...
                                           "Median heart-rate", "Mean heart-rate", ...
                                           "95% heart-rate", "5% heart-rate",...
                                           "Heart rate fragmentation: Percentage of inflection points", ...
                                           "Heart rate fragmentation: " + ...
                                           "Inverse average length of the acceleration/deceleration segments",...
                                           "Heart rate fragmentation: " + ...
                                           "Percentage of short segments", ...
                                           "Heart rate fragmentation: " + ...
                                           "Percentage of NN intervals in alternation segments"};

end
