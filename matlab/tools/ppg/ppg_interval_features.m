function [feature_vec, feature_info, positions] = ppg_interval_features(data, ecg_rpeaks_index, fs, flag_post_processing)
% ppg_interval_features - Photoplethysmogram (PPG) pulse timing features: mean, RMSSD and SD of the beat-wise PPG intervals.
%
%   Detects the PPG fiducial points of every beat with fiducial_det_ppg
%   (the ECG R-peaks define the beats) and summarizes four beat-wise
%   intervals of the pulse wave:
%   - onset to systolic peak (rise time): sys_peak(k) - onset(k);
%   - systole: dicrotic notch minus onset, d_notch(k) - onset(k);
%   - diastole: next onset minus dicrotic notch, onset(k+1) - d_notch(k);
%   - pulse interval: onset(k+1) - onset(k).
%   Each interval series is summarized by its mean, its root mean square of
%   successive differences (RMSSD, beat-to-beat variability) and its
%   standard deviation (SD, overall variability).
%
% Syntax:
%   [feature_vec, feature_info, positions] = ppg_interval_features(data, ecg_rpeaks_index, fs)
%   [feature_vec, feature_info, positions] = ppg_interval_features(data, ecg_rpeaks_index, fs, flag_post_processing)
%
% Inputs:
%   data: Single-channel PPG signal, a row or column vector (any unit; only
%       the timing of its waveform is used).
%   ecg_rpeaks_index: ECG R-peak sample indexes (1-based), one per heart
%       beat, in the time base of data.
%   fs: Sampling frequency in Hz (any positive real value).
%   flag_post_processing (optional): passed to fiducial_det_ppg: 0 (default)
%       or 1 (regularizes the distance of each fiducial point to the
%       systolic peak across beats). [] takes the default.
%
% Outputs:
%   feature_vec: 1 x 12 row vector, all in ms:
%       [onset_sys_mean, systole_mean, diastole_mean, pulse_interval_mean,
%        onset_sys_rmssd, systole_rmssd, diastole_rmssd, pulse_interval_rmssd,
%        onset_sys_sd, systole_sd, diastole_sd, pulse_interval_sd].
%   feature_info: Structure with the names, units and descriptions of the
%       features (12 x 1 cell arrays).
%   positions: Fiducial points of the PPG (struct returned by
%       fiducial_det_ppg; sample indexes, 1-based, NaN where not detected).
%
% Requirements:
%   Signal Processing Toolbox (via fiducial_det_ppg)
%
% Method:
%   1. positions = fiducial_det_ppg(data, ecg_rpeaks_index, fs,
%      flag_post_processing).
%   2. The four intervals are computed beat by beat in ms (1000 / fs per
%      sample); an interval is NaN when one of its fiducial points is
%      missing. The diastole and pulse interval of beat k need the onset of
%      beat k + 1 (one interval less than the number of beats).
%   3. Over the available (non-NaN) intervals: mean; RMSSD =
%      sqrt(mean(d.^2)), where d are the differences of successive
%      intervals that are both available (no difference across a missing
%      beat); SD = standard deviation (N - 1 normalization).
%
% Notes:
%   - A feature is NaN when it has no data: no available interval (mean),
%     fewer than two (SD) or no pair of successive available intervals
%     (RMSSD); in particular every feature is NaN with fewer than 3 R-peaks
%     (fiducial_det_ppg returns no fiducial point).
%   - No outlier rejection or clipping is applied to the intervals: a
%     misdetected fiducial point enters the statistics. Screen positions (or
%     use flag_post_processing = 1) when the PPG is noisy.
%   - The SD and RMSSD are those of the PPG intervals; with the pulse
%     interval they are the PPG counterparts of the SDNN and RMSSD of heart
%     rate variability (pulse rate variability).
%
% Example:
%   % Synchronous ECG and PPG sampled at fs; R-peaks from an ECG peak detector
%   [~, ~, rpeaks] = peak_det_likelihood(ecg, fs);
%   [features, info] = ppg_interval_features(ppg, rpeaks, fs, 1);
%   table(info.names, features', info.units)
%
% References:
%   Elgendi M. On the analysis of fingertip photoplethysmogram signals.
%       Current Cardiology Reviews, 2012; 8(1): 14-25,
%       doi:10.2174/157340312801215782 (PPG fiducial points and intervals).
%   Task Force of the European Society of Cardiology and the North American
%       Society of Pacing and Electrophysiology. Heart rate variability:
%       standards of measurement, physiological interpretation and clinical
%       use. Circulation, 1996; 93(5): 1043-1065,
%       doi:10.1161/01.CIR.93.5.1043 (RMSSD and SD of successive intervals).
%
% Revision History:
%   2025: First release (ppg_feature_extraction, staging branch)
%   2026: Renamed ppg_interval_features and rewritten for the toolbox:
%       single channel (the multichannel loop, lead names and flattening
%       are left to the caller); the 'RMSSD' and 'SDNN' features were
%       sqrt(0.5)*std(diff(x)) and sqrt(0.5)*std(x) (Poincare SD1 and a
%       scaled SD) and are now the RMSSD and the SD; the fixed clipping of
%       the diastole to [100, 1000] ms and the replacement of pulse
%       intervals above 2000 ms by interpolation removed (missing intervals
%       are NaN and omitted); the pulse intervals are no longer smoothed by
%       em_interval_calc; the post-processing flag is an input; Python
%       port.
%   2026 (v5.1.0): Requirements section added (it needs the Signal Processing Toolbox
%       through fiducial_det_ppg; the help said nothing).
%
% Authors:
%   Sajjad Karimi, 2025
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4 || isempty(flag_post_processing)
    flag_post_processing = 0;
end

positions = fiducial_det_ppg(data, ecg_rpeaks_index, fs, flag_post_processing);

% Beat-wise intervals in ms; the diastole and pulse interval end at the next beat's onset
onset = positions.onset(:)';
to_ms = 1000 / fs;
intervals = {(positions.sys_peak(:)' - onset) * to_ms, ...
    (positions.d_notch(:)' - onset) * to_ms, ...
    (onset(2 : end) - positions.d_notch(1 : end - 1)) * to_ms, ...
    diff(onset) * to_ms};

n = numel(intervals);
mean_val = nan(1, n);
rmssd_val = nan(1, n);
sd_val = nan(1, n);
for e = 1 : n
    v = intervals{e};
    ok = ~isnan(v);
    if any(ok)
        mean_val(e) = mean(v(ok));
    end
    if nnz(ok) > 1
        sd_val(e) = std(v(ok));
    end
    % Successive differences only between adjacent available beats
    d = diff(v);
    d = d(~isnan(d));
    if ~isempty(d)
        rmssd_val(e) = sqrt(mean(d.^2));
    end
end
feature_vec = [mean_val, rmssd_val, sd_val];

feature_info.names = {'onset_sys_mean'; 'systole_mean'; 'diastole_mean'; 'pulse_interval_mean'; ...
    'onset_sys_rmssd'; 'systole_rmssd'; 'diastole_rmssd'; 'pulse_interval_rmssd'; ...
    'onset_sys_sd'; 'systole_sd'; 'diastole_sd'; 'pulse_interval_sd'};
feature_info.units = repmat({'ms'}, 12, 1);
feature_info.description = {'Mean onset to systolic peak interval'; 'Mean systolic interval'; ...
    'Mean diastolic interval'; 'Mean pulse interval'; ...
    'RMSSD of the onset to systolic peak intervals'; 'RMSSD of the systolic intervals'; ...
    'RMSSD of the diastolic intervals'; 'RMSSD of the pulse intervals'; ...
    'SD of the onset to systolic peak intervals'; 'SD of the systolic intervals'; ...
    'SD of the diastolic intervals'; 'SD of the pulse intervals'};
end
