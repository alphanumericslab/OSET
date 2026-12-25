function [mean_amplitude, median_amplitude] = ecg_fiducials_avg_amp(data, position, length_data)
% ecg_fiducials_avg_amp - Mean and median amplitudes of the ECG waves at the fiducial points.
%
%   For every beat with a complete and in-range set of fiducial points, the
%   amplitude of the P wave, the QRS complex (R wave) and the T wave is the
%   ECG value at the wave peak minus a local baseline, taken as the mean of
%   the ECG values at the wave onset and offset:
%       A = x(peak) - (x(onset) + x(offset)) / 2.
%   Referencing each wave to its own onset and offset removes the residual
%   baseline wander and offset of the beat. The mean and the median of A over
%   the valid beats are returned for each wave; the median is robust to
%   mis-delineated beats. A beat is valid for a wave when its onset, peak and
%   offset are all non-NaN and inside 1..length_data; each wave uses its own
%   set of valid beats.
%
% Syntax:
%   [mean_amplitude, median_amplitude] = ecg_fiducials_avg_amp(data, position, length_data)
%
% Inputs:
%   data: Single-lead ECG (vector, e.g. microvolts).
%   position: Fiducial points of the beats, a structure of vectors (one entry
%       per beat, 1-based sample indexes, NaN if missing) with the fields
%       Pon, P, Poff, QRSon, R, QRSoff, Ton, T and Toff, e.g. the output of
%       ecg_delineate_lsim.
%   length_data: Number of samples of data (fiducial points outside
%       1..length_data are ignored).
%
% Outputs:
%   mean_amplitude: Structure with the fields P, R and T: mean wave
%       amplitude over the valid beats (units of data); NaN when no beat is
%       valid for the wave.
%   median_amplitude: Structure with the fields P, R and T: median wave
%       amplitude over the valid beats.
%
% Notes:
%   Any error (e.g. a missing field of position, or fiducial vectors of
%   different lengths) gives NaN for all the waves.
%
% Example:
%   position = ecg_delineate_lsim(ecg, fs, r_peaks, 1);
%   [mean_amp, median_amp] = ecg_fiducials_avg_amp(ecg, position, length(ecg));
%   qrs_amplitude = median_amp.R;
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026: Renamed from mean_median_ecg_amp (kept as a deprecated wrapper).
%
% Authors:
%   Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    try
            % Onset, peak and offset of each wave, one entry per beat
            N = length_data;
            p_onset = position.Pon;
            p = position.P;
            p_offset = position.Poff;
        
            qrs_onset = position.QRSon;
            qrs = position.R;
            qrs_offset = position.QRSoff;
            
            t_onset = position.Ton;
            t = position.T;
            t_offset = position.Toff;
        
            % A beat is used for a wave only when its onset, peak and offset are all present
            % and inside the record
            valid_indices_p = ~isnan(p) & ~isnan(p_onset) & ~isnan(p_offset) & ...
                                                                p >= 1 & p <= N & ...
                                                                p_onset >= 1 & p_onset <= N & ...
                                                                p_offset >= 1 & p_offset <= N;
        
            valid_indices_t = ~isnan(t) & ~isnan(t_onset) & ~isnan(t_offset) & ...
                                                                t >= 1 & t <= N & ...
                                                                t_onset >= 1 & t_onset <= N & ...
                                                                t_offset >= 1 & t_offset <= N;
        
            valid_indices_qrs = ~isnan(qrs) & ~isnan(qrs_onset) & ~isnan(qrs_offset) & ...
                                                                qrs >= 1 & qrs <= N & ...
                                                                qrs_onset >= 1 & qrs_onset <= N & ...
                                                                qrs_offset >= 1 & qrs_offset <= N;   
        
            % Each wave amplitude is the peak value minus the mean of the onset and offset
            % values (local baseline of the wave); NaN when no beat is valid
            % P wave
            if ~any(valid_indices_p)
        
                 mean_amplitude.P = NaN;
                 median_amplitude.P = NaN;
            
            else
                 p_valid = p(valid_indices_p);
                 p_onset_valid = p_onset(valid_indices_p);
                 p_offset_valid = p_offset(valid_indices_p);   
            
                 amplitude_p_peak = data(p_valid) - (data(p_onset_valid) + data(p_offset_valid))/2;
                 mean_amplitude.P = mean(amplitude_p_peak, "omitnan");
                 median_amplitude.P = median(amplitude_p_peak, "omitnan");
                 
            end
        
            % QRS complex (R wave)
            if ~any(valid_indices_qrs)
        
                 mean_amplitude.R = NaN;
                 median_amplitude.R = NaN;
            
            else
                 qrs_valid = qrs(valid_indices_qrs);
                 qrs_onset_valid = qrs_onset(valid_indices_qrs);
                 qrs_offset_valid = qrs_offset(valid_indices_qrs);   
            
                 amplitude_qrs_peak = data(qrs_valid) - (data(qrs_onset_valid) + data(qrs_offset_valid))/2;
                 mean_amplitude.R = mean(amplitude_qrs_peak, "omitnan");
                 median_amplitude.R = median(amplitude_qrs_peak, "omitnan");
                 
            end
        
            % T wave
            if ~any(valid_indices_t)
        
                 mean_amplitude.T = NaN;
                 median_amplitude.T = NaN;
            
            else
                 t_valid = t(valid_indices_t);
                 t_onset_valid = t_onset(valid_indices_t);
                 t_offset_valid = t_offset(valid_indices_t);   
            
                 amplitude_t_peak = data(t_valid) - (data(t_onset_valid) + data(t_offset_valid))/2;
                 mean_amplitude.T = mean(amplitude_t_peak, "omitnan");
                 median_amplitude.T = median(amplitude_t_peak, "omitnan");
                 
            end
    catch
            % Malformed fiducials (missing field, inconsistent lengths): no amplitude

            mean_amplitude.P = NaN;   median_amplitude.P = NaN;
            mean_amplitude.R = NaN;   median_amplitude.R = NaN;
            mean_amplitude.T = NaN;   median_amplitude.T = NaN;
            
    end 
end
