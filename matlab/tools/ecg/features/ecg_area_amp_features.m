function [feature_vec, feature_info] = ecg_area_amp_features(data, position, fs)
% ecg_area_amp_features - Amplitude and area features of the P wave, QRS complex, T wave and ST segment of one ECG lead.
%
%   Beat-by-beat amplitudes and areas of the ECG waves, summarized over the
%   beats by their mean, standard deviation and median (32 features):
%
%   - Peak amplitude of the P wave, QRS complex (at the R fiducial) and T
%     wave, referred to the local baseline of the wave, i.e. the mean of the
%     signal at its onset and offset: A = x(peak) - (x(on) + x(off))/2. This
%     removes the baseline offset and most of a slow baseline drift.
%   - Area (signed) and absolute area of each wave: the rectangle-rule
%     integral of x and |x| from onset to offset (both included),
%     sum(x) / fs, in uV x ms. Unlike the amplitudes, the areas are not
%     baseline-referenced, so they include any residual offset of the lead;
%     the input is expected to be baseline-corrected.
%   - ST-segment amplitude (uV): the mean of the signal from the QRS offset
%     (J point) to the T-wave onset of each beat. Like the areas, it is not
%     baseline-referenced: it is the ST level relative to the zero of the
%     input, so a residual offset or baseline wander of the lead enters it
%     directly, and the input must be baseline-corrected (as in
%     extract_ecg_features). Clinical ST deviation is usually measured
%     against the PR segment or the QRS onset; refer the input to that level
%     first if that definition is needed.
%   - R/T and R/P amplitude ratios: ratios of the median QRS amplitude to
%     the median T- and P-wave amplitudes.
%
%   A beat enters the statistics of a wave only when the onset, peak and
%   offset of that wave are all present (not NaN) and inside the signal
%   (the onset and offset for the ST segment). A wave without any valid
%   beat gives NaN features. The features are rounded to 3 decimals and
%   infinite values (e.g. a zero median T amplitude in a ratio) are set to
%   NaN.
%
% Syntax:
%   [feature_vec, feature_info] = ecg_area_amp_features(data, position, fs)
%
% Inputs:
%   data: Single-lead ECG (vector of any orientation, microvolts), typically
%       baseline-corrected and band-pass filtered.
%   position: Fiducial points of the beats, a structure with the fields
%       Pon, P, Poff, QRSon, R, QRSoff, Ton, T and Toff (vectors of 1-based
%       integer sample indexes, one value per beat; NaN = not detected),
%       e.g. from ecg_delineate_lsim.
%   fs: Sampling frequency (Hz).
%
% Outputs:
%   feature_vec: 1 x 32 row vector of the features, in the order of
%       feature_info.names: QRS amplitude, area and absolute area; T
%       amplitude, R/T ratio, T area and absolute area; P amplitude, R/P
%       ratio, P area and absolute area; ST amplitude (each as mean, std and
%       median, except the ratios).
%   feature_info: Structure with the fields names, units ('uv', 'uv*ms' or
%       'scalar') and description, cell arrays of 32 strings.
%
% Example:
%   % Features of lead II of a delineated 12-lead ECG sampled at 500 Hz
%   [feature_vec, feature_info] = ecg_area_amp_features(ecg_uv(2, :), position, 500);
%
% Revision History:
%   2026: First release (ECG feature extraction)
%
% Authors:
%   Seyedeh Somayyeh Mousavi, Sajjad Karimi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    % Areas are in uV x ms: each sample contributes x / fs seconds, times 1000 ms/s.
    convert_s_ms =1000;
    time_step = 1 / fs; 

    % Fiducial points of the beats (1-based sample indexes, NaN = missing)
    p_onset = position.Pon;
    p = position.P;
    p_offset = position.Poff;
    qrs_onset = position.QRSon;
    qrs = position.R;
    qrs_offset = position.QRSoff;
    t_onset = position.Ton;
    t = position.T;
    t_offset = position.Toff;
    N = length(data);

    % T wave: beats whose onset, peak and offset are all present and inside the signal
    valid_indices_t = ~isnan(t) & ~isnan(t_onset) & ~isnan(t_offset) & ...
                                                        t >= 1 & t <= N & ...
                                                        t_onset >= 1 & t_onset <= N & ...
                                                        t_offset >= 1 & t_offset <= N;

    % Check if any valid amplitudes are present for T-wave
    if ~any(valid_indices_t)
        mean_t_amplitude = NaN;
        std_t_amplitude = NaN;
        median_t_amplitude = NaN;
        mean_t_auc = NaN;
        std_t_auc = NaN;
        median_t_auc = NaN;
        mean_t_abs_auc = NaN;
        std_t_abs_auc = NaN;
        median_t_abs_auc = NaN;
    
    else
        t_valid = t(valid_indices_t);
        t_onset_valid = t_onset(valid_indices_t);
        t_offset_valid = t_offset(valid_indices_t);   
    
        % Peak amplitude against the local baseline (mean of the onset and offset samples)
        amplitude_t_peak = data(t_valid) - (data(t_onset_valid) + data(t_offset_valid))/2;
        mean_t_amplitude = mean(amplitude_t_peak, "omitnan");
        std_t_amplitude = std(amplitude_t_peak, "omitnan");
        median_t_amplitude = median(amplitude_t_peak, "omitnan");
         
        % Signed and absolute areas from onset to offset (rectangle rule, uV x ms)
        t_auc = nan(size(t_valid)); 
        t_abs_auc = nan(size(t_valid));
        for i = 1:length(t_valid)
                
                t_auc(i) = sum(data(t_onset_valid(i):t_offset_valid(i))) * time_step * convert_s_ms;
                t_abs_auc(i) = sum(abs(data(t_onset_valid(i):t_offset_valid(i)))) * time_step * convert_s_ms;

        end
        mean_t_auc = mean(t_auc, "omitnan");
        std_t_auc = std(t_auc, "omitnan");
        median_t_auc = median(t_auc, "omitnan");
        mean_t_abs_auc = mean(t_abs_auc, "omitnan");
        std_t_abs_auc = std(t_abs_auc, "omitnan");
        median_t_abs_auc = median(t_abs_auc, "omitnan");
    end

    % P wave: same measures as the T wave
    valid_indices_p = ~isnan(p) & ~isnan(p_onset) & ~isnan(p_offset) & ...
                                                      p >= 1 & p <= N & ...
                                                      p_onset >= 1 & p_onset <= N & ...
                                                      p_offset >= 1 & p_offset <= N;

    % Check if any valid amplitudes are present for P-wave
    if ~any(valid_indices_p)
        mean_p_amplitude = NaN;
        std_p_amplitude = NaN;
        median_p_amplitude = NaN;
        mean_p_auc = NaN;
        std_p_auc = NaN;
        median_p_auc = NaN;
        mean_p_abs_auc = NaN;
        std_p_abs_auc = NaN;
        median_p_abs_auc = NaN;
    else
        % valid_indices_p = ~isnan(p) & ~isnan(p_onset) & ~isnan(p_offset);
        p_valid = p(valid_indices_p);
        p_onset_valid = p_onset(valid_indices_p);
        p_offset_valid = p_offset(valid_indices_p); 

        % Peak amplitude against the local baseline
        amplitude_p_peak = data(p_valid) - (data(p_onset_valid) + data(p_offset_valid))/2;
        mean_p_amplitude = mean(amplitude_p_peak, "omitnan");
        std_p_amplitude = std(amplitude_p_peak, "omitnan");
        median_p_amplitude = median(amplitude_p_peak, "omitnan");

        % Signed and absolute areas from onset to offset
        p_auc = nan(size(p_valid)); 
        p_abs_auc = nan(size(p_valid)); 

        for i = 1:length(p_valid)
                p_auc(i) = sum(data(p_onset_valid(i):p_offset_valid(i)))* time_step * convert_s_ms;
                p_abs_auc(i) = sum(abs(data(p_onset_valid(i):p_offset_valid(i))))* time_step * convert_s_ms;
        end
        
        mean_p_auc = mean(p_auc, "omitnan");
        std_p_auc = std(p_auc, "omitnan");
        median_p_auc = median(p_auc, "omitnan");
        mean_p_abs_auc = mean(p_abs_auc, "omitnan");
        std_p_abs_auc = std(p_abs_auc, "omitnan");
        median_p_abs_auc = median(p_abs_auc, "omitnan");

    end

    % QRS complex: amplitude at the R fiducial and areas from QRS onset to offset
    valid_indices_qrs = ~isnan(qrs) & ~isnan(qrs_onset) & ~isnan(qrs_offset) & ...
                                                        qrs >= 1 & qrs <= N & ...
                                                        qrs_onset >= 1 & qrs_onset <= N & ...
                                                        qrs_offset >= 1 & qrs_offset <= N;    
    
    % Check if any valid amplitudes are present for QRS complex
    if ~any(valid_indices_qrs)
        mean_qrs_amplitude = NaN;
        std_qrs_amplitude = NaN;
        median_qrs_amplitude = NaN;
        ratio_qrs_t_amplitude = NaN;
        ratio_qrs_p_amplitude = NaN;
        mean_qrs_auc = NaN;
        std_qrs_auc = NaN;
        median_qrs_auc = NaN;
        mean_qrs_abs_auc = NaN;
        std_qrs_abs_auc = NaN;
        median_qrs_abs_auc = NaN;
    else
        qrs_valid = qrs(valid_indices_qrs);
        qrs_onset_valid = qrs_onset(valid_indices_qrs);
        qrs_offset_valid = qrs_offset(valid_indices_qrs);

        % R amplitude against the local baseline; the R/T and R/P ratios use the medians
        amplitude_qrs_peak = data(qrs_valid) - (data(qrs_onset_valid) + data(qrs_offset_valid))/2;
        mean_qrs_amplitude = mean(amplitude_qrs_peak, "omitnan");
        std_qrs_amplitude = std(amplitude_qrs_peak, "omitnan");
        median_qrs_amplitude = median(amplitude_qrs_peak, "omitnan");
        ratio_qrs_t_amplitude = median_qrs_amplitude / median_t_amplitude;
        ratio_qrs_p_amplitude = median_qrs_amplitude / median_p_amplitude;

        % Signed and absolute areas from QRS onset to offset
        qrs_auc = nan(size(qrs_valid)); 
        qrs_abs_auc = nan(size(qrs_valid)); 

        for i = 1:length(qrs_valid)

                qrs_auc(i) = sum(data(qrs_onset_valid(i):qrs_offset_valid(i))) * time_step * convert_s_ms;
                qrs_abs_auc(i) = sum(abs(data(qrs_onset_valid(i):qrs_offset_valid(i)))) * time_step * convert_s_ms;

        end

        mean_qrs_auc = mean(qrs_auc, "omitnan");
        std_qrs_auc = std(qrs_auc, "omitnan");
        median_qrs_auc = median(qrs_auc, "omitnan");
        mean_qrs_abs_auc = mean(qrs_abs_auc, "omitnan");
        std_qrs_abs_auc = std(qrs_abs_auc, "omitnan");
        median_qrs_abs_auc= median(qrs_abs_auc, "omitnan");
    end    
    % ST segment: mean level from the J point (QRS offset) to the T onset (an
    % empty segment, T onset before QRS offset, gives NaN for that beat)
    valid_indices_st =  ~isnan(t_onset) & ~isnan(qrs_offset) & ...
                                                        t_onset >= 1 & t_onset <= N & ...
                                                        qrs_offset >= 1 & qrs_offset <= N ;   

    % Check if any valid amplitudes are present for the ST segment
    if ~any(valid_indices_st)
        mean_st_amplitude = NaN;
        std_st_amplitude = NaN;
        median_st_amplitude = NaN;    
    else
        st_onset_valid = t_onset(valid_indices_st);
        qrs_offset_valid = qrs_offset(valid_indices_st);
        amplitude_st = nan(size(st_onset_valid)); 
    
        % Extract amplitudes for the valid ST segment range
        for idx = 1:length(st_onset_valid)

            amplitude_st(idx) =  mean(data(qrs_offset_valid(idx):st_onset_valid(idx)), "omitnan");
            
        end

        % Calculate statistics 
        mean_st_amplitude = mean(amplitude_st, "omitnan");
        std_st_amplitude = std(amplitude_st, "omitnan");
        median_st_amplitude = median(amplitude_st, "omitnan");
    end
    
    % Feature vector, in the order of feature_info.names
    feature_vec = [mean_qrs_amplitude, std_qrs_amplitude, median_qrs_amplitude, ...
                            mean_qrs_auc,           std_qrs_auc ,          median_qrs_auc, ...
                            mean_qrs_abs_auc,   std_qrs_abs_auc,   median_qrs_abs_auc,...
                            mean_t_amplitude,     std_t_amplitude,     median_t_amplitude, ...
                            ratio_qrs_t_amplitude, ...
                            mean_t_auc,               std_t_auc,               median_t_auc, ...
                            mean_t_abs_auc,       std_t_abs_auc,       median_t_abs_auc, ...
                            mean_p_amplitude,    std_p_amplitude,    median_p_amplitude, ...
                            ratio_qrs_p_amplitude, ...
                            mean_p_auc,              std_p_auc,              median_p_auc, ...
                            mean_p_abs_auc,      std_p_abs_auc,      median_p_abs_auc, ...
                            mean_st_amplitude,   std_st_amplitude,    median_st_amplitude];

    feature_vec = round(feature_vec ,3);
    % Convert Inf to NaN
    feature_vec(isinf(feature_vec)) = NaN;

    feature_info.names = {...
                "mean_qrs_amp", "std_qrs_amp", "median_qrs_amp", ...
                "mean_qrs_area", "std_qrs_area", "median_qrs_area", ...
                "mean_qrs_abs_area", "std_qrs_abs_area", "median_qrs_abs_area", ...
                "mean_t_amp", "std_t_amp", "median_t_amp", "ratio_qrs_t_amp", ...
                "mean_t_area", "std_t_area", "median_t_area",  ...
                "mean_t_abs_area", "std_t_abs_area", "median_t_abs_area", ...
                "mean_p_amp", "std_p_amp", "median_p_amp", "ratio_qrs_p_amp", ...
                "mean_p_area", "std_p_area", "median_p_area", ...
                "mean_p_abs_area", "std_p_abs_area", "median_p_abs_area", ...
                "mean_st_amp", "std_st_amp", "median_st_amp"
                };

    feature_info.units = { 
                "uv", "uv", "uv", ...
                "uv*ms", "uv*ms", "uv*ms", ...
                "uv*ms", "uv*ms", "uv*ms", ...
                "uv", "uv", "uv", "scalar", ...
                "uv*ms", "uv*ms", "uv*ms", ...
                "uv*ms", "uv*ms", "uv*ms",...
                "uv", "uv", "uv", "scalar", ...
                "uv*ms", "uv*ms", "uv*ms", ...
                "uv*ms", "uv*ms", "uv*ms",...
                "uv", "uv", "uv" };

    feature_info.description = { ...
                "Mean R-peak amplitude", ...
                "Standard deviation R-peak amplitude", ...
                "Median R-peak amplitude", ...
                "Mean QRS area", ...
                "Standard deviation QRS area", ...
                "Median QRS area", ...
                "Mean area of absolute QRS", ...
                "Standard deviation area of absolute QRS", ...
                "Median area of absolute QRS", ...
                "Mean T-peak amplitude", ...
                "Standard deviation T-peak amplitude", ...
                "Median T-peak amplitude", ...
                "QRS peak to T peak ratio", ...
                "Mean T wave area", ...
                "Standard deviation T wave area", ...
                "Median T wave area", ...
                "Mean area of absolute T wave", ...
                "Standard deviation area of absolute T wave", ...
                "Median area of absolute T wave", ...
                "Mean P-peak amplitude", ...
                "Standard deviation P-peak amplitude", ...
                "Median P-peak amplitude", ...
                "QRS peak to P peak ratio", ...
                "Mean P wave area", ...
                "Standard deviation P wave area", ...
                "Median P wave area", ...
                "Mean area of absolute P wave", ...
                "Standard deviation area of absolute P wave", ...
                "Median area of absolute P wave", ...
                "Mean ST-segment amplitude", ...
                "Standard deviation ST-segment amplitude", ...
                "Median ST-segment amplitude"
                 };

end
