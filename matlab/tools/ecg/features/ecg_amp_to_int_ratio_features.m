function [feature_vec, feature_info] = ecg_amp_to_int_ratio_features(data, position, fs)
% ecg_amp_to_int_ratio_features - Amplitude-to-interval ratio (average slope) features of a single ECG lead.
%
%   For every beat, the amplitude difference between the R-peak and another
%   fiducial point is divided by the time between the two points, giving the
%   average slope (uV/ms) of the ECG on that segment:
%     PR: (x(R) - x(P)) / (R - P)            P-wave peak to R-peak
%     QR: (x(R) - x(QRSon)) / (R - QRSon)    QRS upstroke
%     RS: (x(R) - x(QRSoff)) / (QRSoff - R)  QRS downstroke
%     RT: (x(R) - x(T)) / (T - R)            R-peak to T-wave peak
%   with the intervals converted to ms (1000/fs per sample). The mean,
%   standard deviation (N - 1 normalization; 0 for a single beat) and median
%   of each ratio over the beats give 12 features. Steep QRS slopes are
%   typical of a fast, synchronous ventricular depolarization; slurred
%   upstrokes or downstrokes (e.g. conduction delay, delta waves) lower the
%   QR and RS ratios.
%
%   Beats whose two fiducial points are not both present (NaN) and inside
%   the signal (1..length(data)) are skipped, as are ratios that are not
%   finite (e.g. coinciding points). A ratio with no valid beat gives NaN
%   features. The features are rounded to 3 decimals.
%
% Syntax:
%   [feature_vec, feature_info] = ecg_amp_to_int_ratio_features(data, position, fs)
%
% Inputs:
%   data: Single-lead ECG (vector, microvolts).
%   position: Fiducial points of the beats: structure of 1-based sample
%       indexes (one entry per beat, NaN when missing) with the fields P,
%       QRSon, R, QRSoff and T, e.g. from ecg_delineate_lsim.
%   fs: Sampling frequency (Hz).
%
% Outputs:
%   feature_vec: 1 x 12 feature values (uV/ms): mean, std and median of the
%       PR, QR, RS and RT ratios, in this order.
%   feature_info: Structure with the fields names, description and units
%       (cell arrays of 12 strings).
%
% Example:
%   % Slope features of lead II of a delineated 12-lead record (data in uV)
%   [f, info] = ecg_amp_to_int_ratio_features(data(2, :), position, fs);
%   table(info.names(:), f(:))
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026: Beats whose fiducial points lie outside the signal are skipped (they
%       raised an indexing error), as in the other feature functions.
%
% Authors:
%   Seyedeh Somayyeh Mousavi, Sajjad Karimi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    % Intervals are converted from samples to ms
    convert_s_ms =1000;

    % Fiducial points of the beats (1-based sample indexes, NaN when missing)
    p = position.P;
    qrs_onset = position.QRSon;
    rpeak = position.R;
    qrs_offset = position.QRSoff;
    t = position.T;

    % Time between each fiducial point and the R-peak (ms), positive for a normal wave order
    pr_interval = convert_s_ms * (rpeak - p) / fs;
    qr_interval = convert_s_ms * (rpeak - qrs_onset) / fs;
    rs_interval = convert_s_ms * (qrs_offset - rpeak) / fs;
    rt_interval = convert_s_ms * ( t - rpeak) / fs;

    % Amplitude differences from the R-peak; beats whose fiducial points are missing or outside the
    % signal are skipped (NaN)
    N = length(data);
    in_range = @(v) ~isnan(v) & v >= 1 & v <= N;
    % PR amplitude
    pr_amp = NaN(size(rpeak)); 
    valid = in_range(rpeak) & in_range(p);
    pr_amp(valid) = data(rpeak(valid)) - data(p(valid));

    % QR amplitude
    qr_amp = NaN(size(rpeak)); 
    valid = in_range(rpeak) & in_range(qrs_onset);
    qr_amp(valid) = data(rpeak(valid)) - data(qrs_onset(valid));

    % RS amplitude
    rs_amp = NaN(size(rpeak)); 
    valid = in_range(rpeak) & in_range(qrs_offset);
    rs_amp(valid) = data(rpeak(valid)) - data(qrs_offset(valid));

    % RT amplitude
    rt_amp = NaN(size(rpeak)); 
    valid = in_range(rpeak) & in_range(t);
    rt_amp(valid) = data(rpeak(valid)) - data(t(valid));

    % Average slopes (uV/ms)
    ratio_pr = pr_amp./ pr_interval;
    ratio_qr = qr_amp./ qr_interval;
    ratio_rs = rs_amp./ rs_interval;
    ratio_rt = rt_amp./ rt_interval;

    % Keep the finite ratios: missing beats give NaN, coinciding points give Inf
    valid_ratio_pr = ratio_pr(isfinite(ratio_pr));
    valid_ratio_qr = ratio_qr(isfinite(ratio_qr));
    valid_ratio_rs = ratio_rs(isfinite(ratio_rs));
    valid_ratio_rt = ratio_rt(isfinite(ratio_rt));

    % Beat statistics of each ratio (NaN when no beat is valid)
    if isempty(valid_ratio_pr)
        mean_pr_ratios = NaN;
        std_pr_ratios = NaN;
        median_pr_ratios = NaN;
    else
        mean_pr_ratios = mean(valid_ratio_pr, "omitnan");
        std_pr_ratios = std(valid_ratio_pr, "omitnan");
        median_pr_ratios = median(valid_ratio_pr, "omitnan");
    end

    if isempty(valid_ratio_qr)
        mean_qr_ratios = NaN;
        std_qr_ratios = NaN;
        median_qr_ratios = NaN;
    else
        mean_qr_ratios = mean(valid_ratio_qr, "omitnan");
        std_qr_ratios = std(valid_ratio_qr, "omitnan");
        median_qr_ratios = median(valid_ratio_qr, "omitnan");
    end
    
    if isempty(valid_ratio_rs)
        mean_rs_ratios = NaN;
        std_rs_ratios = NaN;
        median_rs_ratios = NaN;
    else
        mean_rs_ratios = mean(valid_ratio_rs, "omitnan");
        std_rs_ratios = std(valid_ratio_rs, "omitnan");
        median_rs_ratios = median(valid_ratio_rs, "omitnan");
    end

    if isempty(valid_ratio_rt)
        mean_rt_ratios = NaN;
        std_rt_ratios = NaN;
        median_rt_ratios = NaN;
    else
        mean_rt_ratios = mean(valid_ratio_rt, "omitnan");
        std_rt_ratios = std(valid_ratio_rt, "omitnan");
        median_rt_ratios = median(valid_ratio_rt, "omitnan");
    end

    % Feature vector, rounded to 3 decimals
    feature_vec = [mean_pr_ratios, std_pr_ratios, median_pr_ratios, ...
                            mean_qr_ratios, std_qr_ratios, median_qr_ratios,...
                            mean_rs_ratios, std_rs_ratios, median_rs_ratios,...
                            mean_rt_ratios, std_rt_ratios, median_rt_ratios];

    feature_vec = round(feature_vec,3);
    
    % Convert Inf to NaN
    feature_vec(isinf(feature_vec)) = NaN;

    % Define feature info
    feature_info.names = {"mean_pr_ratios", "std_pr_ratios", "median_pr_ratios", ...
                          "mean_qr_ratios", "std_qr_ratios", "median_qr_ratios", ...
                          "mean_rs_ratios", "std_rs_ratios", "median_rs_ratios", ...
                          "mean_rt_ratios", "std_rt_ratios", "median_rt_ratios"};

    feature_info.units = repmat({"uv/ms"}, 1, length(feature_info.names));
    feature_info.description = { ...
        "Mean of PR amplitude-to-interval ratios", ...
        "Standard deviation of PR amplitude-to-interval ratios", ...
        "Median of PR amplitude-to-interval ratios", ...
        "Mean of QR amplitude-to-interval ratios", ...
        "Standard deviation of QR amplitude-to-interval ratios", ...
        "Median of QR amplitude-to-interval ratios", ...
        "Mean of RS amplitude-to-interval ratios", ...
        "Standard deviation of RS amplitude-to-interval ratios", ...
        "Median of RS amplitude-to-interval ratios", ...
        "Mean of RT amplitude-to-interval ratios", ...
        "Standard deviation of RT amplitude-to-interval ratios", ...
        "Median of RT amplitude-to-interval ratios" ...
        };
end
