function [feature_vec, feature_info] = ecg_svd_features(data, R_peak_indexes, number_eigenvalues)
% ecg_svd_features - Normalized singular values of the stacked ECG beats (beat-to-beat morphology variability).
%
%   The beats are stacked around the R-peaks into a matrix with one beat per
%   row (event_stacker), each in a window centered on its R-peak and as wide
%   as the median RR interval (made odd so that the R-peak is the center
%   sample; beats cut by the record edges are zero-padded). The singular
%   values of this matrix are normalized to their sum and the first
%   number_eigenvalues of them are returned in percent.
%
%   For a stable rhythm with a constant beat morphology the beat matrix is
%   close to rank one and the first singular value dominates; morphological
%   variability (e.g. ectopic beats, noise, respiration-induced changes)
%   spreads the energy over the next singular values.
%
% Syntax:
%   [feature_vec, feature_info] = ecg_svd_features(data, R_peak_indexes, number_eigenvalues)
%
% Inputs:
%   data: Single-lead ECG (vector, microvolts).
%   R_peak_indexes: R-peak sample indexes (1-based).
%   number_eigenvalues: Number of singular values in the feature vector
%       (rounded; values below 1 or empty are replaced by 1 with the warning
%       ecg_svd_features:invalidNumEigenvalues).
%
% Outputs:
%   feature_vec: Row vector (1 x number_eigenvalues) of the normalized
%       singular values in percent, rounded to 3 decimals; zero-padded when
%       the beat matrix has fewer singular values. All NaN when the features
%       cannot be computed (fewer than 2 R-peaks, a NaN R-peak, or any other
%       failure).
%   feature_info: Structure with the names (svd1, svd2, ...), descriptions
%       and units ("%") of the features.
%
% Example:
%   % First 5 normalized singular values of the beats of an ECG at 500 Hz
%   [~, r_peaks] = peak_det_likelihood(ecg, 500);
%   [f, info] = ecg_svd_features(ecg, r_peaks, 5);
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026 (v5.1.0): feature_info gives the unit "%" (it was "scalar", the label
%       of unitless ratios, for values in percent); values unchanged
%
% Authors:
%   Seyedeh Somayyeh Mousavi, Sajjad Karimi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    % The number of singular values must be a positive integer
    if isempty(number_eigenvalues) || number_eigenvalues < 1
        number_eigenvalues = 1;
        warning('ecg_svd_features:invalidNumEigenvalues', ...
            'number_eigenvalues must be >= 1. Defaulting to 1.');
    end
    number_eigenvalues = round(number_eigenvalues);

    try
            % Step 1: Compute RR intervals in samples
            RR_intervals_samples = diff(R_peak_indexes);

            if numel(R_peak_indexes) < 2 || isempty(RR_intervals_samples) || all(isnan(RR_intervals_samples))
                        error('ecg_svd_features:insufficientPeaks', ...
                                'Need at least 2 valid R-peaks to compute RR intervals.');
            end
        
            % Step 2: Determine the event bounds (median of RR intervals)
            event_bounds = round(median(RR_intervals_samples));
        
            % Ensure event_bounds is odd, so the R-peak is the center sample of each window
            if mod(event_bounds, 2) == 0

                    event_bounds = event_bounds + 1;

            end

        
            % Step 3: Extract signal segments using event_stacker
            [stacked_events, ~] = event_stacker(data, R_peak_indexes, event_bounds);
        
            % Step 4: Perform Singular Value Decomposition (SVD)
            singular_values = svd(stacked_events);
        
            % Step 5: Normalize singular values to their sum (scale-free share of each singular value)
            singular_values = singular_values / sum(singular_values);
        
            % Store the normalized singular values into the output array
            if length(singular_values) >= number_eigenvalues
                % Truncate if there are more eigenvalues than desired
                singularvalues_normalized = singular_values(1:number_eigenvalues);
            else
                % Zero-pad if there are fewer eigenvalues than desired
                singularvalues_normalized = [singular_values; zeros(number_eigenvalues - length(singular_values), 1)];
            end
        
            % Step 6: Convert normalized singular values to percentages
            feature_vec = singularvalues_normalized' * 100;
        
            feature_vec = round(feature_vec, 3);
            % Convert Inf to NaN
            feature_vec(isinf(feature_vec)) = NaN;

    catch

            feature_vec = nan(1, number_eigenvalues);
            
    end

    % Define feature info
    for n = 1:number_eigenvalues
        feature_info.names{n} = string(['svd', num2str(n)]);
        feature_info.units{n} = "%";
        feature_info.description{n} = string(['Normalized SVD value ', num2str(n), ' (%)']);
    end

end

