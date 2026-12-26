function [feature_vec, feature_info] = ecg_mean_phase_beat(data, r_peak_impulse_train, num_phase_beans, Flag_baseline_alignment)
% ecg_mean_phase_beat - Mean ECG beat in the cardiac phase domain, as a morphology feature vector.
%
%   The cardiac phase is computed from the R-peaks (phase_calculator): it
%   increases linearly by 2*pi over each RR interval and is wrapped to
%   (-pi, pi], with the R-peaks at phase 0. The ECG samples are then grouped
%   into num_phase_beans equal-width phase bins centered at
%   -pi + 2*pi*(k-1)/num_phase_beans and averaged bin by bin
%   (avg_beat_calculator_phase_domain), which aligns beats of different RR
%   intervals without time warping and removes the heart-rate dependence of
%   the beat length. The mean beat, one value per bin, is the feature vector
%   (e.g. as the morphology input of an ECG classifier).
%
% Syntax:
%   [feature_vec, feature_info] = ecg_mean_phase_beat(data, r_peak_impulse_train, num_phase_beans)
%   [feature_vec, feature_info] = ecg_mean_phase_beat(data, r_peak_impulse_train, num_phase_beans, Flag_baseline_alignment)
%
% Inputs:
%   data: Single-lead ECG (vector, microvolts).
%   r_peak_impulse_train: R-peak impulse train (ones at the R-peaks).
%   num_phase_beans: Number of phase bins of the mean beat.
%   Flag_baseline_alignment (optional): 1 (default) shifts the mean beat so
%       that the mean of its first 10% of bins is zero; 0 leaves it as is
%       (flag of avg_beat_calculator_phase_domain).
%
% Outputs:
%   feature_vec: Mean beat (1 x num_phase_beans, microvolts, rounded to 3
%       decimals; bin 1 is centered at phase -pi, between two R-peaks, and the
%       R-peak, at phase 0, is near the middle of the vector).
%       Infinite values are set to NaN, and the whole vector is NaN if the
%       mean beat cannot be computed (e.g. fewer than two R-peaks).
%   feature_info: Structure with the names, descriptions and units of the
%       features.
%
% References:
%   [1] R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel
%       electrocardiogram decomposition using periodic component analysis,"
%       IEEE Trans. Biomed. Eng. 55(8):1935-1940, 2008, doi:10.1109/TBME.2008.919714.
%   [2] R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A
%       nonlinear Bayesian filtering framework for ECG denoising," IEEE Trans.
%       Biomed. Eng. 54(12):2172-2185, 2007, doi:10.1109/TBME.2007.897817.
%   [3] B. Vahabzadeh and R. Sameni, "The notion of cardiac phase and its
%       applications in electrophysiological studies," Biomedical Engineering
%       (BioMed 2012), Innsbruck, Austria, 2012, doi:10.2316/P.2012.764-127.
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026: Help and comments
%
% Authors:
%   Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    if nargin < 4 
            Flag_baseline_alignment = 1;
   end

    % Any failure (too few R-peaks, bad input) gives an all-NaN feature vector, so that
    % a batch feature extraction does not stop on one record
    try
            % Cardiac phase: linear over each RR interval, 0 at the R-peaks, wrapped at +-pi
            [phase, ~] = phase_calculator(r_peak_impulse_train);                                      
            % Bin-wise mean beat in the phase domain
            [feature_vec,~, ~, ~, ~] = avg_beat_calculator_phase_domain(data,phase,num_phase_beans, Flag_baseline_alignment); 
                
            feature_vec = round(feature_vec, 3);
            % Convert Inf to NaN
            feature_vec(isinf(feature_vec)) = NaN;

    catch
            
            feature_vec = nan(1,num_phase_beans);

    end
        
    % Feature names, units and descriptions, one per phase bin
    for n = 1:num_phase_beans
                feature_info.names{n} = string(['mean_ecg_beat_sample_', num2str(n)]);
                feature_info.units{n} = "uv";
                feature_info.description{n} = string(['Average ECG beat sample ', num2str(n)]);
    end
