function [eeg_refined, Delta, delta] = eog_canceller_nsca(eeg, eog, fs, power_env_wlen, num_itr, th_method, th_value, num_comp_est_method, shrinkage_method, shrinkage_params, adapt_reference, flagplot)
% eog_canceller_nsca - Removes ocular (EOG) artifacts from multichannel EEG by iterative nonstationary component analysis (NSCA).
%
%   Eye blinks and movements add large, transient, spatially correlated
%   artifacts to the EEG. They are nonstationary: their power is
%   concentrated in short segments, which can be located on an EOG
%   reference. The method of Sameni and Gouy-Pailler (2014) uses this
%   nonstationarity to separate the ocular subspace from the background
%   EEG and to remove it by deflation [1, 2]. Each iteration:
%   1. Detection: the power envelope of the reference (the RMS of the EOG
%      channels, then the updated reference, see adapt_reference) is
%      thresholded (th_method, th_value); the samples above the threshold
%      are the high-EOG-power segments, the others the low-power segments.
%   2. Separation: NSCA (nsca) computes the generalized eigenvectors of the
%      EEG covariance over the high-power segments versus the covariance
%      over the whole record. The components are sorted by the ratio of
%      their energy in the EOG segments to their total energy, so the first
%      ones span the ocular subspace.
%   3. Dimension: the number of ocular components is fixed
%      (shrinkage_params.num_noise_gevds) or estimated from the eigenvalue
%      spectrum of the normalized EEG in the high-power segments against the
%      background-noise variance of the low-power segments
%      (dimension_estimation, 'opt').
%   4. Shrinkage: the ocular components are removed ('remove', a single
%      step that reduces the rank of the data) or replaced by their
%      residual after wavelet denoising ('wden': the smooth, large ocular
%      waveform is estimated by wden and subtracted, the residual EEG is
%      kept), and the EEG is reconstructed from the components.
%   The iterations stop after num_itr steps or when the threshold leaves
%   no high-power (or no low-power) sample. Delta and delta, the fraction
%   of the EEG energy in the high-power segments, monitor the artifact
%   reduction across iterations.
%
% Syntax:
%   [eeg_refined, Delta, delta] = eog_canceller_nsca(eeg, eog, fs, power_env_wlen, num_itr, th_method, th_value, num_comp_est_method, shrinkage_method, shrinkage_params, adapt_reference, flagplot)
%
% Inputs:
%   eeg: Noisy EEG, channels x samples (any amplitude unit).
%   eog: EOG reference(s), channels x samples; a vector (any orientation)
%       is one reference channel (any amplitude unit).
%       The reference is the RMS over the EOG channels at each sample. []
%       uses the first EEG channel (not recommended).
%   fs: Sampling frequency (Hz).
%   power_env_wlen: Length of the moving-average window of the power
%       envelope (s), applied forward and backward (see Notes).
%   num_itr: Maximum number of iterations (1 for shrinkage_method 'remove').
%   th_method: Threshold of the high-power segment detection:
%       'absolute': th_value is the envelope threshold, in the units of the
%           reference, the units of eog (of eeg when eog is []); it needs
%           adapt_reference 'no' when num_itr > 1 (error
%           eog_canceller_nsca:absoluteAdapted otherwise): with 'top-gevd'
%           or 'top-few-gevd' the reference of the later iterations is built
%           from the NSCA components, which are dimensionless (unit power),
%           so an absolute threshold would be compared with a dimensionless
%           envelope. The relative methods below do not depend on the units
%           of the reference;
%       'envelope-mean-fraction': th_value times the mean of the envelope;
%       'envelope-median-fraction': th_value times its median;
%       'envelope-prctile': the th_value-th percentile of the envelope.
%   th_value: Threshold value, interpreted according to th_method.
%   num_comp_est_method: Number of ocular components denoised per
%       iteration: 'fixed' (shrinkage_params.num_noise_gevds) or 'opt'
%       (estimated by dimension_estimation). At most channels - 1, with a
%       warning.
%   shrinkage_method: 'remove' (the ocular components are set to zero;
%       num_itr must be 1) or 'wden' (wavelet denoising, see
%       shrinkage_params).
%   shrinkage_params: Struct of the method parameters: num_noise_gevds
%       ('fixed'); TPTR, SORH, SCAL, NUM, WNAME ('wden', the inputs of wden
%       in that order).
%   adapt_reference: Reference of the next iteration: 'no' (the EOG
%       reference is kept), 'top-gevd' (the first NSCA component) or
%       'top-few-gevd' (the RMS of the ocular components; in an iteration
%       with zero estimated components the reference is kept, with the
%       warning eog_canceller_nsca:noComponents).
%   flagplot: 0: no plot; 1: the reference, its envelope and the detected
%       segments; 2: the same in three panels; 3: as 1, plus the plots of
%       dimension_estimation ('opt').
%
% Outputs:
%   eeg_refined: Denoised EEG, channels x samples (units of eeg).
%   Delta: Dimensionless energy of the EEG in the high-power segments relative to its
%       total energy, trace(X_h*X_h')/trace(X*X'), one value per completed
%       iteration (column vector).
%   delta: The same ratio per channel, iterations x channels.
%
% Requirements:
%   Signal Processing Toolbox (filtfilt)
%   Wavelet Toolbox, optional (wden): only for shrinkage_method 'wden'
%   Statistics and Machine Learning Toolbox, optional (via dimension_estimation): only for
%     num_comp_est_method 'opt'
%
% Notes:
%   - Actual EOG channels give a much better detection than the first EEG
%     channel (eog = []).
%   - The power envelope is the square root of the squared reference
%     smoothed by a moving average of round(power_env_wlen*fs) samples
%     applied forward and backward (filtfilt): an effective triangular
%     window of twice that length. Negative values of the smoothed power
%     (rounding, edge extension of filtfilt) are set to 0 before the square
%     root.
%   - The thresholds and power_env_wlen depend on the recording (sampling
%     rate, EOG amplitude, blink rate); they usually need tuning per dataset.
%   - In 'opt', each EEG channel is normalized by its standard deviation over
%     the low-power segments, so the background noise variance passed to
%     dimension_estimation (that of the first channel) is about 1.
%
% Example:
%   % Two wavelet-denoising iterations, 4 ocular components per iteration,
%   % segments above twice the median envelope of the EOG; eeg (channels x
%   % samples) and eog (EOG channels x samples) recorded at fs = 250 Hz
%   prm = struct('num_noise_gevds', 4, 'TPTR', 'sqtwolog', 'SORH', 's', ...
%       'SCAL', 'sln', 'NUM', 6, 'WNAME', 'sym5');
%   eeg_clean = eog_canceller_nsca(eeg, eog, 250, 0.1, 2, ...
%       'envelope-median-fraction', 2, 'fixed', 'wden', prm, 'top-few-gevd', 0);
%
% References:
%   [1] R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising
%       algorithm for removing electroencephalogram ocular artifacts,"
%       Journal of Neuroscience Methods, vol. 225, pp. 97-105, 2014,
%       doi:10.1016/j.jneumeth.2014.01.024.
%   [2] R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure
%       for subspace decomposition," IEEE Transactions on Signal Processing,
%       vol. 58, no. 4, pp. 2363-2374, 2010, doi:10.1109/TSP.2009.2037353.
%
% Revision History:
%   2008: First release.
%   2024: Renamed from deprecated version EOGRemoval(); documentation update.
%   2026: delta is returned as documented, iterations x channels (it was one
%       long column). The power envelope is sqrt(max(., 0)) of the smoothed
%       power (a rounding-level negative value gave a complex envelope).
%       With 'top-few-gevd' and zero estimated components the reference is
%       kept, with a warning (it became NaN). The error of an unknown
%       num_comp_est_method names that input. Calls nsca (renamed from
%       nonstationary_component_analysis; a rank-deficient covariance is
%       regularized, results unchanged otherwise). The plot y-axes read
%       'Amplitude (units of the reference)' (they read mV, a unit the
%       function does not assume).
%   2026: th_method 'absolute' with an adapted reference ('top-gevd' or
%       'top-few-gevd') and num_itr > 1 raises the error
%       eog_canceller_nsca:absoluteAdapted: the adapted reference is
%       dimensionless, so an absolute threshold in the units of eog loses
%       its meaning after the first iteration.
%   2026 (v5.1.0): A vector eog of any orientation is one reference channel
%       (a column was taken as one-sample channels and failed in the
%       envelope filter).
%   2026 (v5.1.0): The error for 'remove' with num_itr other than 1 has an identifier
%       (eog_canceller_nsca:removeIterations).
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% 'remove' is a single step (it leaves rank-deficient data for a further NSCA)
if isequal(shrinkage_method, 'remove') && num_itr > 1
    error('eog_canceller_nsca:removeIterations', 'when shrinkage_method = ''remove'', num_itr must be 1 (single step)')
end
% An absolute threshold is in the units of eog: the adapted reference of the later iterations is dimensionless
if strcmp(th_method, 'absolute') && ~strcmp(adapt_reference, 'no') && num_itr > 1
    error('eog_canceller_nsca:absoluteAdapted', ...
        'th_method ''absolute'' (a threshold in the units of eog) needs adapt_reference ''no'' when num_itr > 1: the adapted reference is dimensionless');
end

if isempty(eog)
    eog = eeg(1,:);
elseif isvector(eog)
    eog = eog(:)'; % a vector of any orientation is one reference channel
end

% the reference is the RMS of the EOG channels at each sample
power_env_wlen_in_samples = round(fs * power_env_wlen);
num_ch = size(eeg, 1);
num_samp = size(eeg, 2);
reference_channel = sqrt(mean(eog.^2, 1));
eeg_refined = eeg;

Delta = [];
delta = [];
for i = 1 : num_itr
    % power envelope of the reference: zero-phase moving average of its square (forward-backward,
    % an effective triangular window); max(., 0): the smoothed power can be slightly negative
    % (rounding, filtfilt's edge extension)
    power_envelope = sqrt(max(filtfilt(ones(1,power_env_wlen_in_samples), power_env_wlen_in_samples, reference_channel.^2), 0));

    % high-EOG-power segments (the window of interest of NSCA) and low-power segments (background)
    switch th_method
        case 'absolute'
            I_high_power = power_envelope > th_value;
            I_low_power = power_envelope <= th_value;
        case 'envelope-mean-fraction'
            I_high_power = power_envelope > th_value * mean(power_envelope);
            I_low_power = power_envelope <= th_value * mean(power_envelope);
        case 'envelope-median-fraction'
            I_high_power = power_envelope > th_value * median(power_envelope);
            I_low_power = power_envelope <= th_value * median(power_envelope);
        case 'envelope-prctile'
            th = prctile(power_envelope, th_value);
            I_high_power = power_envelope > th;
            I_low_power = power_envelope <= th;
        otherwise
            error('undefined power thresholding method');
    end
    % plot the detected EOG segments
    if flagplot == 1 || flagplot == 3
        t = (0:num_samp-1)/fs;
        figure;
        plot(t, reference_channel,'b','linewidth',0.5);
        hold on
        plot(t, power_envelope,'r','linewidth',2);
        plot(t(I_high_power),power_envelope(I_high_power),'k.','linewidth',2);
        grid;
        set(gca,'Box','On','FontSize',16);
        legend('Reference channel', 'Power envelope', 'Detected segments');
        ylabel('Amplitude (units of the reference)');
        xlabel('time(s)');
        axis tight;
    elseif flagplot == 2
        p = zeros(1,num_samp);
        p(I_high_power) = 1;
        t = (0:num_samp-1)/fs;
        figure;
        subplot(311);
        plot(t, reference_channel,'k','linewidth',0.5);
        grid;
        set(gca,'Box','On','FontSize',16);
        set(gca,'XTickLabel',[]);
        ylabel('Amplitude (units of the reference)');
        axis tight;

        subplot(312);
        plot(t, power_envelope,'k','linewidth',2);
        grid;
        set(gca,'Box','On','FontSize',16);
        set(gca,'XTickLabel',[]);
        ylabel('Normalized Energy');

        subplot(313);
        plot(t,p,'k','linewidth',2);
        grid;
        set(gca,'Box','On','FontSize',16);
        ylabel('Activation Pulse');
        xlabel('time(s)');
    end

    % nothing left to contrast: no artifact segment or no background segment
    if isempty(find(I_high_power,1)) || isempty(find(I_low_power,1))
        break
    end

    % fraction of the EEG energy in the high-power segments (all channels, then per channel);
    % it decreases as the ocular artifacts are removed
    Delta0 = trace(eeg_refined(:,I_high_power)*eeg_refined(:,I_high_power)')/trace(eeg_refined(:,1:num_samp)*eeg_refined(:,1:num_samp)');
    delta0 = diag(eeg_refined(:,I_high_power)*eeg_refined(:,I_high_power)')./diag(eeg_refined(:,1:num_samp)*eeg_refined(:,1:num_samp)');

    Delta = cat(1, Delta, Delta0);
    delta = cat(1, delta, delta0'); % one row per iteration

    % NSCA: GEVD of the covariance over the high-power segments vs the whole record; the
    % components are sorted by the energy ratio, the first ones span the ocular subspace
    [y, ~, A] = nsca(eeg_refined, I_high_power, 1:num_samp);
    A = real(A);
    y = real(y);

    switch num_comp_est_method
        case 'fixed' % fixed number of channels corresponding to the largest generalized eigenvalues
            num_ch_den_per_itr = shrinkage_params.num_noise_gevds;
        case 'opt' % estimate the EOG dimensions embedded in background EEG noise
            % channels normalized by their background (low-power) SD, so the noise variance is ~1
            eeg_refined_normalized = (eeg_refined - mean(eeg_refined,2))./repmat(std(eeg_refined(:,I_low_power),[],2), 1, num_samp); % normalize data
            [~, ~, ~, ~, ~, num_ch_den_per_itr] = dimension_estimation(eeg_refined_normalized(:,I_high_power), var(eeg_refined_normalized(1,I_low_power)), flagplot == 3);
        otherwise
            error('undefined method for estimating the number of components (num_comp_est_method)');
    end
    % keep at least one component: the EEG cannot be entirely ocular
    if num_ch_den_per_itr >= num_ch
        warning('num_ch_den_per_itr more than or equal to the number of channels');
        num_ch_den_per_itr = num_ch - 1;
    end

    switch shrinkage_method
        case 'remove' % back-projection of the non-ocular components only
            eeg_refined = A(:, num_ch_den_per_itr + 1 : end) * y(num_ch_den_per_itr + 1 : end, :);
        case 'wden' % wavelet denoising
            % wden extracts the smooth, large ocular waveform of each ocular component; the
            % residual (the EEG content of the component) is kept
            y_den = y;
            for k = 1 : num_ch_den_per_itr
                eog_est = wden(y_den(k,:), shrinkage_params.TPTR, shrinkage_params.SORH, shrinkage_params.SCAL, shrinkage_params.NUM, shrinkage_params.WNAME);
                y_den(k,:) = y_den(k,:) - eog_est;
            end
            eeg_refined = A * y_den;
        otherwise
            error('undefined shrinkage method');
    end

    % reference of the next iteration
    switch adapt_reference
        case 'no'
            % keep the reference
        case 'top-gevd'
            reference_channel = y(1,:);
        case 'top-few-gevd'
            if num_ch_den_per_itr > 0
                reference_channel = sqrt(mean(y(1:num_ch_den_per_itr,:).^2, 1));
            else % no component: the mean over none would give a NaN reference
                warning('eog_canceller_nsca:noComponents', ...
                    'No EOG component estimated in iteration %d: the reference is kept.', i);
            end
        otherwise
            error('Undefined reference adaptation method');
    end

end
