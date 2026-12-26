function [P_observ_cond_to_state,P_observ_cond_to_state_comp] = gmm_pdf_fast( P_all , mu_all  , sigma_all  , observations_time_series   ,  state_numbers ,  dimension_numbers_index , num_gmm_component  )
% gmm_pdf_fast - Emission probabilities of Gaussian mixture models with diagonal covariances (vectorized).
%
%   Same outputs as gmm_pdf, for diagonal covariance matrices (sigma_all
%   holds the variances). With a diagonal covariance the Gaussian density of
%   a channel is the product of univariate densities of its dimensions, so
%   the log-density is a sum over the dimensions:
%     log N(y; mu, diag(s2)) = sum_d [-(y_d - mu_d)^2/(2 s2_d) - log(s2_d)/2 - log(2*pi)/2].
%   All states, components and time samples are evaluated at once on
%   sum(D) x T x max(M) x max(K) arrays; the per-channel sums are cumulative
%   sums over the stacked dimensions differenced at the channel boundaries.
%   Missing values (NaN) are marginalized out by dropping their terms from
%   the sum (the observation is replaced by the mean and the log-variance
%   term set to zero). Used by em_lsim and viterbi_chmm for diagonal
%   covariances.
%
% Syntax:
%   [P_observ_cond_to_state, P_observ_cond_to_state_comp] = gmm_pdf_fast(P_all, mu_all, sigma_all, observations_time_series, state_numbers, dimension_numbers_index, num_gmm_component)
%
% Inputs:
%   P_all - C x max(M) x max(K) mixture weights.
%   mu_all - sum(D) x max(M) x max(K) means; rows
%       dimension_numbers_index(c)+1 : dimension_numbers_index(c+1) belong to
%       channel c.
%   sigma_all - sum(D) x max(M) x max(K) variances (same layout).
%   observations_time_series - sum(D) x T stacked observations of all
%       channels (NaN = missing).
%   state_numbers - vector of the numbers of states M_c of the C channels.
%   dimension_numbers_index - [0; cumsum(D)] (C + 1 values).
%   num_gmm_component - vector of the numbers of GMM components K_c.
%
% Outputs:
%   P_observ_cond_to_state - sum(M) x T emission densities; row
%       sum(M(1:c-1)) + s is state s of channel c.
%   P_observ_cond_to_state_comp - sum(M) x max(K) x T weighted contribution
%       of every component.
%
% Notes:
%   - Unused slots: every state slot up to max(M) and every component slot up
%     to max(K) is evaluated (the outputs keep the M_c states of channel c,
%     summed over all max(K) component slots). The slots beyond a channel's
%     own K_c components must therefore be padded with weight 0, mean 0 and
%     variance 1, as em_lsim and viterbi_chmm do; a variance of 0 there gives
%     0/0 and NaN densities for that channel.
%
% TODO:
%   - When every channel is one-dimensional, log(2*pi)/2 is subtracted for
%     missing (NaN) samples too: a missing sample contributes P/sqrt(2*pi)
%     instead of P (the multi-dimensional branch zeroes it). Same scale for
%     all states (no effect on the posteriors), but the log-likelihood of
%     em_lsim is lowered by 0.919 (log(2*pi)/2) per missing sample, and its
%     AIC and BIC are raised by 1.838. Candidate: always use the general
%     branch. Kept.
%   - Several dimensions: the log-density of a channel is the difference of a
%     cumulative sum over the stacked dimensions of all channels, so a very
%     large standardized residual in one channel (an outlier or a very small
%     variance: about 1e8 standard deviations and more) removes, by round-off,
%     the terms of the channels stacked after it; their densities then tend to
%     exp(-1) and to 1 instead of their own values (for a standard normal at
%     its mean, 0.3989). Candidate: sum the log terms over each channel's own
%     rows, with a test of invariance to the channel order. Kept (frozen LSIM
%     family; v5.1.0 audit, item X-07).
%
% Source:
%   From the chmm-lsim-matlab-toolbox of Sajjad Karimi (a MATLAB toolbox for
%      HMMs, CHMMs and LSIMs in multichannel data processing, modeling and
%      classification;
%      https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox), file
%      common function/gmm_pdf_fast.m; included in OSET with the author's
%      permission (confirmed 2026-12-22), with an OSET help header and a
%      Python port. The rest of the toolbox is kept in
%      third_party/chmm-lsim-matlab-toolbox/. Details under Revision
%      History.
%
% References:
%   Karimi, S., & Shamsollahi, M. B. (2023). Tractable maximum likelihood
%   estimation for latent structure influence models with applications to
%   EEG & ECoG processing. IEEE Transactions on Pattern Analysis and Machine
%   Intelligence, 45(8), 10466-10477. doi:10.1109/TPAMI.2023.3244130
%
% Revision History:
%   2026: Included in OSET (code unchanged; OSET help and comments)
%   2026 (v5.1.0): Help only (code unchanged): padding of the unused
%       component slots stated; TODO note on the cancellation between
%       channels for a very large residual; the missing sample note says
%       that the log-likelihood is lowered and AIC and BIC are raised
%   2026 (v5.1.0): Help only (code unchanged): the source toolbox is cited under its present
%       name and address, chmm-lsim-matlab-toolbox (the repository was renamed; the former
%       address is dead)
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Sajjad Karimi
%   Reza Sameni, 2026: OSET integration and documentation
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Rows of the valid (channel, state) pairs in the max(M) x C state grid.
indexvalid =[];
for zee =  1:length(state_numbers)
    indexvalid = cat(1, indexvalid , ( (zee-1)*max(state_numbers)+1:(zee-1)*max(state_numbers)+state_numbers(zee) )');
end

[~ , T_all]=   size(observations_time_series) ;

% Replicate observations and parameters on sum(D) x T x max(M) x max(K) arrays.
observations_time_series = repmat(observations_time_series , 1 , 1, max(state_numbers) , max(num_gmm_component));

mu_all = reshape(mu_all , size(mu_all,1) , 1 , size(mu_all , 2) , size(mu_all , 3) );
mu_all = repmat(mu_all , 1 , T_all , 1 ,1);


sigma_all = reshape(sigma_all , size(sigma_all,1) , 1 , size(sigma_all , 2) , size(sigma_all , 3) );
sigma_all = repmat(sigma_all , 1 , T_all , 1 ,1);

P_all = reshape(P_all , size(P_all,1) , 1 , size(P_all , 2) , size(P_all , 3) );
P_all = repmat(P_all , 1 , T_all , 1 ,1);


% Per-dimension Gaussian log terms; a missing value is replaced by the mean
% (zero quadratic term) and its log-variance term is dropped.
ind_nan = isnan(observations_time_series);
observations_time_series(ind_nan) = mu_all(ind_nan);
quadform = (observations_time_series - mu_all).^2 ./sigma_all;

logSqrtDetSigma = 0.5*log(sigma_all);

logSqrtDetSigma (ind_nan)=0;

% One dimension per channel: the density is the univariate one.
if(sum(diff(dimension_numbers_index)==1)==length(dimension_numbers_index)-1)

    % TODO: see the help (missing samples not excluded here)
    d = 1;
    PDFs = P_all.*exp(-0.5*quadform - logSqrtDetSigma - d*log(2*pi)/2);

else

    % Several dimensions: sum the log terms of each channel (cumulative sum
    % differenced at the channel boundaries), the normalization term being
    % dropped for missing dimensions.
    D = log(2*pi)/2;
    D = repmat(D , size(quadform,1) , size(quadform,2) , size(quadform,3) , size(quadform,4));
    D(ind_nan)  = 0;
    logvalue = cumsum(-0.5*quadform - logSqrtDetSigma - D);
    logvalue = cat(1,zeros(1, size(quadform,2) , size(quadform,3) , size(quadform,4)) , logvalue);
    PDFs = P_all.*exp( logvalue(dimension_numbers_index(2:end)+1 , :,:,:) - logvalue( dimension_numbers_index(1:end-1)+1 , :,:,:) );

end

% Reorder to (state, channel, component, time), stack the states of all
% channels and keep the valid ones; sum over the components.
PDF_permuted = permute(PDFs , [3,1,4,2]);
P_observ_cond_to_state_comp = reshape(PDF_permuted , size(PDF_permuted,1)*size(PDF_permuted,2) , size(PDF_permuted,3) , size(PDF_permuted,4));
P_observ_cond_to_state_comp = P_observ_cond_to_state_comp(indexvalid,:,:);
P_observ_cond_to_state = squeeze( sum( P_observ_cond_to_state_comp , 2) );

if(size(P_observ_cond_to_state,2)==1&&size(P_observ_cond_to_state_comp,1)==1)
    P_observ_cond_to_state=P_observ_cond_to_state';
end



end
