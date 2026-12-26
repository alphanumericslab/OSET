function [P_observ_cond_to_state,P_observ_cond_to_state_comp] = gmm_pdf( P_all , mu_all  , sigma_all  , observations_time_series   ,  state_numbers ,  dimension_numbers_index , num_gmm_component  )
% gmm_pdf - Emission probabilities of Gaussian mixture models with full covariance matrices (missing values allowed).
%
%   Evaluates, for every hidden state of every channel of a multichannel
%   HMM/CHMM/LSIM, the GMM emission density of the observation at every time
%   sample:
%     p(y^c_t | v^c_t = s) = sum_k P(c, s, k) * N(y^c_t; mu(c, s, k), Sigma(c, s, k)),
%   where y^c_t is the D_c-dimensional observation of channel c. Missing
%   values (NaN) are marginalized out exactly: for a Gaussian, the marginal
%   density of the observed dimensions uses the corresponding entries of the
%   mean and the corresponding sub-block of the covariance. The samples are
%   grouped by their pattern of missing dimensions so that each pattern is
%   evaluated with one call of mvnpdf. gmm_pdf_fast is the faster
%   equivalent for diagonal covariances.
%
% Syntax:
%   [P_observ_cond_to_state, P_observ_cond_to_state_comp] = gmm_pdf(P_all, mu_all, sigma_all, observations_time_series, state_numbers, dimension_numbers_index, num_gmm_component)
%
% Inputs:
%   P_all - C x max(M) x max(K) mixture weights P(c, s, k).
%   mu_all - sum(D) x max(M) x max(K) means; rows
%       dimension_numbers_index(c)+1 : dimension_numbers_index(c+1) belong to
%       channel c.
%   sigma_all - sum(D) x max(D) x max(M) x max(K) covariance matrices; the
%       D_c x D_c covariance of channel c occupies the rows of channel c and
%       the first D_c columns. Must be positive definite (mvnpdf).
%   observations_time_series - sum(D) x T stacked observations of all
%       channels (NaN = missing).
%   state_numbers - vector of the numbers of states M_c of the C channels.
%   dimension_numbers_index - [0; cumsum(D)] (C + 1 values).
%   num_gmm_component - vector of the numbers of GMM components K_c.
%
% Outputs:
%   P_observ_cond_to_state - sum(M) x T emission densities; row
%       sum(M(1:c-1)) + s is state s of channel c (states of all channels
%       stacked).
%   P_observ_cond_to_state_comp - sum(M) x max(K) x T weighted contribution
%       P(c, s, k) * N(...) of every component (zero for unused components).
%
% Requirements:
%   Statistics and Machine Learning Toolbox (mvnpdf)
%
% TODO:
%   - if ~isempty(~temp_pattern) is always true (probably any(~temp_pattern)),
%     so an observation with all dimensions missing reaches mvnpdf with no
%     columns and errors (stats:mvnpdf:TooFewDimensions, "X must have at
%     least one column.") instead of a probability of 1; the Python port
%     raises the same error. Kept.
%   - indexvalid is unused. Kept.
%
% Source:
%   From the chmm-lsim-matlab-toolbox of Sajjad Karimi (a MATLAB toolbox for
%      HMMs, CHMMs and LSIMs in multichannel data processing, modeling and
%      classification;
%      https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox), file
%      common function/gmm_pdf.m; included in OSET with the author's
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

indexvalid =[];

C = length(state_numbers);
[~ , T_all]=   size(observations_time_series) ;

P_observ_cond_to_state_comp = zeros(sum(state_numbers), max(num_gmm_component), T_all);

for zee =  1:C
    % Observations of channel zee and their distinct patterns of missing
    % dimensions (one row per pattern).
    current_observations = observations_time_series( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1), :);
    nan_indexes = isnan(current_observations');
    nans_patterns = unique(nan_indexes,'rows');

    for s = 1:state_numbers(zee)
        for k = 1:num_gmm_component(zee)
            current_mu = squeeze(mu_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  s , k));
            current_sig =sigma_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1), 1:(dimension_numbers_index(zee+1)-dimension_numbers_index(zee)), s , k);

            % Marginal density of the observed dimensions, one pattern at a time.
            for i = 1 : size (nans_patterns ,1)

                temp_pattern = nans_patterns(i ,:) ;
                [this_pat_loc,~] = ismember(nan_indexes , temp_pattern,'rows');

                X = current_observations(~temp_pattern,this_pat_loc)';
                current_mu_temp = current_mu(~temp_pattern);
                current_sig_temp = current_sig(~temp_pattern,~temp_pattern);
                % TODO: see the help (always true; all-missing errors in mvnpdf)
                if ~isempty(~temp_pattern)
                    PDFs = mvnpdf(X, current_mu_temp(:)', current_sig_temp);
                else
                    PDFs = ones(size(X,1),1);
                end
                P_observ_cond_to_state_comp(sum(state_numbers(1:zee-1))+s,k,this_pat_loc) = P_all(zee,s ,k)*PDFs;
            end

        end
    end
end

% State densities: sum of the weighted component densities (a single state
% keeps the 1 x T orientation after squeeze).
P_observ_cond_to_state = squeeze( sum( P_observ_cond_to_state_comp , 2) );

if(size(P_observ_cond_to_state,2)==1&&size(P_observ_cond_to_state_comp,1)==1)
    P_observ_cond_to_state=P_observ_cond_to_state';
end



end
