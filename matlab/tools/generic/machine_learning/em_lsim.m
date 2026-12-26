function [pi_0_lsim , coupling_tetha_IM , transition_matrices_IM ,  gmm_para_lsim ,  AIC, log_likelyhood, BIC, pi_steady] = em_lsim( channels_observations , channel_num_states , num_gmm_component , max_itration , extra, init_model)
% em_lsim - Expectation-maximization training of a latent structure influence model (LSIM) with Gaussian mixture emissions.
%
%   An LSIM describes C interacting channels (e.g., ECG leads, EEG/ECoG
%   electrodes, or several features of the same beat), each with its own
%   hidden Markov chain v^c_t of M_c states and its own Gaussian mixture
%   (GMM) emission density. The channels influence each other through a
%   convex combination of pairwise transition matrices (influence model):
%     P(v^z_t | v_{t-1}) = sum_c theta(c, z) * A^{c,z}(v^c_{t-1}, v^z_t),
%   where A^{c,z} is the M_c x M_z transition matrix from channel c to
%   channel z and the coupling coefficients theta(:, z) sum to 1. Unlike the
%   coupled HMM, the number of parameters grows quadratically, not
%   exponentially, with the number of channels.
%
%   The parameters are estimated with the re-estimation (EM) algorithm of
%   Karimi and Shamsollahi (2023):
%   - E-step: a scaled forward-backward pass on the marginal (per-channel)
%     one-slice posteriors of every trial (local function
%     forward_backward_chmm_kernel); the backward variables of the source
%     channels are combined with closed-form weights from the reference;
%   - M-step: initial probabilities (posterior at the first sample of every
%     trial), pairwise transition matrices and coupling coefficients (from
%     the expected pairwise transitions), and the GMM weights, means and
%     covariances of every state (posterior-weighted, missing values
%     ignored; 0.001 times the channel variance is added to the covariances
%     to keep them positive definite).
%   The log-likelihood is the sum of the log scaling coefficients of the
%   forward pass; AIC and BIC use the number of free parameters of the
%   model. Typical use in OSET: fitting a two-channel LSIM to ECG beat
%   features to locate wave boundaries (lsim_fit_detect).
%
% Syntax:
%   [pi_0_lsim, coupling_tetha_IM, transition_matrices_IM, gmm_para_lsim, AIC, log_likelyhood, BIC, pi_steady] = ...
%       em_lsim(channels_observations, channel_num_states, num_gmm_component, max_itration, extra)
%   [...] = em_lsim(channels_observations, channel_num_states, num_gmm_component, max_itration, extra, init_model)
%
% Inputs:
%   channels_observations - C x R cell array; cell (c, r) is the D_c x T_r
%       observation sequence of channel c in trial r (NaN = missing value).
%       All channels of a trial have the same length T_r.
%   channel_num_states - vector of the numbers of hidden states M_c.
%   num_gmm_component - vector of the numbers of GMM components K_c per
%       state of every channel.
%   max_itration - maximum number of EM iterations.
%   extra - struct of options:
%       sigma_diag: 1 for diagonal covariances (default), 0 for full ones;
%       plot: 1 plots the log-likelihood during the iterations (required);
%       check_convergence: > 0 stops (from iteration 10 on) when at least
%           two of the last five log-likelihood increments are below 0.001
%           (required);
%       left2right: 1 keeps zero initial probabilities of init_model (for
%           left-to-right models); 0 (default) adds 1e-4 to them before
%           normalization.
%   init_model - (optional) initial model, struct with fields pi_0_lsim
%       (C x 1 cell of M_c x 1 vectors), coupling_tetha_IM (C x C),
%       transition_matrices_IM_cell (C x C cell of M_c x M_z matrices) and
%       gmm_para_lsim (same format as the output). Without it, the initial
%       and transition probabilities are uniform and the emissions are
%       initialized from a diagonal GMM of M_c*K_c components fitted with
%       fitgmdist (random starts, 20 replicates, 5 iterations); each state
%       takes one component and its K_c - 1 nearest ones (Euclidean
%       distance of the means).
%
% Outputs:
%   pi_0_lsim - C x 1 cell of the M_c x 1 initial state probabilities.
%   coupling_tetha_IM - C x C coupling coefficients theta(c, z) (influence
%       of channel c on channel z; columns sum to 1).
%   transition_matrices_IM - C x C cell; cell (c, z) is the M_c x M_z
%       transition matrix A^{c,z} (rows sum to 1).
%   gmm_para_lsim - C x 1 cell of structs with field gmm_para, a 1 x M_c
%       struct array with fields P (K_c x 1 weights), mu(k).x (D_c x 1
%       means) and sigma(k).x (D_c x 1 variances, or D_c x D_c covariances
%       when extra.sigma_diag = 0).
%   AIC, log_likelyhood, BIC - 1 x (number of iterations) values of every
%       EM iteration.
%   pi_steady - C x 1 cell of the M_c x 1 average posterior state
%       probabilities over all samples.
%   The parameters of the iteration with the largest log-likelihood (from
%   the third iteration on) are returned.
%
% Requirements:
%   Statistics and Machine Learning Toolbox (fitgmdist, statset; via gmm_pdf)
%
% Notes:
%   - The toolbox is needed for fitgmdist and statset without init_model,
%     and for mvnpdf (gmm_pdf) with full covariances.
%   - Without init_model the result depends on the random number generator
%     state (fitgmdist random starts).
%   - An observation with all dimensions missing errors with full
%     covariances (mvnpdf in gmm_pdf), not with diagonal ones.
%   - 'Error: reducing the state or gmm numbers' is displayed when a
%     posterior or mean becomes NaN; fewer states or components are then
%     advised. An error is raised when the log-likelihood is NaN.
%
% TODO:
%   - Full covariances (sigma_diag = 0): the covariance is repaired only when
%     two or more eigenvalues are non-positive (sum(eig(sig_temp)<=0)>1;
%     probably > 0), so a matrix with one is kept.
%     Kept.
%   - The model stored as the best is the one after the M-step of the
%     iteration whose log-likelihood was computed before it: the returned
%     model is one M-step ahead of the iteration with the largest
%     log-likelihood. Kept.
%   - extra.plot and extra.check_convergence are required (read without
%     isfield); warning('off') ... warning('on') around fitgmdist turns all
%     warnings on afterward, whatever the caller's state; a dead debug line
%     (yu = 0) in the forward pass. Candidate: isfield defaults,
%     ws = warning('off'); ...; warning(ws). Kept.
%   - AIC and BIC: the number of parameters counts D^2 entries for a full
%     covariance (D(D+1)/2 are free) and does not count the estimated initial
%     state probabilities (M_c - 1 per channel). Candidate: the independent
%     covariance entries, the initial probabilities and the sum-to-one
%     constraints; it changes the AIC and BIC values, so it is left for a
%     major release (v5.1.0 audit, item X-08). Kept.
%   - Missing values with one-dimensional channels: see the TODO of
%     gmm_pdf_fast (the log-likelihood is lowered by 0.919 per missing sample,
%     AIC and BIC are raised by 1.838). Kept.
%
% Source:
%   From the chmm-lsim-matlab-toolbox of Sajjad Karimi (a MATLAB toolbox for
%      HMMs, CHMMs and LSIMs in multichannel data processing, modeling and
%      classification;
%      https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox), file
%      lsim hmm/em_lsim.m; included in OSET with the author's permission
%      (confirmed 2026-12-22), with an OSET help header and a Python port.
%      The rest of the toolbox is kept in
%      third_party/chmm-lsim-matlab-toolbox/. Details under Revision
%      History.
%
% References:
%   Karimi, S., & Shamsollahi, M. B. (2023). Tractable maximum likelihood
%   estimation for latent structure influence models with applications to
%   EEG & ECoG processing. IEEE Transactions on Pattern Analysis and Machine
%   Intelligence, 45(8), 10466-10477. doi:10.1109/TPAMI.2023.3244130
%   Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected
%   applications in speech recognition. Proceedings of the IEEE, 77(2),
%   257-286, doi:10.1109/5.18626.
%
% Revision History:
%   2026: Included in OSET (code unchanged; OSET help and comments)
%   2026 (v5.1.0): Help only (code unchanged): TODO notes on the parameter
%       count of AIC and BIC and on the sign of the missing-sample bias
%   2026 (v5.1.0): Help only (code unchanged): the source toolbox is cited under its present name
%       and address, chmm-lsim-matlab-toolbox (the repository was renamed; the former address is
%       dead)
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Sajjad Karimi
%   Reza Sameni, 2026: OSET integration and documentation
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Options: diagonal covariances and ergodic models by default.
if isfield(extra,'sigma_diag')
    sigma_diag = extra.sigma_diag;
else
    sigma_diag = 1;
end

if ~isfield(extra,'left2right')
    extra.left2right = 0;
end

% TODO: see the help (extra.plot, extra.check_convergence required)
if(extra.plot==1)
    figure
    drawnow
    pause(0.01)
end

% Dimensions and storage. The states of all channels are stacked in one
% vector of sum(M) rows: channel c occupies rows state_numbers_index(c)+1 to
% state_numbers_index(c+1); the GMM parameters are stored as arrays
% (dimension x state x component) for the vectorized GMM densities.
C = size(channels_observations , 1);

dim_observation = zeros(C , 1);

for zee = 1:C
    dim_observation(zee,1)  = size( channels_observations{zee,1} ,1);
end

coupling_tetha_IM = ones(C , C )/C;
transition_matrices_IM = ones( sum(channel_num_states) , sum(channel_num_states)  );
pi_0_lsim = zeros( sum(channel_num_states) , 1  );

P_all = zeros( C , max(channel_num_states) , max(num_gmm_component)  );
mu_all = zeros(  sum(dim_observation)  , max(channel_num_states) , max(num_gmm_component)   );

if sigma_diag
    sigma_all =  ones(  sum(dim_observation)  , max(channel_num_states) , max(num_gmm_component) );
else
    sigma_all =  ones(  sum(dim_observation)  , max(dim_observation) , max(channel_num_states) , max(num_gmm_component) );
end

state_numbers_index =  ( [0;cumsum(channel_num_states(:))] );
temp_coupling = zeros(state_numbers_index(end)+1,1);

% Trials are concatenated in time; trail_time_index marks their boundaries.
num_trails = size(channels_observations,2);
length_observation(1,1)= length(channels_observations{1,1}(1,:));

for i=2:num_trails
    length_observation(i,1)= length(channels_observations{1,i}(1,:));
end

T_all = sum(length_observation);

all_observation =  zeros( sum(dim_observation) , T_all  );
dimension_numbers_index =  ( [0;cumsum(dim_observation(:))] );
trail_time_index =  ( [0;cumsum(length_observation(:))] );

% Initial model: copy the given parameters into the stacked arrays ...
if nargin == 6

    transition_matrices_IM_cell = init_model.transition_matrices_IM_cell;
    gmm_para_lsim_cell = init_model.gmm_para_lsim;
    pi_0_lsim_cell = init_model.pi_0_lsim;
    coupling_tetha_IM = init_model.coupling_tetha_IM;


    for zee = 1:C

        Y=channels_observations{zee,1};
        for i=2:num_trails
            Y = cat(2, Y, channels_observations{zee,i});
        end

        all_observation(dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1),:)=Y;


        gmm_para = gmm_para_lsim_cell{zee,1}.gmm_para ;

        for i=1:channel_num_states(zee)
            for k=1:num_gmm_component(zee)

                P_all(zee,i,k) =  gmm_para(i).P(k,1);
                if sigma_diag
                    sigma_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  i , k) = gmm_para(i).sigma(k).x ;
                else
                    sigma_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1), 1:dim_observation(zee), i , k) = gmm_para(i).sigma(k).x ;
                end
                mu_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  i , k) =  gmm_para(i).mu(k).x;

            end
        end
        if extra.left2right ==0
            temp_PI_0 = 0.0001+pi_0_lsim_cell{zee,1};
        else
            temp_PI_0 = pi_0_lsim_cell{zee,1};
        end
        temp_PI_0 = temp_PI_0/sum(temp_PI_0);
        % initial probabilities (a small floor keeps every state reachable
        % unless the model is left-to-right)
        pi_0_lsim(state_numbers_index(zee)+1:state_numbers_index(zee+1) , 1) = temp_PI_0;

        for c=1:C
            % Transition probabilities  M(c) x M(zee)
            transition_matrices_IM( state_numbers_index(c)+1:state_numbers_index(c+1) , state_numbers_index(zee)+1:state_numbers_index(zee+1) ) = transition_matrices_IM_cell{c,zee}  ;
        end

    end


else
    % ... or initialize it from the data: uniform initial and transition
    % probabilities, emissions from one GMM of M_c*K_c components fitted to
    % all samples of the channel.
    for zee = 1:C

        Y=channels_observations{zee,1};

        for i=2:num_trails
            Y = cat(2, Y, channels_observations{zee,i});
        end


        all_observation(dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1),:)=Y;

        % Initialization of emmision probabilties
        disp('Initializing: ')
        max_itr = 5;
        replicates_number = 20;

        init_gmm_numbers = channel_num_states(zee)*num_gmm_component(zee);
        covariance_type = 'diagonal';
        % TODO: see the help (warning state reset)
        warning('off')
        gmm_para  = fine_gmm_fitting( Y, init_gmm_numbers, max_itr, replicates_number, covariance_type);
        warning('on')

        temp_mu = gmm_para.x.mu;
        temp_sigma = gmm_para.x.Sigma;
        P = gmm_para.x.ComponentProportion;

        gmm_para=[];

        % Assign the fitted components to the states: each state takes the
        % first remaining component and the K_c - 1 remaining components
        % with the nearest means.
        for i=1:channel_num_states(zee)


            mu_state = temp_mu(1 ,:)';

            mu_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  i , 1 ) = temp_mu(1 ,:)';
            if sigma_diag
                sigma_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  i , 1) = squeeze(temp_sigma(1,:,1));
            else
                sigma_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1), 1:dim_observation(zee), i , 1) = diag(squeeze(temp_sigma(1,:,1)));
            end
            P_all(zee , i , 1) = P(1);

            P(1)=[];
            temp_mu(1 ,:)=[];
            temp_sigma(:,:,1)=[];


            for k=2:num_gmm_component(zee)

                temp_mu_gmm = mu_state(:,1);
                temp_distance = sum( abs(repmat(temp_mu_gmm,1,size(temp_mu,1)) - temp_mu').^2 );
                [~,ind_min]=min(temp_distance);

                mu_all(  dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  i ,  k) = temp_mu(ind_min ,:)';
                if sigma_diag
                    sigma_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  i , k) = squeeze(temp_sigma(1,:,ind_min));
                else
                    sigma_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1), 1:dim_observation(zee), i , k) = diag(squeeze(temp_sigma(1,:,ind_min)));
                end
                P_all(zee , i , k)=P(ind_min);

                P(ind_min)=[];
                temp_mu(ind_min ,:)=[];
                temp_sigma(:,:,ind_min)=[];

            end

            P_all(zee , i , :)= P_all(zee , i , :)./( sum( P_all(zee , i , :) ,3)  );

        end

        % initial probabilities
        pi_0_lsim(state_numbers_index(zee)+1:state_numbers_index(zee+1) , 1) = ones(channel_num_states(zee) ,1  )/channel_num_states(zee);
        % Transition probabilities  M(c) x M(zee)
        transition_matrices_IM( : , state_numbers_index(zee)+1:state_numbers_index(zee+1) ) =  1/(-state_numbers_index(zee)+state_numbers_index(zee+1));
    end
end


% Buffers of the E-step (all trials concatenated in time).
transitions_matrices_new = transition_matrices_IM;
coupling_tetha_new = coupling_tetha_IM ;
P_all_new = P_all;
mu_all_new = mu_all;
sigma_all_new =  sigma_all;


alpha_T_trails = zeros( sum(channel_num_states) , T_all  );

alpha_trails = zeros( sum(channel_num_states) , T_all );
beta_trails = zeros( sum(channel_num_states) , T_all );

b_c_ot_nc_trails = zeros( sum(channel_num_states) , T_all );
P_observ_cond_to_state_trails = zeros( sum(channel_num_states) , T_all  );
P_observ_cond_to_state_comp_trails = zeros( sum(channel_num_states) , max(num_gmm_component) , T_all  );


% First sample of every trial (for the initial probabilities) and number of
% transitions within the trials (for the coupling coefficients).
gamma_trail_time_index = 1+(trail_time_index(1:end-1));
zeta_trail_time_index = 1:trail_time_index(end);
zeta_trail_time_index(trail_time_index(2:end))=[];
L_T_1 =  ( length(zeta_trail_time_index) );



P_O_model =  zeros( 1 , num_trails );


coupling_transition_all = zeros(state_numbers_index(end) , state_numbers_index(end)   );


% mat_mult_one(i, c) = 1 when stacked state i belongs to channel c; it sums
% or broadcasts quantities between the state and channel levels.
mat_mult_one = zeros( state_numbers_index(end) , C  );

vec_mat_mult=[];
for zee =  1:C
    vec_mat_mult = cat(1,vec_mat_mult, [(zee-1)*state_numbers_index(end) + [state_numbers_index(zee)+1:state_numbers_index(zee+1)]]' );
end

mat_mult_one(vec_mat_mult)=1;


for itr = 1:max_itration

    % Coupled transition matrix: A^{c,z} weighted by theta(c, z).
    for zee = 1:C
        zee_index = state_numbers_index(zee)+1:state_numbers_index(zee+1);
        coupling_transition_all(: , zee_index) =  repmat(mat_mult_one*coupling_tetha_IM(:,zee),1,channel_num_states(zee)).*transition_matrices_IM(:,zee_index)  ;
    end

    % E-step on every trial: posteriors and the expected pairwise
    % transitions, accumulated over time and trials.
    sum3_zeta = 0;

    for tr = 1:num_trails


        [P_O_model(tr) ,alpha_trails(:,trail_time_index(tr)+1:trail_time_index(tr+1)) , beta_trails(:,trail_time_index(tr)+1:trail_time_index(tr+1))  , alpha_T_trails(:,trail_time_index(tr)+1:trail_time_index(tr+1))...
            , b_c_ot_nc_trails(:,trail_time_index(tr)+1:trail_time_index(tr+1)) , P_observ_cond_to_state_trails(:,trail_time_index(tr)+1:trail_time_index(tr+1))...
            , P_observ_cond_to_state_comp_trails(:,:,trail_time_index(tr)+1:trail_time_index(tr+1)) ] = ...
            forward_backward_chmm_kernel( pi_0_lsim , transition_matrices_IM , coupling_tetha_IM,  P_all , mu_all  , sigma_all ,   all_observation(:,trail_time_index(tr)+1:trail_time_index(tr+1)) , state_numbers_index, channel_num_states ,  dimension_numbers_index , num_gmm_component, sigma_diag  );

        zeta_trails = ...
            ( repmat( reshape(alpha_trails(:,trail_time_index(tr)+1:trail_time_index(tr+1)-1).*b_c_ot_nc_trails( : , trail_time_index(tr)+1:trail_time_index(tr+1)-1 ),state_numbers_index(end),1, length_observation(tr,1)-1) ,1,state_numbers_index(end),1).*repmat( reshape(beta_trails(:, trail_time_index(tr)+2:trail_time_index(tr+1) ), 1 , state_numbers_index(end) , length_observation(tr,1)-1),state_numbers_index(end),1,1) ) ;
        sum3_zeta = sum3_zeta + sum(zeta_trails,3);

    end

    sum3_zeta = sum3_zeta.* coupling_transition_all;

    gamma_P0 = alpha_T_trails(: , gamma_trail_time_index);

    % M-step. Initial probabilities: average posterior at the first sample
    % of the trials.
    pi_0_new = mean(gamma_P0,2);

    for zee = 1:C

        zee_index = state_numbers_index(zee)+1:state_numbers_index(zee+1);
        dim_zee = dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1);

        % Transition matrices into channel zee: normalized expected
        % transitions (uniform rows for states never visited).
        sum3_Zeta_zee = sum3_zeta(: , zee_index );
        sum32_Zeta_zee = sum(sum3_Zeta_zee,2);
        temp_Trans_zee  = sum3_Zeta_zee./repmat(sum32_Zeta_zee,1,channel_num_states(zee));
        temp_Trans_zee(isnan(temp_Trans_zee))=1/channel_num_states(zee);
        transitions_matrices_new(: , zee_index) = temp_Trans_zee;

        % Coupling: share of the expected transitions into channel zee that
        % originate from each channel (normalized over the channels below).
        temp_coupling(2:end) = cumsum( sum32_Zeta_zee ,1 );
        coupling_tetha_new(:,zee)= (temp_coupling(state_numbers_index(2:end)+1)-temp_coupling(state_numbers_index(1:end-1)+1)) /L_T_1;

        % Emissions: posterior of every component of every state, then
        % weighted means and covariances; missing samples get zero weight.

        for i = 1:channel_num_states(zee)

            temp_gamma_obs = zeros(num_gmm_component(zee) , T_all );
            for k = 1:num_gmm_component(zee)

                temp_gamma_obs(k,:) = alpha_T_trails( zee_index(i),: ) .* (squeeze( P_observ_cond_to_state_comp_trails(zee_index(i),k,:) )'./P_observ_cond_to_state_trails( zee_index(i),:) );
                temp_gamma_obs(k,isnan(temp_gamma_obs(k,:)))=0;

                Y_update = all_observation(dim_zee,:);
                weight_update = repmat(temp_gamma_obs(k,:),dim_observation(zee,1),1);
                weight_update(isnan(Y_update))=0;
                Y_update(isnan(Y_update))=0;
                % Too few supporting samples: add a unit weight to all samples
                % so that the estimate stays defined.
                if sum(temp_gamma_obs(k,:)>10^-8)<=3 || sum(sum(~isnan(weight_update.*Y_update)&weight_update>0))<2*dim_observation(zee,1)
                    weight_update = weight_update+1;
                end
                mu_all_new( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  i , k ) =  sum( weight_update.*Y_update , 2)./ sum( weight_update , 2);

                if sigma_diag
                    Recentering = Y_update - repmat(mu_all_new( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  i , k ) , 1 , size(Y_update,2));
                    sigma_all_new( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  i , k ) =  0.001*var(all_observation(dim_zee,:),[],2,'omitnan') + ...
                        diag( (weight_update.*Recentering)*Recentering')./sum( weight_update , 2) ;
                else
                    Recentering = all_observation(dim_zee,:) - repmat(mu_all_new( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  i , k ) , 1 , size(Y_update,2));
                    Recentering(isnan(Recentering)) = 0;
                    weight_update = repmat(temp_gamma_obs(k,:),dim_observation(zee,1),1);
                    if sum(temp_gamma_obs(k,:)>10^-8)<=3 || sum(sum(~isnan(weight_update.*Y_update)&weight_update>0))<2*dim_observation(zee,1)
                        weight_update = weight_update+1;
                    end
                    sig_temp = diag(0.001*var(all_observation(dim_zee,:),[],2,'omitnan')) + ((weight_update.*Recentering)*Recentering')/sum(weight_update(1,:));
                    sig_temp = (sig_temp+sig_temp')/2; % enforce symmetry
                    % TODO: see the help (> 1 non-positive eigenvalues)
                    if sum(eig(sig_temp)<=0)>1
                        sig_temp = sig_temp + diag( -min(eig(sig_temp))+ 0.001*var(all_observation(dim_zee,:),[],2,'omitnan')) ;
                    end
                    sigma_all_new( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1), 1:dim_observation(zee), i , k) = sig_temp;
                end

                if(sum(temp_gamma_obs(:)<0)>0||sum(isnan(temp_gamma_obs(:)))>0)||sum(isnan(mu_all_new(:)))>0
                    disp('Error: reducing the state or gmm numbers')
                end

            end

            % Component weights (eps avoids empty components)
            P_all_new(zee , i , 1:num_gmm_component(zee) ) = sum(temp_gamma_obs+eps,2)/sum(temp_gamma_obs(:)+eps);

        end


    end

    % Normalize the coupling so that the influences on each channel sum to 1.
    coupling_tetha_new(isnan(coupling_tetha_new))= 1/C;
    coupling_tetha_new = coupling_tetha_new./sum(coupling_tetha_new);
    pi_steady = sum( alpha_T_trails ,2)/ T_all;

    pi_0_lsim = pi_0_new;
    transition_matrices_IM = transitions_matrices_new;
    coupling_tetha_IM = coupling_tetha_new;
    P_all = P_all_new;
    mu_all = mu_all_new;
    sigma_all =  sigma_all_new;

    % Model selection criteria; the number of free parameters counts the
    % coupling, the transition matrices, the GMM means and (co)variances and
    % the GMM weights.
    if sigma_diag
        AIC(itr)= -2*sum(P_O_model) + 2* ( C*(C-1) +  sum(channel_num_states(:))^2 - C*sum(channel_num_states(:)) + sum(channel_num_states(:).*num_gmm_component(:)*2.*dim_observation(:)) +  sum(channel_num_states(:).*(num_gmm_component(:)-1))  );
        BIC(itr)= -2*sum(P_O_model) + log(T_all)* ( C*(C-1) +  sum(channel_num_states(:))^2 - C*sum(channel_num_states(:)) + sum(channel_num_states(:).*num_gmm_component(:)*2.*dim_observation(:)) +  sum(channel_num_states(:).*(num_gmm_component(:)-1))  );
    else
        AIC(itr)= -2*sum(P_O_model) + 2* ( C*(C-1) +  sum(channel_num_states(:))^2 - C*sum(channel_num_states(:)) + sum(channel_num_states(:).*num_gmm_component(:).*(dim_observation(:)+dim_observation(:).^2)) +  sum(channel_num_states(:).*(num_gmm_component(:)-1))  );
        BIC(itr)= -2*sum(P_O_model) + log(T_all)* ( C*(C-1) +  sum(channel_num_states(:))^2 - C*sum(channel_num_states(:)) + sum(channel_num_states(:).*num_gmm_component(:).*(dim_observation(:)+dim_observation(:).^2)) +  sum(channel_num_states(:).*(num_gmm_component(:)-1))  );
    end
    log_likelyhood(itr) = sum(P_O_model);

    % Convergence: at least two of the last five log-likelihood increments
    % below 0.001 (checked from iteration 10).
    if(extra.check_convergence>0)
        if(itr>9)
            if(sum((diff(log_likelyhood(itr-5:itr)))<0.001)>=2)
                if(extra.plot==1)
                    disp('EM algorithm converged')
                end
                break;
            end
        end
    end

    % Keep the best model (largest log-likelihood), from the third iteration on.
    % TODO: see the help (best model one M-step ahead)
    if(itr>2)

        if(max_AIC<log_likelyhood(end))
            max_AIC = log_likelyhood(end);
            P_all_max = P_all;
            mu_all_max = mu_all;
            sigma_all_max =  sigma_all;
            transitions_matrices_max = transition_matrices_IM;
            coupling_tetha_max = coupling_tetha_IM;
            pi_0_max = pi_0_lsim;
            pi_steady_max = pi_steady;
        end

    else

        max_AIC = log_likelyhood(end);
        P_all_max = P_all;
        mu_all_max = mu_all;
        sigma_all_max =  sigma_all;
        transitions_matrices_max = transition_matrices_IM;
        coupling_tetha_max = coupling_tetha_IM;
        pi_0_max = pi_0_lsim;
        pi_steady_max = pi_steady;

    end

    if(rem(itr,10)==0&&extra.plot==1)
        hold on
        plot(log_likelyhood,'b')
        drawnow
        pause(0.01);
    end

end

if(extra.plot==1)
    hold on
    plot(log_likelyhood,'b')
    pause(0.01);
    disp(['Itr: ',num2str(itr),', Log likelyhood: ',num2str(sum(P_O_model)),', AIC: ',num2str(AIC(end)),', BIC: ',num2str(BIC(end))])
end



% Unpack the best model into the per-channel cell outputs.

P_all = P_all_max;
mu_all = mu_all_max;
sigma_all =  sigma_all_max;

transitions_matrices_out = transitions_matrices_max;
pi_0_out = pi_0_max;
pi_steady_out = pi_steady_max;
coupling_tetha_IM = coupling_tetha_max;

clear Transitions_matrices PI_0 PI_Steady

gmm_para_lsim = cell(C,1);
transition_matrices_IM = cell(C,C);
pi_0_lsim = cell(C,1);
pi_steady = cell(C,1);

for zee = 1:C



    gmm_para=[];

    for i=1:channel_num_states(zee)

        for k=1:num_gmm_component(zee)

            gmm_para(i).P(k,1)=P_all(zee,i,k);
            if sigma_diag
                gmm_para(i).sigma(k).x = sigma_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  i , k)  ;
            else
                gmm_para(i).sigma(k).x = sigma_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1), 1:dim_observation(zee), i , k)  ;
            end
            gmm_para(i).mu(k).x =  mu_all( dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1) ,  i , k);

        end

    end


    gmm_para_lsim{zee,1}.gmm_para = gmm_para;



    % initial probabilities
    pi_0_lsim{zee,1} =  pi_0_out(state_numbers_index(zee)+1:state_numbers_index(zee+1) , 1);
    pi_steady{zee,1} =  pi_steady_out(state_numbers_index(zee)+1:state_numbers_index(zee+1) , 1);

    for c=1:C
        % Transition probabilities  M(c) x M(zee)
        transition_matrices_IM{c,zee} =  transitions_matrices_out( state_numbers_index(c)+1:state_numbers_index(c+1) , state_numbers_index(zee)+1:state_numbers_index(zee+1) ) ;
    end

end


end



function gmm_para  = fine_gmm_fitting( inpute_features, gmm_numbers, max_itr, replicates_number, covariance_type)
% fine_gmm_fitting - GMM fit (fitgmdist) of the D x T features of one channel
%   with gmm_numbers components, random starts, a regularization of 0.01
%   times the smallest feature variance and covariance_type 'diagonal'
%   (default) or 'full'. Up to 10 attempts: an 'Ill-conditioned' failure
%   is retried at once; if that retry fails too, white noise of growing
%   level (0.05*attempt times the feature standard deviation) is added to
%   the features before the next attempt; other failures are simply
%   retried (new random starts). Returns the model (x), its BIC and the
%   number of components.

if nargin <5
    covariance_type = 'diagonal';
end
if nargin <4
    replicates_number = 1;
end

options = statset('Display','off','MaxIter',max_itr);

flag_check = 0;
counter = 0;

while(flag_check==0&&counter<10)
    counter = counter+1;
    try
        this_gmm_model = fitgmdist( inpute_features' , gmm_numbers ,'Start','randSample','Options', options,'Regularize',0.01*min(var(inpute_features,[],2,'omitnan')) , 'CovarianceType',covariance_type,'Replicates',replicates_number);
        BIC_P = this_gmm_model.BIC;
        flag_check=1;

    catch exception
        try
            if(strfind(exception.message,'Ill-conditioned'))
                disp('Requlized +1')
                this_gmm_model = fitgmdist( inpute_features' , gmm_numbers ,'Start','randSample','Options', options,'Regularize',0.01*min(var(inpute_features,[],2,'omitnan')) , 'CovarianceType',covariance_type,'Replicates',replicates_number);
                BIC_P = this_gmm_model.BIC;
                flag_check=1;
            end
        catch

            for i = 1:size(inpute_features,1)
                inpute_features(i,:) = inpute_features(i,:)  + counter*0.05*mean(std(inpute_features(i,:),[],2))*randn(size(inpute_features(i,:) ,1) , size(inpute_features(i,:) ,2));
            end
            disp('Not converge +1')

        end
    end
end

gmm_para.x =  this_gmm_model;
gmm_para.BIC =  BIC_P;
gmm_para.Num_Com = gmm_numbers;

end



function [P_O_model ,alpha , beta , alpha_T , b_c_ot_nc , P_observ_cond_to_state , P_observ_cond_to_state_comp]...
    = forward_backward_chmm_kernel( pi_0_chmm , transition_matrices_convex_comb , coupling_tetha_convex_comb, P_all , mu_all  , sigma_all ,  channel_time_series , state_numbers_index, channel_num_states ,  dimension_numbers_index , num_gmm_component, sigma_diag )
% forward_backward_chmm_kernel - Scaled forward-backward pass of an LSIM on one
%   trial (sum(D) x T stacked observations). All quantities are per channel
%   (marginal one-slice): alpha are the predicted state probabilities,
%   b_c_ot_nc the emission likelihoods divided by the per-channel predictive
%   likelihoods P(o^c_t | o_1..t-1) (the scaling coefficients, whose logs sum
%   to P_O_model), beta the scaled backward variables and alpha_T the
%   posterior state probabilities (each channel normalized to 1).
%   P_observ_cond_to_state(_comp) are the state (component) emission
%   densities.

C =  ( length( channel_num_states ));

T =  ( size( channel_time_series , 2) );

P_ot_c_cond_past = zeros( C , T  );
b_c_ot_nc  = zeros( state_numbers_index(end) , T );

alpha = zeros( state_numbers_index(end) , T  );
alpha_T  = zeros( state_numbers_index(end) , T  );
beta  = zeros( state_numbers_index(end) , T );
a_alpha_b = zeros(state_numbers_index(end) , C , T-1 );




% Emission densities of every state and component (NaN dimensions marginalized).
if sigma_diag
    [P_observ_cond_to_state  ,   P_observ_cond_to_state_comp ]  = ...
        gmm_pdf_fast( P_all , mu_all  , sigma_all  , channel_time_series   ,  channel_num_states ,  dimension_numbers_index , num_gmm_component  );
else
    [P_observ_cond_to_state  ,   P_observ_cond_to_state_comp ]  = ...
        gmm_pdf( P_all , mu_all  , sigma_all  , channel_time_series   ,  channel_num_states ,  dimension_numbers_index , num_gmm_component  );
end

% Index helpers: mat_mult is a sum(M) x C block-diagonal matrix filled through
% vec_mat_mult (channel c's states in column c); diag_zero masks the
% within-channel blocks.
mat_mult = zeros( state_numbers_index(end) , C  );
cuopling_repmat = zeros( state_numbers_index(end) , C  );
cuopling_repmat_beta = zeros( state_numbers_index(end) , C  );
weights_subsystems = zeros( state_numbers_index(end) , C  );
weights_subsystems_opt = weights_subsystems;

P_vz_tm1_vw_t_O = zeros(state_numbers_index(end) , state_numbers_index(end)  , T );
P_vz_tm1_vw_t_O_cond = zeros(state_numbers_index(end) , state_numbers_index(end)  , T );

coupling_transmat = zeros( state_numbers_index(end) , state_numbers_index(end)  );
diag_zero = ones( state_numbers_index(end) , state_numbers_index(end)  );


mat_mult_one = mat_mult;
vec_mat_mult = [];

for zee =  1:C

    zee_index = ( state_numbers_index(zee)+1:state_numbers_index(zee+1) );

    pi_0_chmm(zee_index) = (10^-10+pi_0_chmm(zee_index))/sum(10^-10+pi_0_chmm(zee_index)); % no exact zeros
    vec_mat_mult = cat(1,vec_mat_mult, ((zee-1)*state_numbers_index(end) + ( state_numbers_index(zee)+1:state_numbers_index(zee+1) ) )' );

    % Coupling theta(:, zee) on the rows of channel zee (forward pass) and
    % theta(zee, :) for the backward pass.
    zee_coupling = coupling_tetha_convex_comb(:,zee)';
    cuopling_repmat( zee_index ,: ) = repmat( zee_coupling ,channel_num_states(zee),1);

    diag_zero( zee_index ,  zee_index )= 0 ;

    zee_coupling = coupling_tetha_convex_comb(zee,:);
    cuopling_repmat_beta( zee_index ,: ) = repmat( zee_coupling ,channel_num_states(zee),1);

    zee_coupling = coupling_tetha_convex_comb(zee,:);
    weights_subsystems_opt( zee_index ,: ) = repmat( zee_coupling ,channel_num_states(zee),1);


end


weights_subsystems_opt(isnan(weights_subsystems_opt)) = 1/C;


% Coupled transition matrix theta(c, z) * A^{c,z}.
for zee = 1:C
    zee_index = ( state_numbers_index(zee)+1:state_numbers_index(zee+1) );
    coupling_transmat( : ,  zee_index ) = repmat(cuopling_repmat_beta(:,zee) , 1 , length(zee_index) ).* transition_matrices_convex_comb(: , zee_index);
end


mat_mult_one(vec_mat_mult)=1;

% First sample: prior, per-channel predictive likelihood (scaling
% coefficient) and scaled emission likelihood.
alpha( :  , 1) = pi_0_chmm(:);

P_ot_c_cond_past(: , 1) = mat_mult_one'*(alpha(: , 1).* P_observ_cond_to_state(:,1));
b_c_ot_nc( : , 1) = P_observ_cond_to_state(:,1) ./ (mat_mult_one*P_ot_c_cond_past(: , 1));

% Forward pass: filtered probabilities at t-1, prediction through the coupled
% transitions, scaling coefficients P(o^c_t | o_1..t-1) per channel.
for t = (2:T)

    alpha_tm1_tm1 = alpha(: , t-1).*b_c_ot_nc(:,t-1); % filtered P(v^c_{t-1} | o_1..t-1)

    mat_mult(vec_mat_mult) = alpha_tm1_tm1;


    % Prediction of every channel from every source channel, then the convex
    % combination with the coupling coefficients.
    a_alpha_b( : , : ,t-1)= transition_matrices_convex_comb'*mat_mult ;
    a_alpha_b_coupled = a_alpha_b(  : , : ,t-1).*cuopling_repmat;
    alpha(: , t) = sum( a_alpha_b_coupled , 2);

    P_ot_c_cond_past(: , t) = mat_mult_one'*(alpha(: , t).* P_observ_cond_to_state(:,t));
    % TODO: see the help (dead debug line)
    if sum(P_ot_c_cond_past(: , t)==0)>0
        yu=0;
    end
    emmbed_P_ot_c_cond_past = (mat_mult_one*P_ot_c_cond_past(: , t));
    b_c_ot_nc( : , t) = P_observ_cond_to_state(:,t) ./ emmbed_P_ot_c_cond_past;


    % Pairwise terms (state at t-1, state at t) used by the backward pass.
    P_vz_tm1_vw_t_O_cond(:,:,t) =  ( coupling_transmat + (diag_zero.*repmat( alpha_tm1_tm1' , state_numbers_index(end)  , 1 )) * coupling_transmat );
    P_vz_tm1_vw_t_O(:,:,t) = P_vz_tm1_vw_t_O_cond(:,:,t).*(repmat( alpha_tm1_tm1 , 1 , state_numbers_index(end) )) ;


end



% Backward initialization at the last sample.
beta(: , T) = b_c_ot_nc(: , T);

alpha_T(: , T) =  alpha(: , T).*beta(: , T);

flag_nan = sum(sum(coupling_tetha_convex_comb,2)<=10^(-10))>0; % a channel without influence may give NaN betas


channel_numbers_index = [0,C:C:C^2];
% Backward pass: backward messages from every source channel, combined with
% the closed-form weights d_hat of Karimi and Shamsollahi (2023), then the
% posteriors normalized per channel.
for t = (T-1:-1:1)


    mat_mult(vec_mat_mult) = beta(: , t+1);

    beta_C = P_vz_tm1_vw_t_O_cond(:,:,t+1)*mat_mult ;


    if(C>1)

        % Per channel pair, the quadratic terms f (pairwise) and h (filtered
        % probabilities) are summed over the states by cumulative sums
        % differenced at the channel boundaries; d_hat = (f - g)/(f - h).
        temp = P_vz_tm1_vw_t_O(:,:,t+1);
        temp_2d_f = (temp.^2)./repmat(alpha(: , t+1)', state_numbers_index(end),1 );
        temp_aplha =  alpha(: , t).* b_c_ot_nc( : , t);


        h_zee_temp =  cumsum(temp_aplha.^2);
        h_zee_all = h_zee_temp(state_numbers_index(2:end)) - [0;h_zee_temp(state_numbers_index(2:end-1))] ;
        h_zee_all = repelem(h_zee_all,C,1);

        f_zee_temp = cumsum(temp_2d_f,1);
        f_zee_temp = f_zee_temp(state_numbers_index(2:end),:) - [zeros(1,state_numbers_index(end));f_zee_temp(state_numbers_index(2:end-1),:)] ;
        f_zee_temp = cumsum(f_zee_temp,2);

        f_zee_all = ( f_zee_temp(:,state_numbers_index(2:end)) - [zeros(C,1),f_zee_temp(:,state_numbers_index(2:end-1))] )';
        f_zee_all = f_zee_all(:)+10^-6;

        nume_temp = cumsum(f_zee_all./(f_zee_all-h_zee_all));
        nume_temp = nume_temp(channel_numbers_index(2:end)) - [0;nume_temp(channel_numbers_index(2:end-1))] ;
        nume_temp = h_zee_all.*repelem(nume_temp,C,1);

        denume_temp = cumsum(1./(f_zee_all-h_zee_all));
        denume_temp = denume_temp(channel_numbers_index(2:end)) - [0;denume_temp(channel_numbers_index(2:end-1))] ;
        denume_temp =1+ h_zee_all.*repelem(denume_temp,C,1);

        g_zee_all = nume_temp./denume_temp;

        d_hat = (f_zee_all-g_zee_all)./(f_zee_all-h_zee_all);

        temp_delta = reshape(d_hat ,C,C)';
        mat_mult(vec_mat_mult) = 1;
        weights_subsystems = mat_mult * temp_delta;

    else
        % A single channel: the plain HMM backward recursion.
        mat_mult(vec_mat_mult) = 1;
        weights_subsystems = mat_mult;
    end


    beta(: , t) = b_c_ot_nc( : , t).*( max(0.0000001, sum( beta_C.*weights_subsystems  , 2) ) ) ; % floor (max also ignores NaN)

    if(flag_nan)
        beta(isnan(beta(: , t)) , t)=  b_c_ot_nc( isnan(beta(: , t)) , t);
    end


    % Posteriors, normalized to sum to 1 within every channel (beta likewise).
    alpha_T( : , t) = beta(: , t).*alpha(: , t);

    temp_sum = cumsum(alpha_T( : , t));
    normalizer = temp_sum(state_numbers_index(2:end))-[0;temp_sum(state_numbers_index(2:end-1))];
    normalizer_vec = mat_mult_one*normalizer(:);

    beta( : , t) = beta( : , t)./normalizer_vec;
    alpha_T( : , t) = alpha_T( : , t)./normalizer_vec;

end

% Log-likelihood: sum of the log scaling coefficients of all channels.
P_O_model = sum( log(P_ot_c_cond_past(:)) );

if(isnan(P_O_model))
    error('failed to compute log likelyhood')
end


end
