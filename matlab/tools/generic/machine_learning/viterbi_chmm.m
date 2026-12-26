function [P_star_model , X_star]...
    = viterbi_chmm(  pi_0_chmm , coupling_tetha_convex_comb , transition_matrices_convex_comb ,  chmm_gmm_para  ,  Y_in  )
% viterbi_chmm - Most likely hidden state sequence of a coupled hidden Markov model (Viterbi decoding).
%
%   Viterbi decoding of a multichannel model in the influence (LSIM) form,
%   where the transition of channel z is the convex combination
%     P(v^z_t = i | v_{t-1}) = sum_c theta(c, z) * A^{c,z}(v^c_{t-1}, i).
%   A forward pass first computes, for every channel, the predicted state
%   probabilities and the emission likelihoods scaled by the per-channel
%   predictive likelihoods. Each channel z then runs its own Viterbi
%   recursion
%     log_Phi^z_t(i) = log b^z_t(i) + max_j [log(theta(z,z) A^{z,z}(j, i)
%                      + sum_{c ~= z} theta(c,z) * (forward prediction from c)(i))
%                      + log_Phi^z_{t-1}(j)],
%   in which the other channels enter through their forward predictions,
%   followed by back-tracking. With
%   a single channel (C = 1, theta = 1), e.g., the equivalent HMM returned
%   by im_para_eqhmm, this is the exact Viterbi algorithm of an HMM with GMM
%   emissions; the joint channel states are then read with the index_matrix
%   of im_para_eqhmm.
%
% Syntax:
%   [P_star_model, X_star] = viterbi_chmm(pi_0_chmm, coupling_tetha_convex_comb, transition_matrices_convex_comb, chmm_gmm_para, Y_in)
%
% Inputs:
%   pi_0_chmm - C x 1 cell of the M_c x 1 initial state probabilities.
%   coupling_tetha_convex_comb - C x C coupling coefficients theta(c, z)
%       (columns sum to 1; 1 for an HMM).
%   transition_matrices_convex_comb - C x C cell; cell (c, z) is the
%       M_c x M_z transition matrix A^{c,z} (rows sum to 1).
%   chmm_gmm_para - C x 1 cell of the GMM parameters of every state (format
%       of em_lsim); a column of variances selects diagonal covariances
%       (gmm_pdf_fast), a matrix full ones (gmm_pdf).
%   Y_in - C x 1 cell array of the D_c x T observations of every channel
%       (NaN = missing value, marginalized out).
%
% Outputs:
%   P_star_model - log-probability of the best path given the observations
%       (the emissions are scaled by the predictive likelihoods), summed
%       over the channels; exact for a single channel (HMM), an
%       approximation for coupled channels.
%   X_star - C x T best state sequence (1-based states).
%
% Requirements:
%   Statistics and Machine Learning Toolbox, optional (via gmm_pdf): only for full covariances,
%     sigma_diag false
%
% Source:
%   From the chmm-lsim-matlab-toolbox of Sajjad Karimi (a MATLAB toolbox for
%      HMMs, CHMMs and LSIMs in multichannel data processing, modeling and
%      classification;
%      https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox), file
%      chmm/viterbi_chmm.m; included in OSET with the author's permission
%      (confirmed 2026-12-22), with an OSET help header and a Python port.
%      The rest of the toolbox is kept in
%      third_party/chmm-lsim-matlab-toolbox/. Details under Revision
%      History.
%
% References:
%   Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected
%   applications in speech recognition. Proceedings of the IEEE, 77(2),
%   257-286, doi:10.1109/5.18626.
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
%
% Authors:
%   Sajjad Karimi
%   Reza Sameni, 2026: OSET integration and documentation
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Dimensions, then the model in stacked form: the states of all channels in
% one vector of sum(M) rows, the GMM parameters as arrays (dimension x state
% x component) for the vectorized GMM densities.
C = size(Y_in , 1);

dim_observation = zeros(C , 1);
state_numbers = zeros(C , 1);
num_gmm_component =  zeros(C , 1);

for zee = 1:C

    dim_observation(zee,1)  = size( Y_in{zee,1} ,1);
    state_numbers(zee,1)  = size( pi_0_chmm{zee,1} ,1);
    num_gmm_component(zee,1)  = length(chmm_gmm_para{zee,1}.gmm_para(1).P);

end

state_numbers_index =  ( [0;cumsum(state_numbers(:))] );
dimension_numbers_index =  ( [0;cumsum(dim_observation(:))] );

P_all = zeros( C , max(state_numbers) , max(num_gmm_component)  );
mu_all = zeros(  sum(dim_observation)  , max(state_numbers) , max(num_gmm_component)   );

% Covariance format (column of variances or full matrix), read from the first state.
if size(chmm_gmm_para{1,1}.gmm_para(1).sigma(1).x,2)==1
    sigma_all =  ones(  sum(dim_observation)  , max(state_numbers) , max(num_gmm_component) );
    sigma_diag = 1;
else
    sigma_all =  ones(  sum(dim_observation)  , max(dim_observation) , max(state_numbers) , max(num_gmm_component) );
    sigma_diag = 0;
end

transitions_matrices = ones( sum(state_numbers) , sum(state_numbers)  );
pi_0 = zeros( sum(state_numbers) , 1  );

for zee = 1:C

    gmm_para = chmm_gmm_para{zee,1}.gmm_para ;

    for i=1:state_numbers(zee)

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

    % initial probabilities
    pi_0(state_numbers_index(zee)+1:state_numbers_index(zee+1) , 1) = pi_0_chmm{zee,1};

    for c=1:C
        % Transition probabilities  M(c) x M(zee)
        transitions_matrices( state_numbers_index(c)+1:state_numbers_index(c+1) , state_numbers_index(zee)+1:state_numbers_index(zee+1) ) = transition_matrices_convex_comb{c,zee}  ;
    end

end

% Stacked sum(D) x T observations of all channels.
Y_input = zeros(sum(dim_observation) , size(Y_in{1,1},2));
for zee=1:C
    Y_input(dimension_numbers_index(zee)+1:dimension_numbers_index(zee+1),:)= Y_in{zee,1};
end

T =  ( size( Y_input , 2) );


X_star = zeros(C , T);

P_ot_c_cond_past = zeros( C , T  );

Alpha = zeros( state_numbers_index(end) , T  );
log_Phi  = zeros( state_numbers_index(end) , T  );
Si  = zeros( state_numbers_index(end) , T );

b_c_ot_nc  = zeros( state_numbers_index(end) , T );
a_alpha_b = zeros(state_numbers_index(end) , C , T-1 );


% Emission densities of every state.
if sigma_diag
    P_Observ_cond_to_State  = gmm_pdf_fast( P_all , mu_all  , sigma_all, Y_input,  state_numbers,  dimension_numbers_index, num_gmm_component );
else
    P_Observ_cond_to_State  = gmm_pdf( P_all , mu_all  , sigma_all, Y_input,  state_numbers,  dimension_numbers_index, num_gmm_component );
end

% Index helpers: mat_mult is a sum(M) x C block-diagonal matrix filled through
% vec_Mat_mult; Phi_repmat holds one column of max(M) states per channel
% (indexPhi: valid entries; NaN padding). cuopling_repmat_zero carries the
% couplings from the other channels; digonal_Transmat_Transpose the
% within-channel term theta(z, z) * A^{z,z}' (row: next state).
mat_mult = zeros( state_numbers_index(end) , C  );
cuopling_repmat = zeros( state_numbers_index(end) , C  );
cuopling_repmat_zero = zeros( state_numbers_index(end) , C  );

mat_mult_one = mat_mult;
vec_Mat_mult = [];
digonal_Transmat_Transpose = zeros( state_numbers_index(end) , max(state_numbers)  );
Phi_repmat = -inf*zeros( max(state_numbers) ,  C );
indexPhi =[];

for zee =  1:C

    zee_index = state_numbers_index(zee)+1:state_numbers_index(zee+1) ;

    vec_Mat_mult = cat(1,vec_Mat_mult, ((zee-1)*state_numbers_index(end) + ( state_numbers_index(zee)+1:state_numbers_index(zee+1) ) )' );
    indexPhi = cat(1, indexPhi , ( (zee-1)*max(state_numbers)+1:(zee-1)*max(state_numbers)+state_numbers(zee) )' );
    Zee_Coupling = coupling_tetha_convex_comb(:,zee)';
    cuopling_repmat( zee_index ,: ) = repmat( Zee_Coupling ,state_numbers(zee),1);
    Zee_Coupling(zee)=0;
    cuopling_repmat_zero( zee_index ,: )=repmat(Zee_Coupling ,state_numbers(zee),1);
    digonal_Transmat_Transpose( zee_index ,  1:state_numbers(zee) ) = coupling_tetha_convex_comb( zee , zee)* transitions_matrices(zee_index , zee_index)';

end


mat_mult_one(vec_Mat_mult)=1;

% Forward pass: predicted state probabilities and emission likelihoods
% scaled by the per-channel predictive likelihoods (as in em_lsim).
Alpha( :  , 1) = pi_0(:);
P_ot_c_cond_past(: , 1) = mat_mult_one'*(Alpha(: , 1).* P_Observ_cond_to_State(:,1));
b_c_ot_nc( : , 1) = P_Observ_cond_to_State(:,1) ./ (mat_mult_one*P_ot_c_cond_past(: , 1));

for t = (2:T)

    mat_mult(vec_Mat_mult)=(Alpha(: , t-1).*b_c_ot_nc(:,t-1));

    a_alpha_b( : , : ,t-1)= transitions_matrices'*mat_mult ; % prediction of every channel from every source channel
    Alpha(: , t) = sum( a_alpha_b(  : , : ,t-1).*cuopling_repmat , 2);

    P_ot_c_cond_past(: , t) = mat_mult_one'*(Alpha(: , t).* P_Observ_cond_to_State(:,t));
    b_c_ot_nc( : , t) = P_Observ_cond_to_State(:,t) ./ (mat_mult_one*P_ot_c_cond_past(: , t));


end


% Viterbi recursion in the log domain, per channel.
log_Phi(: , 1) = log( b_c_ot_nc(: , 1).*pi_0(:) );
Si(: , 1) =  0;

for t = 2:T

    % Previous log_Phi of the states of the same channel, one row per state.
    Phi_repmat(indexPhi) = log_Phi( : , t-1);

    Phi_repmat_out = repmat(Phi_repmat , 1 , 1 , max(state_numbers));
    Phi_repmat_out = permute(Phi_repmat_out , [1,3,2]);
    Phi_repmat_out = reshape(Phi_repmat_out , max(state_numbers) , 1 , C * max(state_numbers) );
    Phi_repmat_out = squeeze(Phi_repmat_out);

    Phi_repmat_out = Phi_repmat_out(: , indexPhi )';

    % Best predecessor of every state: within-channel transition plus the
    % forward contribution of the other channels ("relation 22" in the
    % original code); NaN padding is ignored by max.
    [max_res , arg_max] = max( log( digonal_Transmat_Transpose + repmat( sum(a_alpha_b(: ,  : ,t-1).*cuopling_repmat_zero , 2) , 1 ,max(state_numbers) ) ) +  Phi_repmat_out  ,[],2) ;

    log_Phi(: , t) = log( b_c_ot_nc(: , t) ) + max_res;
    Si(: , t) = arg_max;

end


% Best final state of every channel.
P_star_model = zeros(C , 1);
Phi_repmat(indexPhi) = log_Phi( : , T);

[P_star_model(:,1) , X_star(:,T)] = max(  Phi_repmat  );


% Back-tracking through the stored best predecessors.
for t = T-1:-1:1

    Phi_repmat(indexPhi) = Si( : , t+1);
    for zee=1:C
        X_star(zee,t) = Phi_repmat( X_star(zee,t+1) , zee )';
    end
end


P_star_model = sum(P_star_model);


end
