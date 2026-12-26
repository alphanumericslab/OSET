function [pi_0_ehmm , coupling_tetha_ehmm ,  transition_ehmm  ,ehmm_gmm_para, index_matrix ] = chmm_cartesian_product( pi_0_chmm ,  transition_chmm  ,chmm_gmm_para  )
% chmm_cartesian_product - Equivalent hidden Markov model of a coupled HMM (Cartesian product of the channel states).
%
%   A coupled HMM (CHMM) of C channels with M_c hidden states each is
%   rewritten as a single HMM whose states are the prod(M_c) combinations
%   (Cartesian product) of the channel states. The channels are assumed
%   conditionally independent given the previous joint state, so:
%   - the initial probability of a joint state is the product of the
%     channel initial probabilities (Kronecker product of the vectors);
%   - each row of the joint transition matrix is the Kronecker product of
%     the channel rows P(state of channel c at t | joint state at t-1);
%   - the emission of a joint state is a GMM over the stacked channel
%     observations, with one component per combination of channel
%     components: means stacked, covariances block diagonal, weights
%     multiplied.
%   The equivalent HMM can then be decoded with standard HMM tools (e.g.,
%   viterbi_chmm with one channel). Its state space grows exponentially with
%   C, so the conversion is practical only for a few channels.
%
% Syntax:
%   [pi_0_ehmm, coupling_tetha_ehmm, transition_ehmm, ehmm_gmm_para, index_matrix] = ...
%       chmm_cartesian_product(pi_0_chmm, transition_chmm, chmm_gmm_para)
%
% Inputs:
%   pi_0_chmm - C x 1 cell; pi_0_chmm{c} is the M_c x 1 vector of initial
%       state probabilities of channel c.
%   transition_chmm - C x 1 cell; transition_chmm{c} is the prod(M) x M_c
%       matrix of P(state of channel c at t | joint state at t-1), with the
%       joint states ordered as the columns of index_matrix.
%   chmm_gmm_para - C x 1 cell of structs with field gmm_para, a 1 x M_c
%       struct array (one entry per state) with fields
%       P - K_c x 1 component weights,
%       mu(k).x - D_c x 1 mean of component k,
%       sigma(k).x - D_c x 1 variances (diagonal covariance) or D_c x D_c
%           covariance matrix; the format of the first entry selects the
%           format of the output.
%
% Outputs:
%   pi_0_ehmm - 1 x 1 cell; prod(M) x 1 initial probabilities of the joint
%       states.
%   coupling_tetha_ehmm - 1 (single-channel coupling of the equivalent HMM).
%   transition_ehmm - 1 x 1 cell; prod(M) x prod(M) transition matrix of the
%       joint states (rows: previous state).
%   ehmm_gmm_para - 1 x 1 cell; ehmm_gmm_para{1}.gmm_para is a
%       1 x prod(M) struct array with prod(K) components per joint state
%       (P: weights, mu(k).x: sum(D) x 1 means, sigma(k).x: sum(D) x 1
%       variances or sum(D) x sum(D) block-diagonal covariances).
%   index_matrix - C x prod(M) matrix of the channel states (1-based) of
%       every joint state; the last channel varies fastest.
%
% Source:
%   From the chmm-lsim-matlab-toolbox of Sajjad Karimi (a MATLAB toolbox for
%      HMMs, CHMMs and LSIMs in multichannel data processing, modeling and
%      classification;
%      https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox), file
%      chmm/chmm_cartesian_product.m; included in OSET with the author's
%      permission (confirmed 2026-12-22), with an OSET help header and a
%      Python port. The rest of the toolbox is kept in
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

% The equivalent HMM has a single channel, hence a unit coupling weight.
coupling_tetha_ehmm = 1;


C = size(pi_0_chmm , 1);

% Initial joint-state probabilities: product of the channel probabilities.
temp =1;
for c=1:C
    temp = kron(temp , pi_0_chmm{c,1});
end

pi_0_ehmm{1,1} = temp;

% Covariance format (column of variances or full matrix), read from the first state.
if size(chmm_gmm_para{1,1}.gmm_para(1).sigma(1).x,2)==1
    sigma_diag = 1;
else
    sigma_diag = 0;
end

% Observation dimension, number of states and number of GMM components per channel.
dim_observation = zeros(C , 1);
state_numbers = zeros(C , 1);
num_gmm_component =  zeros(C , 1);



for zee = 1:C

    dim_observation(zee,1)  = length( chmm_gmm_para{zee,1}.gmm_para(1).mu(1).x );
    state_numbers(zee,1)  = size( pi_0_chmm{zee,1} ,1);
    num_gmm_component(zee,1)  = length(chmm_gmm_para{zee,1}.gmm_para(1).P);

end


% Joint transition matrix: given the previous joint state (row), the channels
% move independently, so the row is the Kronecker product of the channel rows.
A_cartesian = zeros( prod(state_numbers) , prod(state_numbers) );

for row_num = 1:size(A_cartesian,1)

    temp =1;
    for c=1:C
        temp = kron(temp , transition_chmm{c,1}(row_num,:));
    end

    A_cartesian(row_num , :) = temp;

end

transition_ehmm{1,1} = A_cartesian;


% Channel indices of every joint state and of every joint GMM component, in
% Kronecker order (the last channel varies fastest).
index_matrix = zeros(C , prod(state_numbers));
index_matrix_gmm = zeros(C , prod(num_gmm_component));

for c = 1:C

    tempIndex = state_numbers;
    tempIndex(1:c)=[];
    tempRaw = kron(1:state_numbers(c)  , ones(1,prod(tempIndex)));
    tempIndex = state_numbers;
    tempIndex(c:end)=[];
    index_matrix(c,:)=repmat(tempRaw , 1 , prod(tempIndex) );

    tempIndex = num_gmm_component;
    tempIndex(1:c)=[];
    tempRaw = kron(1:num_gmm_component(c)  , ones(1,prod(tempIndex)));
    tempIndex = num_gmm_component;
    tempIndex(c:end)=[];
    index_matrix_gmm(c,:)=repmat(tempRaw , 1 , prod(tempIndex) );

end



% Row offsets of each channel in the stacked observation vector.
dimension_numbers_index =  ( [0;cumsum(dim_observation(:))] );


channel_num_states = prod(state_numbers);
num_gmm_component_hmm = prod(num_gmm_component);
P_all_hmm = ones( 1 , max(channel_num_states) , max(num_gmm_component_hmm)  );
mu_all_hmm = zeros(  sum(dim_observation)  , max(channel_num_states) , max(num_gmm_component_hmm)   );

if sigma_diag
    sigma_all_hmm =  zeros(  sum(dim_observation)  , max(channel_num_states) , max(num_gmm_component_hmm) );
else
    sigma_all_hmm =  zeros(  sum(dim_observation)  , sum(dim_observation) , max(channel_num_states) , max(num_gmm_component_hmm) );
end



% Joint emissions: for every joint state i and joint component k, stack the
% channel means, place the channel covariances on the diagonal blocks and
% multiply the channel component weights.
for i = 1:channel_num_states
    this_set =index_matrix(:,i);
    for k=1:num_gmm_component_hmm
        this_gmm = index_matrix_gmm(:,k);
        for c=1:C
            mu_all_hmm(dimension_numbers_index(c)+1:dimension_numbers_index(c+1),i,k) = chmm_gmm_para{c, 1}.gmm_para(this_set(c)).mu(this_gmm(c)).x;
             if sigma_diag
                sigma_all_hmm( dimension_numbers_index(c)+1:dimension_numbers_index(c+1) ,  i , k) = chmm_gmm_para{c, 1}.gmm_para(this_set(c)).sigma(this_gmm(c)).x;
            else
               sigma_all_hmm( dimension_numbers_index(c)+1:dimension_numbers_index(c+1), dimension_numbers_index(c)+1:dimension_numbers_index(c+1), i , k) = chmm_gmm_para{c, 1}.gmm_para(this_set(c)).sigma(this_gmm(c)).x;
             end
             P_all_hmm(1,i,k) = P_all_hmm(1,i,k)* chmm_gmm_para{c, 1}.gmm_para(this_set(c)).P(this_gmm(c));
        end
    end
end




% Repack the joint GMM parameters into the per-state struct array format.
gmm_para=[];

for i=1:channel_num_states

    for k=1:num_gmm_component_hmm

        gmm_para(i).P(k,1)=P_all_hmm(1,i,k);
        if sigma_diag
            gmm_para(i).sigma(k).x = sigma_all_hmm( : ,  i , k)  ;
        else
            gmm_para(i).sigma(k).x = sigma_all_hmm( :,:, i , k)  ;
        end
        gmm_para(i).mu(k).x =  mu_all_hmm( : ,  i , k);
    end

end


ehmm_gmm_para{1,1}.gmm_para = gmm_para;





end
