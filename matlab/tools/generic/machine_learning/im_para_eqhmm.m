function [pi_0_ehmm , coupling_tetha_ehmm ,  transition_ehmm  ,ehmm_gmm_para, index_matrix, pi_0_chmm ,  transition_chmm  , chmm_gmm_para] = im_para_eqhmm(pi_0_lsim, lsim_gmm_para, coupling_tetha_convex_comb, transition_matrices_convex_comb)
% im_para_eqhmm - Equivalent hidden Markov model of a latent structure influence model (LSIM to CHMM to HMM).
%
%   An LSIM (e.g., trained with em_lsim) defines the transition of every
%   channel z as a convex combination of pairwise transitions,
%     P(v^z_t = i | v_{t-1}) = sum_c theta(c, z) * A^{c,z}(v^c_{t-1}, i).
%   Evaluating this sum for every joint state v_{t-1} (every combination of
%   the channel states) gives the equivalent coupled HMM (CHMM), whose
%   channel transition matrices are prod(M) x M_z. chmm_cartesian_product
%   then turns the CHMM into the single HMM whose states are the Cartesian
%   product of the channel states, on which exact inference (e.g., Viterbi
%   decoding with viterbi_chmm) is possible. The initial probabilities and
%   GMM emissions of the LSIM are those of the CHMM. The size of the
%   equivalent HMM grows as prod(M), so this is practical only for a few
%   channels with few states (e.g., the two-channel, two-state models of the
%   LSIM ECG delineators).
%
% Syntax:
%   [pi_0_ehmm, coupling_tetha_ehmm, transition_ehmm, ehmm_gmm_para, index_matrix, pi_0_chmm, transition_chmm, chmm_gmm_para] = ...
%       im_para_eqhmm(pi_0_lsim, lsim_gmm_para, coupling_tetha_convex_comb, transition_matrices_convex_comb)
%
% Inputs:
%   pi_0_lsim - C x 1 cell of the M_c x 1 initial state probabilities.
%   lsim_gmm_para - C x 1 cell of the GMM parameters of every state (format
%       of em_lsim).
%   coupling_tetha_convex_comb - C x C coupling coefficients theta(c, z)
%       (columns sum to 1).
%   transition_matrices_convex_comb - C x C cell; cell (c, z) is the
%       M_c x M_z transition matrix A^{c,z}.
%
% Outputs:
%   pi_0_ehmm, coupling_tetha_ehmm, transition_ehmm, ehmm_gmm_para -
%       equivalent HMM (see chmm_cartesian_product), directly usable by
%       viterbi_chmm.
%   index_matrix - C x prod(M) matrix of the channel states (1-based) of
%       every joint state; the last channel varies fastest.
%   pi_0_chmm, transition_chmm, chmm_gmm_para - equivalent CHMM;
%       transition_chmm{z} is the prod(M) x M_z matrix of
%       P(v^z_t | joint state at t-1).
%
% Source:
%   From the chmm-lsim-matlab-toolbox of Sajjad Karimi (a MATLAB toolbox for
%      HMMs, CHMMs and LSIMs in multichannel data processing, modeling and
%      classification;
%      https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox), file
%      common function/im_para_eqhmm.m; included in OSET with the author's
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
%
% Authors:
%   Sajjad Karimi
%   Reza Sameni, 2026: OSET integration and documentation
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

C = length(pi_0_lsim);
channel_num_states = zeros(1,C);

for c = 1:C
    channel_num_states(c)= length(pi_0_lsim{c});
end

% Channel states of every joint state, in Kronecker order (the last channel
% varies fastest).
index_matrix = zeros(C , prod(channel_num_states));

for i = 1:C

    tempIndex = channel_num_states;
    tempIndex(1:i)=[];

    tempRaw = kron(1:channel_num_states(i)  , ones(1,prod(tempIndex)));

    tempIndex = channel_num_states;
    tempIndex(i:end)=[];
    index_matrix(i,:)=repmat(tempRaw , 1 , prod(tempIndex) );

end

% Mixed-radix weights: row number of a joint state from its channel states.
weight_state_column = cumprod( channel_num_states(C:-1:2) );
weight_state_column=[1;weight_state_column(:)];
weight_state_column = weight_state_column(C:-1:1);

% Equivalent CHMM transitions of channel zee: for every previous joint state
% j and next state i of channel zee, the theta-weighted sum of the pairwise
% transition probabilities from the channel states of j.
temp_var = zeros(C,1);
for zee = 1:C
    for i = 1:channel_num_states(zee)

        for j=1:size(index_matrix , 2)
            colomn_number_matrix_j = weight_state_column' *  ( index_matrix(:,j)-1) + 1;
            for c = 1:C
                temp_var(c,1) = transition_matrices_convex_comb{c,zee}(index_matrix(c,j),i);
            end
            transition_chmm{zee,1}( colomn_number_matrix_j , i  )= coupling_tetha_convex_comb(:,zee)' * temp_var(:);
        end

    end
end

pi_0_chmm = pi_0_lsim;
chmm_gmm_para = lsim_gmm_para;
% Equivalent HMM on the Cartesian product of the channel states (exact inference).
[ pi_0_ehmm , coupling_tetha_ehmm ,  transition_ehmm  ,ehmm_gmm_para  ] = chmm_cartesian_product( pi_0_chmm ,  transition_chmm  , chmm_gmm_para  );
