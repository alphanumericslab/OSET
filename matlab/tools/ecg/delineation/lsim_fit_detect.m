function viterbi_trans_detection = lsim_fit_detect(obs_seqment_beats, type_det, init_state_1, init_state_2)
% lsim_fit_detect - Detects the on/off transition of every beat segment with a
%   two-channel latent structure influence model (LSIM).
%
%   Each beat segment around a wave boundary is described by two feature
%   channels (a difference feature and a local standard deviation feature).
%   Before the boundary both channels are in one regime and after it in the
%   other, so each channel is modelled by a two-state, left-to-right hidden
%   Markov chain with a one-component Gaussian output per state, and the two
%   chains are coupled through the LSIM influence (coupling) matrix. The
%   model of each beat is initialized from feature samples known to lie
%   before (init_state_1) and after (init_state_2) the boundary, trained by
%   expectation-maximization, converted to its equivalent HMM over
%   the four joint states (1,1), (1,2), (2,1), (2,2) (numbered 1 to 4), and
%   decoded by the Viterbi algorithm. The boundary lies between the last
%   sample of the joint state (1,1) and the first sample of (2,2); both ends
%   are returned so the caller can combine them.
%
% Syntax:
%   viterbi_trans_detection = lsim_fit_detect(obs_seqment_beats, type_det, init_state_1, init_state_2)
%
% Inputs:
%   obs_seqment_beats: 2 x B cell array; column b holds the difference and
%       standard deviation feature segments (row vectors) of beat b.
%   type_det: 'qrson', 'qrsoff', 'on' or 'off'. For 'qrson'/'qrsoff', the
%       low-activity state is constrained to a mean below 1/5 and a variance
%       below 1/2 of the other state.
%   init_state_1, init_state_2: 1 x B cell arrays of the 2 x m feature
%       samples used to initialize the first and second states of every beat.
%
% Outputs:
%   viterbi_trans_detection: B x 2 transition samples (positions in the beat
%       segments; NaN when the decoding fails): for 'on' detections, the first
%       sample of the joint state (2, 2) and the sample after the last one of
%       (1, 1); for 'off' detections, the sample before the first one of (2, 2)
%       and the last sample of (1, 1).
%
% Requirements:
%   Statistics and Machine Learning Toolbox (via em_lsim)
%   Parallel Computing Toolbox, optional (parfor): parallel batches; runs serially without it
%
% Algorithm:
%   for every beat, a two-channel, two-state, left-to-right LSIM is
%      trained by EM (em_lsim, 5 iterations; on failure with the 5 neighboring
%      beats on each side), converted to its equivalent HMM (im_para_eqhmm) and
%      decoded (viterbi_chmm); the two transition estimates are given in
%      Outputs. If the decoding fails, the beat is decoded again with a model
%      trained on that beat alone (10 iterations); otherwise it stays NaN.
%
% Revision History:
%   2024: First release
%   2026: Help header added; both transition estimates are returned (each column held the same one: the second
%       expression of two lines was discarded); the fallback decoding of a beat starts from a
%       complete initial model of that beat (it used an incomplete one and always failed, so
%       such beats stayed NaN)
%
% Authors:
%   Sajjad Karimi, Reza Sameni, 2024
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Two channels, two states per channel, one Gaussian per state; left-to-right
% chains with a diagonal covariance, 5 EM iterations per beat.
C=2;
max_state = 2;


extra.sigma_diag = 1;
extra.plot = 0;
extra.check_convergence = 1;
extra.time_series = 0;
extra.left2right = 1;
max_itration = 5;
batch_size = 1;
batch_size_catch = 5;
num_gmm_component = 1*ones(1,C);
channel_num_states = max_state*ones(1,C);


num_batch = max(1,floor(size(obs_seqment_beats,2)/batch_size));

% Every chain starts in state 1 (before the boundary).
temp_pi0 = [1;zeros(max_state-1,1)];
init_model.pi_0_lsim{1,1} = temp_pi0/sum(temp_pi0);
init_model.pi_0_lsim{2,1} = temp_pi0/sum(temp_pi0);

% One LSIM per beat (batch_size = 1); if EM fails on a beat, the model is
% trained on that beat and its batch_size_catch neighbours on each side.
parfor b = 1:num_batch

    try
        if b~=num_batch
            channels_observations = obs_seqment_beats(:,(b-1)*batch_size+1:b*batch_size);
            init_model_par = init_lsim(init_state_1(:,(b-1)*batch_size+1:b*batch_size), init_state_2(:,(b-1)*batch_size+1:b*batch_size));
        else
            channels_observations = obs_seqment_beats(:,(b-1)*batch_size+1:size(obs_seqment_beats,2));
            init_model_par = init_lsim(init_state_1(:,(b-1)*batch_size+1:size(obs_seqment_beats,2)), init_state_2(:,(b-1)*batch_size+1:size(obs_seqment_beats,2)));
        end

        [~ , coupling_tetha_convex_comb , transition_matrices_convex_comb ,  lsim_gmm_para ] =  em_lsim( channels_observations , channel_num_states , num_gmm_component , max_itration , extra, init_model_par);
    catch

        index_b = b-batch_size_catch:b+batch_size_catch;
        index_b(index_b>num_batch)=[];
        index_b(index_b<1)=[];
        channels_observations = obs_seqment_beats(:,index_b);
        init_model_par = init_lsim(init_state_1(:,index_b), init_state_2(:,index_b));

        [~ , coupling_tetha_convex_comb , transition_matrices_convex_comb ,  lsim_gmm_para ] =  em_lsim( channels_observations , channel_num_states , num_gmm_component , max_itration , extra, init_model_par);
    end

    % For the QRS boundaries, the low-activity state (before the onset, after
    % the end) is forced to a mean below 1/5 and a variance below 1/2 of the
    % QRS state, so that EM cannot swap or merge the two regimes.
    if contains(type_det,'on') && contains(type_det,'qrs')
        lsim_gmm_para{1, 1}.gmm_para(1).mu.x = min(lsim_gmm_para{1, 1}.gmm_para(2).mu.x/5, lsim_gmm_para{1, 1}.gmm_para(1).mu.x);
        lsim_gmm_para{2, 1}.gmm_para(1).mu.x = min(lsim_gmm_para{2, 1}.gmm_para(2).mu.x/5, lsim_gmm_para{2, 1}.gmm_para(1).mu.x);
        lsim_gmm_para{1, 1}.gmm_para(1).sigma.x = min(lsim_gmm_para{1, 1}.gmm_para(2).sigma.x/2, lsim_gmm_para{1, 1}.gmm_para(1).sigma.x);
        lsim_gmm_para{2, 1}.gmm_para(1).sigma.x = min(lsim_gmm_para{2, 1}.gmm_para(2).sigma.x/2, lsim_gmm_para{2, 1}.gmm_para(1).sigma.x);

    elseif  contains(type_det,'off') && contains(type_det,'qrs')
        lsim_gmm_para{1, 1}.gmm_para(2).mu.x = min(lsim_gmm_para{1, 1}.gmm_para(1).mu.x/5, lsim_gmm_para{1, 1}.gmm_para(2).mu.x);
        lsim_gmm_para{2, 1}.gmm_para(2).mu.x = min(lsim_gmm_para{2, 1}.gmm_para(1).mu.x/5, lsim_gmm_para{2, 1}.gmm_para(2).mu.x);
        lsim_gmm_para{1, 1}.gmm_para(2).sigma.x = min(lsim_gmm_para{1, 1}.gmm_para(1).sigma.x/2, lsim_gmm_para{1, 1}.gmm_para(2).sigma.x);
        lsim_gmm_para{2, 1}.gmm_para(2).sigma.x = min(lsim_gmm_para{2, 1}.gmm_para(1).sigma.x/2, lsim_gmm_para{2, 1}.gmm_para(2).sigma.x);
    end

    % Equivalent HMM over the 4 joint states, for Viterbi decoding.
    [pi_0_ehmm{b}, coupling_tetha_ehmm{b},  transition_ehmm{b}, ehmm_gmm_para{b}] = im_para_eqhmm(init_model.pi_0_lsim, lsim_gmm_para, coupling_tetha_convex_comb, transition_matrices_convex_comb);

    %  temp = obs_seqment_beats(:,b);
    % Y_in{1} = cell2mat(temp);
    % [~ , X_star_all{b}]  = viterbi_chmm( pi_0_ehmm{b} , coupling_tetha_ehmm{b} ,  transition_ehmm{b}  , ehmm_gmm_para{b},  Y_in  );

end


% Viterbi decoding of every beat. Joint state 1 is (1,1) and 4 is (2,2); the
% two estimates bracket the boundary from both sides.
viterbi_trans_detection = nan(size(obs_seqment_beats,2),2);

for p = 1:size(obs_seqment_beats,2)

    if batch_size>1
        b = floor(p/batch_size)+1;
    else
        b = p;
    end
    b(b>num_batch) = num_batch;

    temp = obs_seqment_beats(:,p);
    Y_in{1} = cell2mat(temp);

    try
        [~ , X_star]  = viterbi_chmm( pi_0_ehmm{b} , coupling_tetha_ehmm{b} ,  transition_ehmm{b}  , ehmm_gmm_para{b},  Y_in  );

        if contains(type_det,'on')
            viterbi_trans_detection(p,1) = find(X_star==4,1,"first");
            viterbi_trans_detection(p,2) = find(X_star==1,1,"last")+1;
        elseif  contains(type_det,'off')
            viterbi_trans_detection(p,1) =  find(X_star==4,1,"first")-1;
            viterbi_trans_detection(p,2) =  find(X_star==1,1,"last");
        end

    catch
        % Decoding failed: retrain on this beat alone (10 EM iterations) from
        % its own initial model and decode again; otherwise the beat stays NaN.
        try
            channels_observations = temp;
            init_model_p = init_lsim(init_state_1(:,p), init_state_2(:,p)); % complete initial model of this beat
            [~ , coupling_tetha_convex_comb , transition_matrices_convex_comb ,  lsim_gmm_para ] =  em_lsim( channels_observations , channel_num_states , num_gmm_component , 10 , extra, init_model_p);
            [pi_0_ehmm_temp, coupling_tetha_ehmm_temp,  transition_ehmm_temp, ehmm_gmm_para_temp] = im_para_eqhmm(init_model.pi_0_lsim, lsim_gmm_para, coupling_tetha_convex_comb, transition_matrices_convex_comb);

            [~ , X_star]  = viterbi_chmm( pi_0_ehmm_temp, coupling_tetha_ehmm_temp,  transition_ehmm_temp, ehmm_gmm_para_temp,  Y_in  );

            if contains(type_det,'on')
                viterbi_trans_detection(p,1) = find(X_star==4,1,"first");
                viterbi_trans_detection(p,2) = find(X_star==1,1,"last")+1;
            elseif  contains(type_det,'off')
                viterbi_trans_detection(p,1) =  find(X_star==4,1,"first")-1;
                viterbi_trans_detection(p,2) = find(X_star==1,1,"last");
            end

        catch
            viterbi_trans_detection(p,:) =   viterbi_trans_detection(p,:) ;
        end

    end


end

end

function init_model = init_lsim(init_state_1, init_state_2)
% init_lsim - Initial two-channel, two-state LSIM of a set of beats. Each
% state's Gaussian is set to the sample mean and variance of the feature
% samples given for that state (init_state_1 for state 1, init_state_2 for
% state 2, pooled over the beats); the left-to-right transition matrices stay
% in state 1 with probability N/(N+1), N being the mean number of state-1
% samples per beat rounded up; the chains start in state 1 and the coupling
% weights are uniform.

max_state = 2;

T = size(init_state_1,2);
init_state_1 = cell2mat(init_state_1);
init_state_2 = cell2mat(init_state_2);

N_avg = ceil(size(init_state_1,2)/T);


trans_temp = [N_avg,1;0,1];
trans_temp = trans_temp./sum(trans_temp,2);

% trans_temp1 = [1,0;0,1];
% trans_temp1 = trans_temp1./sum(trans_temp1,2);

init_model.transition_matrices_IM_cell{1,1} = trans_temp;
init_model.transition_matrices_IM_cell{2,1} = trans_temp;
init_model.transition_matrices_IM_cell{1,2} = trans_temp;
init_model.transition_matrices_IM_cell{2,2} = trans_temp;


temp_pi0 = [1;zeros(max_state-1,1)];
init_model.pi_0_lsim{1,1} = temp_pi0/sum(temp_pi0);
init_model.pi_0_lsim{2,1} = temp_pi0/sum(temp_pi0);

init_model.coupling_tetha_IM = [0.5,0.5;0.5,0.5];

gmm_para_ch1(1).P = 1;
gmm_para_ch1(1).sigma(1).x = var(init_state_1(1,:));
gmm_para_ch1(1).mu(1).x = mean(init_state_1(1,:));

gmm_para_ch2(1).P = 1;
gmm_para_ch2(1).sigma(1).x = var(init_state_1(2,:));
gmm_para_ch2(1).mu(1).x = mean(init_state_1(2,:));

gmm_para_ch1(2).P = 1;
gmm_para_ch1(2).sigma(1).x = var(init_state_2(1,:));
gmm_para_ch1(2).mu(1).x = mean(init_state_2(1,:));

gmm_para_ch2(2).P = 1;
gmm_para_ch2(2).sigma(1).x = var(init_state_2(2,:));
gmm_para_ch2(2).mu(1).x = mean(init_state_2(2,:));

gmm_para_lsim_cell{1,1}.gmm_para = gmm_para_ch1;
gmm_para_lsim_cell{2,1}.gmm_para = gmm_para_ch2;
init_model.gmm_para_lsim = gmm_para_lsim_cell;

end

