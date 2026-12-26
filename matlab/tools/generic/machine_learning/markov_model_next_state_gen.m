function next_state = markov_model_next_state_gen(STM, current_state)
% markov_model_next_state_gen - Generate next state from current state using a state-transition matrix for first-order Markov model.
%
%   Draws the next state of a first-order Markov chain by inverse transform
%   sampling: a uniform random number a in (0, 1) is compared with the
%   cumulative sum of the row STM(current_state, :), and the next state is
%   the first state k whose cumulative probability exceeds a, so state k is
%   drawn with probability STM(current_state, k). Repeated calls generate
%   state sequences with the transition probabilities of the STM, e.g., the
%   beat-to-beat sequence of normal and abnormal beats (or of alternating
%   T-wave morphologies) in synthetic ECG rhythms.
%
% Syntax:
%   next_state = markov_model_next_state_gen(STM, current_state)
%
% Inputs:
%   STM: N x N state transition matrix; STM(i,j) is the probability of
%       transitioning from state i to state j in the next step (e.g., beat).
%       Non-negative entries; each row must sum to 1; STM need not be
%       symmetric. Only the row of the current state is checked and used.
%   current_state: The current state (integer in 1..N).
%
% Outputs:
%   next_state: The next state (integer in 1..N).
%
% Notes:
%   - Uses MATLAB's global random stream (rand); set it with rng for
%     reproducible sequences.
%   - A row that sums to 1 only up to rounding (within 1e-12) can leave a
%     tiny gap at the top of (0, 1); a draw in that gap returns the last
%     state.
%   - Errors (markov_model_next_state_gen:state, :stm): current_state is
%     not an integer in 1..N, or its row of the STM has a negative or
%     non-finite entry or does not sum to 1 within 1e-12 ('STM rows must
%     sum to 1'). The checks precede the random draw, so a refused call
%     leaves the random stream unchanged.
%
% Example:
%   % Two-state chain that always alternates (perfect ABAB pattern)
%   STM = [0 1; 1 0];
%   state = 1;
%   for n = 1 : 10
%       disp(state);
%       state = markov_model_next_state_gen(STM, state);
%   end
%
% References:
%   - Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector
%     model for generating abnormal electrocardiographic rhythms. Physiological
%     Measurement, 31(5), 595-609, doi:10.1088/0967-3334/31/5/001.
%
% Revision History:
%   2023: First release
%   2026: The last state is returned when the random draw falls in the
%       rounding gap of a row that sums to 1 only up to rounding (the output
%       was unassigned); error for rows that do not sum to 1; loop over the
%       columns of STM; usage example fixed
%   2026 (v5.1.0): The current state and its row of the STM are checked
%       before the draw: a state that is not an integer in 1..N and a row
%       with a negative or non-finite entry or a sum other than 1 (within
%       1e-12) raise an error (a row summing to less than 1 raised it only
%       when the draw fell beyond its sum, and a larger sum was accepted);
%       same in Python, where a negative state silently selected a row from
%       the end
%
% Authors:
%   Reza Sameni, 2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% The state must be a valid row index
if ~(isnumeric(current_state) && isscalar(current_state) && isfinite(current_state) ...
        && current_state == floor(current_state) && current_state >= 1 && current_state <= size(STM, 1))
    error('markov_model_next_state_gen:state', 'current_state must be an integer in 1..%d', size(STM, 1));
end
% Its row must be a probability distribution (1e-12: rounding of a normalized row)
row = double(STM(current_state, :));
if ~all(isfinite(row)) || any(row < 0)
    error('markov_model_next_state_gen:stm', 'STM entries must be finite and non-negative');
end
if abs(sum(row) - 1) > 1e-12
    error('markov_model_next_state_gen:stm', 'STM rows must sum to 1');
end

% Calculate the cumulative sum of the state transition matrix
CSTM = cumsum(STM, 2);

% Uniform draw for inverse transform sampling
a = rand;

% Determine the next state based on the cumulative probabilities
if a < CSTM(current_state, 1)
    next_state = 1;
else
    next_state = [];
    for k = 2 : size(STM, 2) % Number of states
        if a >= CSTM(current_state, k - 1) && a < CSTM(current_state, k)
            next_state = k;
            break;
        end
    end
    % No interval found: the draw is at or beyond the last cumulative probability.
    if isempty(next_state) % a >= CSTM(current_state, end): the rounding gap of a row that sums to 1
        next_state = size(STM, 2);
    end
end
