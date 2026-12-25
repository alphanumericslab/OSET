function stm = amp_seq_to_stm(amplitude_sequence)
% amp_seq_to_stm - State transition matrix of the high/low fluctuations of an amplitude sequence.
%
%   The amplitude sequence (e.g., beat-to-beat QRS or T-wave amplitudes) is
%   first turned into a binary fluctuation sequence: sample n is 'high' (1)
%   when a(n+1) >= a(n) and 'low' (0) otherwise (ties count as high). The
%   function then counts the transitions between consecutive fluctuation
%   states, i.e., a first-order two-state Markov chain fitted to the signs
%   of the first difference. Alternating (ABAB) patterns such as T-wave
%   alternans give large off-diagonal counts; slow, respiration-like
%   modulations give large diagonal counts; an uncorrelated sequence gives
%   the reference pattern of Example 1. The STM can therefore be used to
%   detect periodic QRS amplitude fluctuations or T-wave alternans (TWA).
%
% Syntax:
%   stm = amp_seq_to_stm(amplitude_sequence)
%
% Inputs:
%   amplitude_sequence - Numeric vector (row or column) of at least 3
%       elements, e.g., beat-wise R-peak or T-wave amplitudes of an ECG.
%
% Outputs:
%   stm - 2x2 matrix of transition counts (not probabilities); the N - 2
%       transitions of an N-sample input are distributed as
%       stm(1,1): low-to-low
%       stm(1,2): low-to-high
%       stm(2,1): high-to-low
%       stm(2,2): high-to-high
%
% Notes:
%   - The counts are converted to transition probabilities by normalizing
%     the rows: STM = diag(1./sum(stm, 2))*stm (a row of zeros, i.e., a
%     state never visited, gives NaN).
%   - The input is validated: an error is raised for a non-numeric or
%     non-vector input, or for fewer than 3 elements.
%
% Example:
%   The row-normalized STM of typical sequences:
%
%   Example 1: White noise; for i.i.d. samples three consecutive values are
%   monotone with probability 1/3, so the normalized STM tends to
%   [1/3, 2/3; 2/3, 1/3] for long sequences:
%     stm = amp_seq_to_stm(randn(1, 10000));
%
%   Example 2: Wiener process; the increments are independent and
%   symmetric, so the normalized STM tends to [0.5, 0.5; 0.5, 0.5]:
%     stm = amp_seq_to_stm(cumsum(randn(1, 10000)));
%
%   Example 3: High-frequency periodic process; the amplitude alternates
%   from high to low at every sample, like a perfect ABAB TWA pattern; the
%   normalized STM is [0, 1; 1, 0]:
%     stm = amp_seq_to_stm(mod(1:10000, 2));
%
%   Example 4: Low-frequency periodic process (similar to a respiratory
%   modulation of the beat amplitudes); the normalized STM is
%   [1 - epsilon, epsilon; epsilon, 1 - epsilon]:
%     fs = 250;   % sampling frequency (Hz)
%     T = 100.0;  % signal length (s)
%     f = 0.2;    % slow-wave frequency (Hz)
%     stm = amp_seq_to_stm(sin(2*pi*f/fs*(1:round(T*fs))));
%   For a pure sinusoid each period contributes one low-to-high and one
%   high-to-low transition, so the off-diagonal counts equal the number of
%   slow-wave oscillations in the signal (here about 20).
%
% References:
%   Use case for T-wave alternans:
%   Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector
%   model for generating abnormal electrocardiographic rhythms. Physiological
%   Measurement, 31(5), 595-609, doi:10.1088/0967-3334/31/5/001.
%   T-wave alternans detection from the up/down STM of the T-wave amplitudes:
%   Koscova, Z., Shah, A., Bahrami Rad, A., Li, Q., Clifford, G. D., & Sameni, R.
%   (2026). A noise-robust model-based approach to T-wave amplitude measurement
%   and alternans detection. IEEE Transactions on Biomedical Engineering, 73(5),
%   1828-1838, doi:10.1109/TBME.2025.3616055.
%
% Revision History:
%   2023: First release
%
% Authors:
%   Reza Sameni, 2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Validate the input amplitude_sequence
if ~isvector(amplitude_sequence) || ~isnumeric(amplitude_sequence)
    error('input amplitude sequence must be a vector of numbers')
end

if length(amplitude_sequence) < 3
    error('input amplitude sequence must have at least 3 elements');
end

% Convert amplitude values to a binary high-low sequence.
% A value is 'high' (1) if it is greater than or equal to the preceding value, 
% and 'low' (0) otherwise.
fluctuation_sequence = amplitude_sequence(2 : end) >= amplitude_sequence(1 : end-1);

% Count the transitions between consecutive fluctuation states (row: current
% state, column: next state; 1 = low, 2 = high).
stm = zeros(2);
stm(1, 1) = sum(fluctuation_sequence(1:end-1) == 0 & fluctuation_sequence(2:end) == 0); % Low to Low
stm(1, 2) = sum(fluctuation_sequence(1:end-1) == 0 & fluctuation_sequence(2:end) == 1); % Low to High
stm(2, 1) = sum(fluctuation_sequence(1:end-1) == 1 & fluctuation_sequence(2:end) == 0); % High to Low
stm(2, 2) = sum(fluctuation_sequence(1:end-1) == 1 & fluctuation_sequence(2:end) == 1); % High to High

end
