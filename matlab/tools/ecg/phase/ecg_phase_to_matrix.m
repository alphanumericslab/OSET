function [I, end_of_beat_indexes] = ecg_phase_to_matrix(phase, N)
% ecg_phase_to_matrix - Binary (phase bin x time) matrix of an ECG phase signal.
%
%   Represents the cardiac phase of each sample as a one-hot column over N
%   phase bins, giving an N x T binary image of the cardiac cycle. Multiplying
%   a signal by this matrix (or by its row-normalized version) groups the
%   samples of all beats by phase, which is how phase-domain beat averages and
%   covariances are formed, e.g. in ecg_den_phase_domain_gp.
%
%   The phase is mapped linearly from [min(phase), max(phase)] onto the bin
%   numbers 1..N and rounded to the nearest bin. For a phase from
%   phase_calculator (range close to (-pi, pi]) the bin centres are thus
%   about 2*pi/(N-1) apart from -pi to pi, the two end bins being half width;
%   phases near -pi and +pi fall in separate bins (the bins are not circular). The end of each beat
%   is detected as a phase jump larger than pi between consecutive samples
%   (the wrap from +pi to -pi).
%
% Syntax:
%   [I, end_of_beat_indexes] = ecg_phase_to_matrix(phase, N)
%
% Inputs:
%   phase: Cardiac phase in radians, vector of length T (any orientation),
%       e.g. from phase_calculator.
%   N: Number of phase bins (positive integer).
%
% Outputs:
%   I: N x T binary matrix with a single one per column: I(k, t) = 1 when
%       sample t falls in phase bin k.
%   end_of_beat_indexes: Indexes of the last sample of each complete beat
%       (the sample before each phase wrap), same orientation as phase. The
%       last, possibly incomplete beat of the record is not included.
%
% Notes:
%   The bins are scaled to the observed phase range; a constant phase (zero
%   range) gives NaN bin numbers and an indexing error.
%
% Example:
%   % Phase-domain image of a 10 s ECG sampled at 500 Hz (R-peaks in peaks)
%   phase = phase_calculator(peaks);
%   [I, beat_ends] = ecg_phase_to_matrix(phase, 250);
%   avg_beat = (ecg * I') ./ sum(I, 2)';   % phase-domain average beat
%
% Revision History:
%   2021: First release
%   2026: Renamed from ECGPhaseToMatrix (snake_case); ECGPhaseToMatrix remains as a deprecated wrapper.
%
% Authors:
%   Reza Sameni, 2021
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

T = length(phase);
I = zeros(N, T);

% Map the phase range linearly onto the bin numbers 1..N (nearest bin)
phase_min = min(phase);
phase_max = max(phase);

loc = round((N - 1) * (phase - phase_min) / (phase_max - phase_min)) + 1;
for k = 1 : T
    I(loc(k), k) = 1;
end

% A jump larger than pi between consecutive samples is the +pi -> -pi wrap at the end of a beat
end_of_beat_indexes = find(abs(diff(phase)) > pi);
% The last (possibly incomplete) beat is not closed at sample T (disabled option):
% if end_of_beat_indexes(end) < T
%     end_of_beat_indexes = cat(2, end_of_beat_indexes, T);
% end
