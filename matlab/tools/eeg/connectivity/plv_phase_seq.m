function PLV = plv_phase_seq(varargin)
% plv_phase_seq - Pairwise phase locking value (PLV) of instantaneous phase sequences.
%
%   The phase locking value of two phase sequences phi_k(n) and phi_l(n),
%   n = 1, ..., L, is the modulus of the mean phasor of their phase
%   difference [1]:
%
%       PLV(k, l) = |(1/L) * sum_n exp(j*(phi_k(n) - phi_l(n)))|.
%
%   It is 1 when the phase difference is constant over the L samples (phase
%   locking, whatever the amplitudes) and near 0 when it is spread uniformly
%   over the circle; for independent phases its expected value is about
%   sqrt(pi/(4*L)), so short windows are biased upwards. The phases are
%   usually the instantaneous phases of narrowband signals, e.g. the phase of
%   an EEG rhythm estimated by phase_est, phase_est_trad or phase_est_zppp
%   [2, 3, 4]; plv_raw_sig estimates the phases and calls the same formula.
%
% Syntax:
%   PLV = plv_phase_seq(phase_sig)
%   PLV = plv_phase_seq(phase_sig1, phase_sig2, phase_sig3, ...)
%
% Inputs:
%   phase_sig: Matrix of phase sequences (rad), sequences x samples, at
%       least two rows.
%   phase_sig1, phase_sig2, ...: Alternatively, two or more phase vectors
%       (rad) of the same length and orientation.
%
% Outputs:
%   PLV: PLV matrix (dimensionless, 0 to 1), sequences x sequences (symmetric, ones on the
%       diagonal); for two sequences, their PLV (a scalar).
%
% Example:
%   % Two 10 Hz phases with a constant lag plus phase noise (fs = 250 Hz)
%   t = (0 : 2*250 - 1)/250;
%   phi1 = 2*pi*10*t + 0.3*randn(size(t));
%   phi2 = 2*pi*10*t + pi/4 + 0.3*randn(size(t));
%   plv = plv_phase_seq(phi1, phi2); % about exp(-0.3^2) = 0.91
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862), where it was
%      named PLV_PhaseSeq. Migrated into OSET in 2026 with these changes:
%      snake_case name (PLV_PhaseSeq remains as a deprecated MATLAB
%      wrapper); Python port. Details under Revision History.
%
% References:
%   [1] J. P. Lachaux, E. Rodriguez, J. Martinerie and F. J. Varela,
%       "Measuring phase synchrony in brain signals," Human Brain Mapping,
%       vol. 8, no. 4, pp. 194-208, 1999,
%       doi:10.1002/(SICI)1097-0193(1999)8:4<194::AID-HBM4>3.0.CO;2-C.
%   [2] E. Seraj and R. Sameni, "Robust electroencephalogram phase
%       estimation with applications in brain-computer interface systems,"
%       Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017.
%       https://doi.org/10.1088/1361-6579/aa5bba
%   [3] E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal
%       Processing: an ERP and functional connectivity MATLAB toolbox - User
%       Guide, Version 1.0," arXiv:1907.02862, 2019.
%   [4] R. Sameni and E. Seraj, "A robust statistical framework for
%       instantaneous electroencephalogram phase and frequency estimation
%       and analysis," Physiological Measurement, vol. 38, no. 12,
%       pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1
%
% Revision History:
%   2018: First release (ERP_Connectivity_EMG_Analysis toolbox)
%   2026: Included in OSET as plv_phase_seq (formerly PLV_PhaseSeq; the old
%       name is a deprecated wrapper)
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% the phase sequences as a cell array: the rows of one matrix, or the given vectors
if nargin<1
    error('***Calculating Pairwise PLV Requires at Least TWO Phase Sequences***')
end
if nargin<2
    [aa, bb] = size(varargin{1});
    if aa==1
        error('***Calculating Pairwise PLV Requires at Least TWO Phase Sequences***')
    else
        L = bb;
        phase_sig = cell(1, aa);
        for j=1:aa
            phase_sig{j} = varargin{1}(j, :);
        end
    end
else
    L = length(varargin{1});
    phase_sig = cell(1, length(varargin));
    for i=1:length(varargin)
        phase_sig{i} = varargin{i};
    end
end

% phase difference of every pair (the diagonal of the replicated cell is the n sequences)
[~, n1] = size(phase_sig);
phase_sig = repmat(phase_sig, n1, 1);
[~, nn] = size(phase_sig);

phase_diff = cell(nn);
for k1=1:nn
    for k2=1:nn
        phase_diff{k1, k2} = phase_sig{k1, k1} - phase_sig{k2, k2};
    end
end

% modulus of the mean phasor of each phase difference
PLV = zeros(nn);
for l1=1:nn
    for l2=1:nn
        PLV(l1, l2) = abs(sum(exp(1j*(phase_diff{l1, l2}))))/L;
    end
end
% two sequences: their PLV as a scalar
[PLVm, ~] = size(PLV);
if PLVm==2
	PLV = PLV(1, 2);
end

end
