function PLV = plv_raw_sig(meth, sig1, fs, f0, varargin)
% plv_raw_sig - Phase locking value (PLV) of multichannel signals (or of two signals) at one frequency, from the raw signals.
%
%   The instantaneous phase of every channel in the narrow band f0 +/- WS/2
%   Hz is estimated by the conventional analytic-signal method
%   (phase_est_trad, 'Trad') or by the robust zero-pole perturbation method
%   (phase_est_zppp, 'ZPPP'), which averages the phase over pertnum randomly
%   perturbed filters and is less sensitive to the phase jumps of low
%   envelope segments [1, 2]. The PLV of each channel pair is the modulus of
%   the mean phasor of their phase difference over the whole record,
%
%       PLV(i, j) = |(1/L) * sum_n exp(j*(phi_i(n) - phi_j(n)))|,
%
%   1 for a constant phase lag, near 0 for unrelated phases (see
%   plv_phase_seq, which computes the PLV of given phase sequences). Typical
%   use: phase synchrony of an EEG rhythm (e.g. alpha at 10 Hz) between
%   electrodes [3].
%
% Syntax:
%   PLV = plv_raw_sig(meth, sig1, fs, f0)
%   PLV = plv_raw_sig(meth, sig1, fs, f0, WS, ndft, pertnum)
%   PLV = plv_raw_sig(meth, sig1, fs, f0, WS, ndft, pertnum, sig2)
%
% Inputs:
%   meth: Phase estimation method, 'Trad' (phase_est_trad) or 'ZPPP'
%       (phase_est_zppp).
%   sig1: Multichannel signal, channels x samples (at least two channels);
%       or a single channel when sig2 is given. A vector (any orientation)
%       is one channel. Any amplitude unit (only the phase is used).
%   fs: Sampling frequency (Hz).
%   f0: Frequency of interest (Hz, positive integer; f0 + WS must be below
%       fs/2).
%   WS (optional): Stopband edge (Hz) of the lowpass prototype of the phase
%       estimators; the band is f0 +/- WS/2 Hz. Default: 1.
%   ndft (optional): Ignored, kept for compatibility (both methods estimate
%       the phase at exactly f0 Hz). Default: 100.
%   pertnum (optional): Number of perturbed filters ('ZPPP'). Default: 100.
%   sig2 (optional): Second single-channel signal, a vector of the length
%       of sig1 (any amplitude unit).
%   The optional inputs are given all three (or four, with sig2) or none;
%   give [] for a default.
%
% Outputs:
%   PLV: PLV matrix (dimensionless, 0 to 1), channels x channels (symmetric, ones on the diagonal);
%       for two channels (or sig1 and sig2), their PLV (a scalar).
%
% Requirements:
%   Signal Processing Toolbox (via phase_est_trad, phase_est_zppp)
%
% Notes:
%   The PLV is computed over the whole record, including the filter
%   transients of the phase estimators at both ends (about 2.7/WS seconds,
%   see phase_est_trad); for long-term PLVs these are negligible, otherwise
%   crop the signals or use plv_phase_seq on the cropped phases.
%   'ZPPP' draws random perturbations (rand) channel by channel; seed with
%   rng for reproducible results.
%
% Example:
%   % Alpha (10 Hz) phase locking of two channels with a constant lag
%   fs = 250; t = (0 : 20*fs - 1)/fs;
%   x = [cos(2*pi*10*t); cos(2*pi*10*t - pi/3)] + 0.5*randn(2, numel(t));
%   plv = plv_raw_sig('Trad', x, fs, 10); % close to 1
%
% Source:
%   Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj
%      and Reza Sameni, 2012-2017; user guide: E. Seraj, arXiv:1610.02249),
%      where it was named PLV_RawSig. Migrated into OSET in 2026 with these
%      changes: snake_case name (PLV_RawSig remains as a deprecated MATLAB
%      wrapper), Python implementation; calls phase_est_trad and
%      phase_est_zppp; a single-channel sig1 is an error with the optional
%      inputs too (it returned PLV = 1). Details under Revision History.
%
% References:
%   [1] E. Seraj and R. Sameni, "Robust electroencephalogram phase
%       estimation with applications in brain-computer interface systems,"
%       Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017.
%       https://doi.org/10.1088/1361-6579/aa5bba
%   [2] R. Sameni and E. Seraj, "A robust statistical framework for
%       instantaneous electroencephalogram phase and frequency estimation
%       and analysis," Physiological Measurement, vol. 38, no. 12,
%       pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1
%   [3] J. P. Lachaux, E. Rodriguez, J. Martinerie and F. J. Varela,
%       "Measuring phase synchrony in brain signals," Human Brain Mapping,
%       vol. 8, no. 4, pp. 194-208, 1999,
%       doi:10.1002/(SICI)1097-0193(1999)8:4<194::AID-HBM4>3.0.CO;2-C.
%   [4] E. Seraj, "Cerebral Signal Instantaneous Parameters Estimation MATLAB
%       Toolbox - User Guide Version 2.3," arXiv:1610.02249, 2016.
%       https://arxiv.org/abs/1610.02249
%
% Revision History:
%   2012: First release
%   2026: Renamed from PLV_RawSig (snake_case); PLV_RawSig remains as a
%       deprecated wrapper. Calls phase_est_trad and phase_est_zppp (formerly
%       Phase_Ex_Trad and Phase_Ex_ZPPP), which no longer print elapsed times.
%   2026: A single-channel sig1 is an error with the optional inputs too
%       (the 7-input call returned PLV = 1).
%   2026 (v5.1.0): A vector sig1 of any orientation is one channel (a column
%       was taken as one-sample channels and rejected with sig2).
%
% Authors:
%   Esmaeil Seraj and Reza Sameni, 2012-2017
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isvector(sig1)
    sig1 = sig1(:)'; % a vector of any orientation is one channel
end
% optional inputs: none, all three, or all three and sig2 ([] for a default)
if nargin<4
    error('***Not Enough Input Arguments: Please Check the Instructions***')
elseif nargin==4
    WS_trad = 1;
    WS_pert = 1;
    ndft = 100;
    pertnum = 100;
elseif nargin>4
        if nargin>8
            error('***Too Many Input Arguments: Please Check the Instructions***')
        end
        if nargin<7
            error('***An Empty Bracket [] Must be Used for the Values NOT Being Specified***')
        end
end
if nargin==7
    [m1, L] = size(sig1);
    if m1==1
        error('***In Multi-channel Case, Input Signal Must Contain at Least TWO Channels of Information***')
    end
    if isempty(varargin{1})
        WS_trad = 1;
        WS_pert = 1;
    else
        WS_trad = varargin{1};
        WS_pert = varargin{1};
    end
    if isempty(varargin{2})
        ndft = 100;
    else
        ndft = varargin{2};
    end
    if isempty(varargin{3})
        pertnum = 100;
    else
        pertnum = varargin{3};
    end
elseif nargin==8 % two single-channel signals, stacked as two channels
    sig2 = varargin{4};
    sig2 = sig2(:)';
    [m2, n2] = size(sig2);
    [m1, n1] = size(sig1);
    if m1~=1 || m2~=1
        error('***In Multi-signal Case, Signals Must Contain Only One Channel of Information***')
    end
    if m1~=m2 || n1~=n2
        error('***Input Signals Dimension Mismatch***')
    end
    if isempty(varargin{1})
        WS_trad = 1;
        WS_pert = 1;
    else
        WS_trad = varargin{1};
        WS_pert = varargin{1};
    end
    if isempty(varargin{2})
        ndft = 100;
    else
        ndft = varargin{2};
    end
    if isempty(varargin{3})
        pertnum = 100;
    else
        pertnum = varargin{3};
    end
    sig1 = [sig1; sig2];
    [m1, L] = size(sig1);
elseif nargin<=7
    [m1, L] = size(sig1);
    if m1==1
        error('***In Multi-channel Case, Input Signal Must Contain at Least TWO Channels of Information***')
    end
end
% one cell per channel
sig = cell(1, m1);
for i=1:m1
    sig{i} = sig1(i, :);
end
meth1 = 'Trad';
meth2 = 'ZPPP';

% instantaneous phase of every channel at f0 Hz: row f0 of the 1-Hz-spaced phase estimates
phase_sig = cell(1, m1);
if (strcmp(meth1, meth)==1)
    for j=1:m1
        [phase_sig1, ~, ~] = phase_est_trad(sig{j}, fs, WS_trad, f0, ndft);
        phase_sig{j} = phase_sig1(f0, :);
    end
            
elseif (strcmp(meth2, meth)==1)
    for c=1:m1
        [phase_sig1, ~, ~] = phase_est_zppp(sig{c}, fs, WS_pert, f0, ndft, pertnum);
        phase_sig{c} = phase_sig1(f0, :);
    end
    
else
error('***Please Enter the Name of the Phase Estimation Method Correctly (Available methods are "ZPPP" and "Trad")***')
end
phase_sig = repmat(phase_sig, m1, 1);
[~, nn] = size(phase_sig);

% PLV matrix: modulus of the mean phasor of the phase difference of every pair (the diagonal of
% the replicated cell is the m1 phase sequences)
phase_diff = cell(nn);
for k1=1:nn
    for k2=1:nn
        phase_diff{k1, k2} = phase_sig{k1, k1} - phase_sig{k2, k2};
    end
end

PLV = zeros(nn);
for l1=1:nn
    for l2=1:nn
        PLV(l1, l2) = abs(sum(exp(1j*(phase_diff{l1, l2}))))/L;
    end
end
if m1==2 % two channels: their PLV as a scalar
	PLV = PLV(1, 2);
end

end
