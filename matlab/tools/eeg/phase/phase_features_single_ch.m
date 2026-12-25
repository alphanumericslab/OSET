function [IF, PR, PS, PL] = phase_features_single_ch(meth, sig, fs, f0, varargin)
% phase_features_single_ch - Phase features of a signal at one frequency: instantaneous frequency and phase resetting, phase shift and phase locking events.
%
%   The instantaneous phase of sig in the band f0 +/- WS/2 Hz is estimated
%   by the conventional method (phase_est_trad, 'Trad') or by the zero-pole
%   perturbation method (phase_est_zppp, 'ZPPP'), and its features are
%   computed as in phase_features for one sequence: the phase increment
%   gives the instantaneous frequency, and the second difference of the
%   phase marks a phase shift event where its magnitude reaches the
%   threshold Th (rad per sample; by default 0.2 rad for 'Trad', 0.02 rad
%   for 'ZPPP', empirical values of the original toolbox). Typical use:
%   phase resetting and phase locking analysis of an EEG rhythm (e.g.
%   alpha at 10 Hz) [1, 2].
%
% Syntax:
%   [IF, PR, PS, PL] = phase_features_single_ch(meth, sig, fs, f0)
%   [IF, PR, PS, PL] = phase_features_single_ch(meth, sig, fs, f0, WS, ndft, pertnum)
%   [IF, PR, PS, PL] = phase_features_single_ch(meth, sig, fs, f0, WS, ndft, pertnum, Th)
%
% Inputs:
%   meth: Phase estimator, 'Trad' (phase_est_trad) or 'ZPPP' (phase_est_zppp).
%   sig: Single-channel signal, a vector (any orientation; used as a row), N samples
%       (any amplitude unit: only the phase is used).
%   fs: Sampling frequency (Hz).
%   f0: Frequency of interest (Hz, positive integer; f0 + WS must be below fs/2).
%   WS (optional): Stopband edge (Hz) of the lowpass prototype of the phase
%       estimator; each band is k +/- WS/2 Hz. Default: 1.
%   ndft (optional): Ignored by the phase estimators (kept for
%       compatibility). Default: 100.
%   pertnum (optional): Number of perturbed filters ('ZPPP' only).
%       Default: 100.
%   Th (optional): Phase shift event threshold (rad per sample) on the
%       magnitude of the second difference of the phase. It depends on fs
%       and on the estimator bandwidth WS. Default ([]): 0.2 rad/sample for
%       'Trad', 0.02 rad/sample for 'ZPPP' (empirical values of the original
%       toolbox).
%   WS, ndft and pertnum are given all three or none, Th after them; give
%   [] for a default.
%
% Outputs:
%   All outputs are 1 x N.
%   IF: Instantaneous frequency (Hz) at f0, from the phase estimator (last
%       sample 0).
%   PR: Phase resetting indicator, +/-(1 + Th/100), changing sign at each
%       run of phase shift events (dimensionless; Th: the event threshold, its
%       value in rad per sample, used only as a display offset).
%   PS: Phase shift events (dimensionless), 1 + Th/100 where |second difference of the
%       phase| >= Th, else 0.
%   PL: Phase locking indicator (dimensionless; 1 where PS is 0, else 0), offset
%       by Th/100.
%   See phase_features for the definitions.
%
% Requirements:
%   Signal Processing Toolbox (via phase_est_trad, phase_est_zppp)
%
% Example:
%   % Phase events of the 10 Hz component of an EEG-like signal (fs = 250 Hz)
%   fs = 250; t = (0 : 20*fs - 1)/fs;
%   x = cos(2*pi*10*t + pi*(t >= 10)) + 0.3*randn(size(t));
%   [IF, PR, PS, PL] = phase_features_single_ch('Trad', x, fs, 10);
%   plot(t, IF); xlabel('time (s)'); ylabel('instantaneous frequency (Hz)');
%
% Source:
%   Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj
%      and Reza Sameni, 2012-2017; user guide: E. Seraj, arXiv:1610.02249),
%      where it was named Phase_Features_SingleCh. Migrated into OSET in
%      2026 with these changes: snake_case name (Phase_Features_SingleCh
%      remains as a deprecated MATLAB wrapper), Python port; calls
%      phase_est_trad and phase_est_zppp; the first difference of the phase
%      is padded with its last value (the 0 pad gave a spurious phase shift
%      event at the end); optional event threshold Th. Details under
%      Revision History.
%
% References:
%   [1] E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation
%       with applications in brain-computer interface systems," Physiological
%       Measurement, vol. 38, no. 3, pp. 501-523, 2017.
%       doi:10.1088/1361-6579/aa5bba
%   [2] R. Sameni and E. Seraj, "A robust statistical framework for
%       instantaneous electroencephalogram phase and frequency estimation and
%       analysis," Physiological Measurement, vol. 38, no. 12, pp. 2141-2163,
%       2017. doi:10.1088/1361-6579/aa93a1
%   [3] E. Seraj, "Cerebral Signal Instantaneous Parameters Estimation MATLAB
%       Toolbox - User Guide Version 2.3," arXiv:1610.02249, 2016.
%       https://arxiv.org/abs/1610.02249
%
% Revision History:
%   2012: First release (Phase_Features_SingleCh)
%   2026: Renamed from Phase_Features_SingleCh (snake_case);
%       Phase_Features_SingleCh remains as a deprecated wrapper. Calls
%       phase_est_trad and phase_est_zppp (whose elapsed-time printouts were
%       removed).
%   2026: The first difference of the phase is padded with its last value
%       instead of 0 (the 0 pad gave a spurious phase shift event at sample
%       N-1 whenever 2*pi*f0/fs >= the event threshold).
%   2026: Optional input Th (phase shift event threshold, rad per sample)
%       after pertnum; [] keeps the method defaults (0.2 rad 'Trad', 0.02 rad
%       'ZPPP').
%
% Authors:
%   Esmaeil Seraj and Reza Sameni, 2012-2017
%   Reza Sameni, 2026: OSET update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Inputs: estimator settings default to WS = 1 Hz, ndft = 100, pertnum = 100, Th = method default
Th = [];
sig = sig(:)';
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
    if nargin == 8
        Th = varargin{4};   % phase shift event threshold (rad per sample); [] = method default
    end
end

[m, n] = size(sig);
if m~=1
    error('***Input Signal Must Contain Only One Channel of Information***')
end
meth1 = 'Trad';
meth2 = 'ZPPP';

% Phase (and instantaneous frequency) of the band at f0 Hz: row f0 of the estimator output
if (strcmp(meth1, meth)==1) 
    [phase, IF, ~] = phase_est_trad(sig, fs, WS_trad, f0, ndft);
    flg = 0;

elseif (strcmp(meth2, meth)==1)
    [phase, IF, ~] = phase_est_zppp(sig, fs, WS_pert, f0, ndft, pertnum);
    flg = 1;
    
else
    error('***Please Enter the Name of the Phase Estimation Method Correctly (Available methods are "ZPPP" and "Trad")***')
end
phase = phase(f0, :);
IF = IF(f0, :);

% Phase increment and its variation (second difference of the phase)
PD = [diff(phase), 0];
if n > 1
    PD(end) = PD(end-1); % pad with the last increment: a 0 pad would create a spurious event at N-1
end
PDV = [diff(PD), 0];

if ~isempty(Th)
    Th_PS = Th;      % user-given event threshold (rad per sample)
elseif flg == 0
    Th_PS = 0.2;     % default event threshold (rad per sample) for the conventional phase, set empirically
else
    Th_PS = 0.02;    % default event threshold (rad per sample) for the Z-PPP phase, set empirically
end

% Phase shift events where |PDV| >= Th_PS; phase locking elsewhere; the resetting indicator changes
% sign at the first sample of each run of shift events (as in phase_features)
PS = zeros(m ,n);
for j=1:n-1
    if PDV(j)>=Th_PS || PDV(j)<=-Th_PS
        PS(j) = 1+Th_PS/100;
    end
end
PL = ~PS;
PR = ones(m, n)+Th_PS/100;          % offset by Th/100 so the indicators do not overlap in plots
ind = find(PL~=0);
for c=1:length(ind)-1
    if ind(c+1)~=ind(c)+1
        PR(1, ind(c)+1:end) = -PR(1, ind(c)+1:end);
    end
end
PL = PL+Th_PS/100;

end
