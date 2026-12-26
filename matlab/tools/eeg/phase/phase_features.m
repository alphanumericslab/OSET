function varargout = phase_features(phase_sig1,  fs, Th, varargin)
% phase_features - Phase features of one or two phase sequences: instantaneous frequency and phase resetting, phase shift and phase locking events.
%
%   Event features of instantaneous phase sequences, as used for EEG phase
%   dynamics and BCI features [1, 2]:
%   - one sequence phi: the phase increment PD(n) = phi(n+1) - phi(n) gives
%     the instantaneous frequency IF = fs*PD/(2*pi); its variation
%     PDV(n) = PD(n+1) - PD(n) (the second difference of the phase) marks a
%     phase shift event wherever |PDV| >= Th, i.e. where the phase departs
%     from a locally constant frequency;
%   - two sequences: the phase difference PD = phi1 - phi2 and its variation
%     PDV (first difference) give the same events for the relative phase:
%     phase shifts where |PDV| >= Th, phase locking elsewhere.
%   Phase locking (PL) is the complement of the phase shift events (PS). The
%   phase resetting indicator (PR) is +/-1 and changes sign at the first
%   sample of each run of phase shift events that follows a phase-locked
%   sample, so each segment of constant sign is an interval between two
%   phase resets. The indicators are offset by Th/100
%   so that they do not overlap when plotted together.
%
% Syntax:
%   [IF, PR, PS, PL] = phase_features(phase_sig1, fs, Th)          % one sequence
%   [PR, PS, PL, PDV, PD] = phase_features(phase_sig1, fs, Th)     % 2 x N phase matrix
%   [PR, PS, PL, PDV, PD] = phase_features(phase_sig1, fs, Th, phase_sig2)
%
% Inputs:
%   phase_sig1: Unwrapped phase sequence (rad), a vector of N samples (any
%       orientation); or two sequences as the rows of a 2 x N matrix.
%   fs: Sampling frequency (Hz).
%   Th: Threshold (rad per sample) of the phase variation that marks a phase
%       shift event.
%   phase_sig2 (optional): Second unwrapped phase sequence (rad), a vector
%       of N samples (any orientation).
%   The outputs are 1 x N whatever the orientation of the inputs.
%
% Outputs:
%   One sequence (all 1 x N):
%   IF: Instantaneous frequency (Hz), fs/(2*pi) times the first difference of
%       the phase (the last sample repeats the last difference).
%   PR: Phase resetting indicator (dimensionless), +/-(1 + Th/100), changing
%       sign at each run of phase shift events (the Th/100 offset, Th in rad
%       per sample, only separates the curves on a plot).
%   PS: Phase shift events (dimensionless): 1 + Th/100 where |PDV| >= Th, else 0 (the last
%       sample is always 0).
%   PL: Phase locking indicator (dimensionless; 1 where PS is 0, else 0), offset
%       by Th/100.
%   Two sequences (all 1 x N): PR, PS, PL as above, for the phase difference, and
%   PDV: Phase difference variation (rad per sample; first difference of PD,
%       last sample 0).
%   PD: Phase difference phase_sig1 - phase_sig2 (rad).
%
% Example:
%   % Phase of a 10 Hz rhythm with a phase jump of pi rad at 5 s (fs = 250 Hz)
%   fs = 250; t = (0 : 10*fs - 1)/fs;
%   ph = 2*pi*10*t + pi*(t >= 5);
%   [IF, PR, PS, PL] = phase_features(ph, fs, 0.2);
%   find(PS > 0) % the samples around the jump (1249 and 1250)
%   plot(t, PS, t, PR); xlabel('time (s)'); legend('PS', 'PR');
%   % (for a recorded signal, ph is a row of phase_est_trad or phase_est_zppp)
%
% Source:
%   Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj
%      and Reza Sameni, 2012-2017; user guide: E. Seraj, arXiv:1610.02249),
%      where it was named Phase_Features. Migrated into OSET in 2026 with
%      these changes: snake_case name (Phase_Features remains as a
%      deprecated MATLAB wrapper), Python port; a 2 x N input gives the same
%      outputs as two sequences; for one sequence the first difference of
%      the phase is padded with its last value (the 0 pad gave a spurious
%      phase shift event at the end). Details under Revision History.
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
%   2012: First release (Phase_Features)
%   2026: Renamed from Phase_Features (snake_case); Phase_Features remains as
%       a deprecated wrapper.
%   2026: The 2 x N form returns the same 1 x N outputs as the call with two
%       sequences (the second row was subtracted from both rows: 2 x N PR,
%       PS, PL, PD and a wrong PDV).
%   2026: One sequence: the first difference of the phase is padded with its
%       last value instead of 0. The 0 pad gave a spurious phase shift event
%       at sample N-1 whenever 2*pi*f/fs >= Th, and IF(N) = 0.
%   2026 (v5.1.0): A phase sequence given as a column vector is one sequence
%       (it was rejected as a matrix of more than two channels).
%
% Authors:
%   Esmaeil Seraj and Reza Sameni, 2012-2017
%   Reza Sameni, 2026: OSET update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Inputs: two 1 x N sequences of the same length, or one sequence (1 x N or 2 x N)
if isvector(phase_sig1)
    phase_sig1 = phase_sig1(:)'; % a vector of any orientation is one sequence
end
[m1, n1] = size(phase_sig1);
if nargin==4
    phase_sig2 = varargin{1};
    if isvector(phase_sig2)
        phase_sig2 = phase_sig2(:)';
    end
    [m2, n2] = size(phase_sig2);
    if m1~=1 || m2~=1
        error('***Phase Sequences Must Contain Only One Channel of Information***')
    end
    if m1~=m2 || n1~=n2
        error('***In Multi-signal Case, Phase Sequences Have to Be in Same Length***')
    end
elseif nargin>4
    error('Too Many Input Arguments: Please Check the Instructions')
end

% Features; flg selects the output list (1: one sequence, 2: phase difference)
switch nargin
    case 4
        flg = 2;
        % Phase difference and its variation; |PDV| >= Th is a phase shift event
        PD = phase_sig1 - phase_sig2;
        PDV = [diff(PD), 0];
        PS = zeros(m1 ,n1);
        for j=1:n1-1
            if PDV(j)>=Th || PDV(j)<=-Th
                PS(j) = 1+Th/100;
            end
        end
        % Phase locking elsewhere; the resetting indicator changes sign at the first sample of each
        % run of shift events (a gap between consecutive locked samples)
        PL = ~PS;
        PR = ones(m1, n1)+Th/100;    % offset by Th/100 so the indicators do not overlap in plots
        ind = find(PL~=0);
        for c=1:length(ind)-1
            if ind(c+1)~=ind(c)+1
                PR(1, ind(c)+1:end) = -PR(1, ind(c)+1:end);
            end
        end
        PL = PL+Th/100;
        
    case 3
        if m1==1
            flg = 1;
            % Phase increment (instantaneous frequency) and its variation (second difference of the phase)
            PD = [diff(phase_sig1), 0];
            if n1 > 1
                PD(end) = PD(end-1); % pad with the last increment: a 0 pad would create a spurious event at N-1
            end
            IF = fs*PD/2/pi;
            PDV = [diff(PD), 0];
            PS = zeros(m1 ,n1);
            for j=1:n1-1
                if PDV(j)>=Th || PDV(j)<=-Th
                    PS(j) = 1+Th/100;
                end
            end
            % Phase locking and resetting indicators, as for two sequences
            PL = ~PS;
            PR = ones(m1, n1)+Th/100;
            ind = find(PL~=0);
            for c=1:length(ind)-1
                if ind(c+1)~=ind(c)+1
                    PR(1, ind(c)+1:end) = -PR(1, ind(c)+1:end);
                end
            end
            PL = PL+Th/100;
        end
        
        if m1==2
            phase_sig2 = phase_sig1(2, :);
            phase_sig1 = phase_sig1(1, :); % the two rows are the two sequences (same as the four-input call)
            m1 = 1;
            flg = 2;
            PD = phase_sig1 - phase_sig2;
            PDV = [diff(PD), 0];
            PS = zeros(m1 ,n1);
            for j=1:n1-1
                if PDV(j)>=Th || PDV(j)<=-Th
                    PS(j) = 1+Th/100;
                end
            end
            PL = ~PS;
            PR = ones(m1, n1)+Th/100;    
            ind = find(PL~=0);
            for c=1:length(ind)-1
                if ind(c+1)~=ind(c)+1
                    PR(1, ind(c)+1:end) = -PR(1, ind(c)+1:end);
                end
            end
            PL = PL+Th/100;
            
        elseif m1>2
            error('***Input Phase Matrix Must Contain at Most TWO Channels***')
        end
        
    otherwise
        error('***Either the Fs or Threshold Value for Detecting Phase Shift Events (Th_PS) are not Specified***')
end
if flg == 2
    varargout = {PR, PS, PL, PDV, PD};
elseif flg == 1
    varargout = {IF, PR, PS, PL};
else
    error('***Something is NOT Right. Please Double-Check the Required Arguments!***')
end

end
