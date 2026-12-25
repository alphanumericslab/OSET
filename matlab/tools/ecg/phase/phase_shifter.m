function phase = phase_shifter(phasein, teta)
% phase_shifter - Phase shifter; used for shifting the ECG phase signal.
%
%   Adds a constant phase shift teta to an ECG phase signal and wraps the
%   result back to [-pi, pi): phase = mod(phasein + teta + pi, 2*pi) - pi.
%   Since the ECG phase (from phase_calculator) is 0 at the R-peaks, a
%   shifted phase moves the phase origin to another point of the cardiac
%   cycle; e.g. a shift of -pi/2 moves it about a quarter of a beat
%   later, together with the phase wrap (+/-pi). Typical uses are aligning
%   the phase bins of phase-domain beat averaging (e.g. the half-bin shift
%   pi/bins in ecg_den_phase_domain_gp) and choosing where the phase origin
%   and wrap fall within the beat in phase-domain processing, such as mean
%   beat extraction and the extended Kalman filter of the ECG dynamical
%   model.
%
% Syntax:
%   phase = phase_shifter(phasein, teta)
%
% Inputs:
%   phasein: ECG phase in radians (vector or matrix of any size), e.g. from
%       phase_calculator.
%   teta: Desired phase shift in radians (scalar). teta > 0 and teta < 0
%       correspond to phase leads and phase lags, respectively.
%
% Outputs:
%   phase: The shifted phase in [-pi, pi), same size as phasein. Note that
%       a phase of exactly +pi is mapped to -pi, even for teta = 0.
%
% Example:
%   % ECG phase with its origin moved a quarter of a beat (pi/2) earlier
%   phase = phase_shifter(phase_calculator(peaks), pi/2);
%
% References:
%   - Sameni, R., Jutten, C., & Shamsollahi, M. B. (2008). Multichannel
%     electrocardiogram decomposition using periodic component analysis.
%     IEEE Transactions on Biomedical Engineering, 55(8), 1935-1940,
%     doi:10.1109/TBME.2008.919714.
%   - Sameni, R., Shamsollahi, M. B., Jutten, C., & Clifford, G. D. (2007). A
%     nonlinear Bayesian filtering framework for ECG denoising. IEEE
%     Transactions on Biomedical Engineering, 54(12), 2172-2185, doi:10.1109/TBME.2007.897817.
%
% Revision History:
%   2006: First release
%   2023: Renamed from deprecated version PhaseShifting
%
% Authors:
%   Reza Sameni, 2006-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

phase = phasein + teta;
% Wrap back to [-pi, pi)
phase = mod(phase + pi, 2 * pi) - pi;
