function [phase, phasepos] = phase_calculator(peaks)
% phase_calculator - ECG phase calculation from a given set of R-peaks.
%
%   Assigns to every sample a cardiac phase that grows linearly in time from
%   0 at one R-peak to 2*pi at the next, so that each beat, whatever its RR
%   interval, spans one full phase cycle. In an RR interval of m samples the
%   phase step is 2*pi/m per sample. Before the first and after the last
%   R-peak, the phase is extrapolated with the step of the first and the last
%   RR interval, respectively. The result is wrapped to (-pi, pi], placing the
%   R-peaks at phase 0 and the beat boundary (the midpoint of each RR
%   interval) at +/-pi.
%
%   The phase acts as a time-warping of the beats: samples of equal phase in
%   different beats are taken as the same point of the cardiac cycle (a
%   linear model of the beat-to-beat change in the RR interval). It is the
%   phase used by the ECG dynamical model and the extended Kalman filter
%   (Sameni et al., 2007), by periodic component analysis (Sameni et al.,
%   2008) and by the OSET phase-domain beat averaging, denoising and
%   modelling functions.
%
% Syntax:
%   [phase, phasepos] = phase_calculator(peaks)
%
% Inputs:
%   peaks: R-peak impulse train (vector of length N, any orientation;
%       nonzero at the R-peaks, at least two R-peaks).
%
% Outputs:
%   phase: Row vector (1 x N) of the phase in radians, in (-pi, pi]. The
%       R-peaks are located at phase = 0.
%   phasepos: Row vector (1 x N) of the same phase in [0, 2*pi). The R-peaks
%       are again located at phasepos = 0.
%
% Example:
%   % Cardiac phase of an ECG sampled at fs = 500 Hz, R-peaks from a peak detector
%   peaks = peak_det_simple(ecg, 1.2/500, 1);
%   phase = phase_calculator(peaks);
%   plot(ecg); hold on; plot(phase); % one -pi..pi cycle per beat, 0 at the R-peaks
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
%   2023: Renamed from deprecated version PhaseCalculation
%
% Authors:
%   Reza Sameni, 2008-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

phasepos = zeros(1, length(peaks));

% Linear phase from 2*pi/m just after each R-peak to 2*pi at the next one (m: RR interval in samples)
I = find(peaks);
for i = 1:length(I)-1
    m = I(i+1) - I(i);
    phasepos(I(i)+1:I(i+1)) = 2*pi/m : 2*pi/m : 2*pi;
end
% Before the first R-peak: extrapolated backwards with the step of the first RR interval
m = I(2) - I(1);
L = length(phasepos(1:I(1)));
phasepos(1:I(1)) = 2*pi - (L-1)*2*pi/m : 2*pi/m : 2*pi;

% After the last R-peak: extrapolated forwards with the step of the last RR interval
m = I(end) - I(end-1);
L = length(phasepos(I(end)+1:end));
phasepos(I(end)+1:end) = 2*pi/m : 2*pi/m : L*2*pi/m;

% 2*pi at the R-peaks becomes 0; the extrapolated parts are wrapped into [0, 2*pi)
phasepos = mod(phasepos, 2*pi);

% Shift (pi, 2*pi) down by 2*pi to get the phase in (-pi, pi]
phase = phasepos;
I = find(phasepos > pi);
phase(I) = phasepos(I) - 2*pi;
