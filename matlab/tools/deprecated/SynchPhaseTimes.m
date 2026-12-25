function [T0,T1] = SynchPhaseTimes(peaks,phase)
% SynchPhaseTimes - Deprecated: use synchronous_phase_samples instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SynchPhaseTimes has been deprecated. Use synchronous_phase_samples instead.');
[T0, T1] = synchronous_phase_samples(peaks, phase);
