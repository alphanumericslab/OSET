function [T0, T1] = SynchPhaseTimes2(peaks)
% SynchPhaseTimes2 - Deprecated: use synchronous_phase_samples instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SynchPhaseTimes2 has been deprecated. Use synchronous_phase_samples instead.');
[T0, T1] = synchronous_phase_samples(peaks);
