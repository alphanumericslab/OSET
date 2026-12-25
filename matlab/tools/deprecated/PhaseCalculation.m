function [phase, phasepos] = PhaseCalculation(peaks)
% PhaseCalculation - Deprecated: use phase_calculator instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PhaseCalculation has been deprecated. Use phase_calculator instead.');
[phase, phasepos] = phase_calculator(peaks);
