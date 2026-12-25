function phase = PhaseShifting(phasein, teta)
% PhaseShifting - Deprecated: use phase_shifter instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PhaseShifting has been deprecated. Use phase_shifter instead.');
phase = phase_shifter(phasein, teta);
