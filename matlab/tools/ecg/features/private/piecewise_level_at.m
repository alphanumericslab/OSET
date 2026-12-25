function v = piecewise_level_at(lvl, t)
% piecewise_level_at - The reference level at a sample index (the line is extended beyond its points).
%
%   Private helper of the ECG wave measures (ecg_wave_amplitude,
%   ecg_wave_area, ...; Python oset.ecg.features._piecewise.level_at). The
%   reference level is the line v(t) = v0 + slope (t - t0); a constant
%   level has slope 0 and the signal's zero is [0, 0, 0].
%
% Syntax:
%   v = piecewise_level_at(lvl, t)
%
% Inputs:
%   lvl: [v0, t0, slope] of piecewise_level: level v0 (unit of the signal) at
%     the sample index t0, slope in signal unit per sample.
%   t: Sample index (1-based, may be fractional), or a vector of them.
%
% Outputs:
%   v: The level at t (same size as t).
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/levels.py.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

v = lvl(1) + lvl(3) * (t - lvl(2));
end
