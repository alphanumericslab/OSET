function x = beat_array(x, caller)
% beat_array - Return the beat as a double row vector, refusing a beat with a NaN sample.
%
%   This is the entry check of the public morphology functions: a NaN sample has no sign or
%   level, so the beat is not measured (never guessed).
%
% Syntax:
%   x = beat_array(x, caller)
%
% Inputs:
%   x: the beat (uV), vector of any orientation
%   caller: name of the calling function, used as the error identifier prefix
%
% Outputs:
%   x: the beat as a double row vector
%   The error <caller>:nan, 'beat contains NaN', is raised when a sample is NaN.
%
% Revision History:
%   2026: MATLAB port of the Python version (_morphology_common.beat_array)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x = double(x(:)).';
% A NaN sample has no sign or level: refuse the beat rather than measure around the gap.
if any(isnan(x))
    error([caller ':nan'], 'beat contains NaN');
end
end
