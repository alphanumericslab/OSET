function varargout = detections_12lead_morph(fn, varargin)
% detections_12lead_morph - Calls a beat-morphology function, giving [] when the lead cannot be measured.
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.morph); not part of the public API.
%
%   Returns fn(varargin{:}) (a morphology function of tools/ecg/morphology on
%   one lead). A lead whose average beat contains NaN cannot be measured: the
%   morphology functions then raise an error with an identifier ending in
%   ':nan' and the message 'beat contains NaN', and this function returns []
%   for every output instead, so the detector skips that lead and measures the
%   others. The same holds for a lead whose wave window is missing or too
%   short (identifier ending in ':window': e.g. a P or T wave of fewer samples
%   than p_min_samples / t_min_samples). Any other error is raised.
%
% Syntax:
%   [out1, out2, ...] = detections_12lead_morph(fn, arg1, arg2, ...)
%
% Inputs:
%   fn: Function handle (e.g. @qrs_wave_segments)
%   arg1, arg2, ...: Its arguments
%
% Outputs:
%   out1, out2, ...: Its outputs, or [] each when the beat contains NaN or the
%       wave window is missing or too short
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026 (v5.1.0): [] also when the wave window of the lead is missing or too
%       short (the error was raised, so one lead with a P or T wave of fewer
%       than 4 samples stopped the whole record)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

n = max(nargout, 1); % at least one output, as for a call without assignment
varargout = cell(1, n);
try
    [varargout{1 : n}] = fn(varargin{:});
catch err
    % Only the NaN-beat and the wave-window errors mean "lead not measured"; any other error is a real failure.
    if ~((endsWith(err.identifier, ':nan') && contains(err.message, 'beat contains NaN')) ...
            || endsWith(err.identifier, ':window'))
        rethrow(err);
    end
    varargout = cell(1, n);
end
end
