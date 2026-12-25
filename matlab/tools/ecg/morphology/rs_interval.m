function res = rs_interval(waves, qrs_onset, fs)
% rs_interval - The RS complex of one QRS and its RS interval: from the QRS onset to the S nadir.
%
%   waves is the labelled split of qrs_wave_segments (name, sign, peak, ...). A complex is an RS
%   complex when it has an R wave (a positive wave) followed by an S wave (a negative wave
%   labelled S, S', ...): 'When an RS complex is present in one or more precordial leads, an RS
%   interval of more than 100 msec is highly specific for ventricular tachycardia' (Brugada et
%   al. 1991, abstract). The RS interval is measured from the QRS onset (the onset of the R wave,
%   or of the Q wave before it; a choice of this implementation) to the peak (nadir) of the first
%   S wave. Used per precordial lead for the 'bizarre QRS' test of ecg_morphology_qrs_12lead.
%
% Syntax:
%   res = rs_interval(waves, qrs_onset, fs)
%
% Inputs:
%   waves: struct array of qrs_wave_segments (fields name, sign, peak), in time order; empty
%       for a QRS not split into waves
%   qrs_onset: sample index (1-based) of the QRS onset, on the axis of the waves' peak indices
%   fs: sampling frequency (Hz)
%
% Outputs:
%   res: struct with the fixed fields
%       rs: logical, the complex has an R wave followed by an S wave
%       interval_ms: QRS onset to the nadir of the first S wave after the first R wave (ms; NaN
%           without an RS complex)
%
% References:
%   P. Brugada, J. Brugada, L. Mont, J. Smeets, E. W. Andries, A new approach to the
%   differential diagnosis of a regular tachycardia with a wide QRS complex, Circulation
%   1991;83:1649-1659, doi:10.1161/01.CIR.83.5.1649.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in step with the
%       reviewed Python version
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Default: no RS complex.
res = struct('rs', false, 'interval_ms', NaN);
% The first positive wave is the R wave; without one there is no RS complex.
first_r = find(arrayfun(@(w) w.sign > 0, waves), 1);
if isempty(first_r)
    return
end
% The first negative wave after it that is labelled S (S, S', ...) is the S wave.
for k = first_r + 1 : numel(waves)
    if waves(k).sign < 0 && startsWith(waves(k).name, 'S')
        res.rs = true;
        % Samples to ms on the waves' index axis.
        res.interval_ms = 1000.0*(double(waves(k).peak) - double(qrs_onset))/fs;
        return
    end
end
end
