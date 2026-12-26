function tf = morph12_qrs_bizarre(rsi, reading, rs_interval_ms)
% morph12_qrs_bizarre - QRS_bizarre: a QRS whose precordial shape is that of ventricular origin by the Brugada criteria (port of _bizarre of ecg_morphology_qrs_12lead).
%
%   'absence of an RS complex in all precordial leads', or 'When an RS
%   complex is present in one or more precordial leads, an RS interval of
%   more than 100 msec' (Brugada et al. 1991; rs_interval_ms): 'When an RS
%   complex was present in more than one precordial lead, the longest RS
%   interval in any precordial lead was measured', so the test is that of
%   the longest RS interval of V1-V6. Which complexes are RS complexes is
%   decided by rs_interval. The QRS width of the statement is not part of
%   this test.
%
% Syntax:
%   tf = morph12_qrs_bizarre(rsi, reading, rs_interval_ms)
%
% Inputs:
%   rsi: containers.Map, lead name -> rs_interval result (fields rs,
%       interval_ms)
%   reading: 'brugada1991', or [] (not supplied)
%   rs_interval_ms: RS interval of ventricular origin (ms)
%
% Outputs:
%   tf: true, false, or [] with reading [] or without all six precordial
%       leads split into waves
%
%   Errors: ecg_morphology_qrs_12lead:bizarre_reading, for an unknown reading.
%
% References:
%   P. Brugada, J. Brugada, L. Mont, J. Smeets, E. W. Andries, A new approach
%   to the differential diagnosis of a regular tachycardia with a wide QRS
%   complex, Circulation 1991;83(5):1649-1659. doi:10.1161/01.CIR.83.5.1649.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026 (v5.1.0): Help: the test is that of the longest RS interval of V1-V6 (same result as before for the
%       same rs_interval results)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

PRECORDIAL = {'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
tf = [];
if isempty(reading) || ~all(isKey(rsi, PRECORDIAL))
    return
end
if ~strcmp(reading, 'brugada1991')
    error('ecg_morphology_qrs_12lead:bizarre_reading', 'bizarre_reading: unknown reading ''%s''', char(string(reading)));
end
% RS intervals of the precordial leads that have an RS complex; none (no RS anywhere) or the
% longest of them above rs_interval_ms is a QRS of ventricular origin.
with_rs = [];
for i = 1 : numel(PRECORDIAL)
    r = rsi(PRECORDIAL{i});
    if r.rs
        with_rs(end + 1) = r.interval_ms; %#ok<AGROW>
    end
end
tf = isempty(with_rs) || max(with_rs) > rs_interval_ms;
end
