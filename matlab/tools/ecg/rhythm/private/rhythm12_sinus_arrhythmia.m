function tf = rhythm12_sinus_arrhythmia(pp, p)
% rhythm12_sinus_arrhythmia - Sinus arrhythmia on the PP intervals of consecutive conducted sinus P waves, for rhythm_analysis_12lead.
%
%   'Longest and shortest P-P intervals vary by > 0.16 seconds or 10%'
%   (Emory). sinus_arrhythmia_rule 'either': the range exceeds
%   sinus_arrhythmia_pp_ms or sinus_arrhythmia_pp_pct of the mean PP (as
%   printed); 'both': it exceeds both (the reading under which Emory's
%   sinus-rhythm print, 'varies by < 0.16sec or < 10%', is the complement).
%   Port of rhythm_analysis_12lead._sinus_arrhythmia of the Python version.
%
% Syntax:
%   tf = rhythm12_sinus_arrhythmia(pp, p)
%
% Inputs:
%   pp: PP intervals (ms, vector of at least one value)
%   p: Struct of the options (sinus_arrhythmia_pp_ms, sinus_arrhythmia_pp_pct,
%       sinus_arrhythmia_rule)
%
% Outputs:
%   tf: Logical scalar, true for sinus arrhythmia
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% PP range against the absolute limit (ms) and the relative one (% of the mean PP).
rng = max(pp) - min(pp);
a = rng > p.sinus_arrhythmia_pp_ms;
b = rng > p.sinus_arrhythmia_pp_pct / 100.0 * mean(pp);
if strcmp(p.sinus_arrhythmia_rule, 'both')
    tf = a && b;
else
    tf = a || b;
end
end
