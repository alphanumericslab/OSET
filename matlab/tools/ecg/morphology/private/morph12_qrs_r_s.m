function [r, s] = morph12_qrs_r_s(waves)
% morph12_qrs_r_s - Largest R height and largest S depth of the QRS waves of a lead (port of _r_s of ecg_morphology_qrs_12lead).
%
%   Every positive wave counts as R; every negative wave but the Q wave counts
%   as S (a QS complex counts as S): by the naming of qrs_wave_segments a
%   negative wave before the first R is Q and those after it are S, S', and
%   a QS complex has no R, so its depth is the S depth of R/S. 0 when the
%   lead has no such wave. Used for the equiphasic test, the precordial
%   transition and the tall biphasic R/S complexes.
%
% Syntax:
%   [r, s] = morph12_qrs_r_s(waves)
%
% Inputs:
%   waves: The struct array of waves of qrs_wave_segments (fields sign, name,
%       amp_uV)
%
% Outputs:
%   r: Largest R height (uV, >= 0)
%   s: Largest S depth (uV, <= 0)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

r = 0.0;
s = 0.0;
if isempty(waves)
    return
end
% R: every positive wave; S: every negative wave but Q (so QS counts as S)
amp = [waves.amp_uV];
sgn = [waves.sign];
pos = amp(sgn > 0);
neg = amp(sgn < 0 & ~strcmp({waves.name}, 'Q'));
if ~isempty(pos), r = max(pos); end
if ~isempty(neg), s = min(neg); end
end
