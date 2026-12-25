function s = delineate_12lead_lead_name(name)
% delineate_12lead_lead_name - The standard spelling of an ECG lead name (I, II,
%   III, aVR, aVL, aVF, V1-V6, V3R-V5R, V7-V9), or the name itself when it is not
%   a known lead.
%
%   Case and every character other than letters and digits are ignored (PTB-XL
%   spells AVR/AVL/AVF, others MLII, V4r, lead1, DII ...).
%
%   A leading minus sign (ASCII '-' or the Unicode minus char(8722)) marks an
%   inverted lead ('-aVR'): a known lead spelled so raises the error
%   'ecg_lead_name:inverted' instead of losing its sign with the punctuation
%   (the samples are not negated here). Negate the samples and pass 'aVR'.
%   Internal hyphens ('a-VR', 'D-III') are punctuation as before.
%
% Syntax:
%   s = delineate_12lead_lead_name(name)
%
% Inputs:
%   name: Lead name (char or string)
%
% Outputs:
%   s: The standard spelling (char)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026-12-24: A known lead with a leading minus ('-aVR') raises
%       'ecg_lead_name:inverted' instead of silently becoming the
%       uninverted lead (pre-release review, item 02)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Lookup table from the normalised key (lower case, letters and digits only) to the standard spelling, built once:
% the standard leads, then common aliases of the limb leads (modified limb leads MLII, lead1, DII ...).
persistent canon
if isempty(canon)
    standard = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', ...
        'V3R', 'V4R', 'V5R', 'V7', 'V8', 'V9'};
    canon = containers.Map();
    for i = 1 : numel(standard)
        canon(regexprep(lower(standard{i}), '[^a-z0-9]', '')) = standard{i};
    end
    alias = {'mlii', 'II'; 'mli', 'I'; 'mliii', 'III'; 'lead1', 'I'; 'lead2', 'II'; 'lead3', 'III'; ...
        'di', 'I'; 'dii', 'II'; 'diii', 'III'};
    for i = 1 : size(alias, 1)
        canon(alias{i, 1}) = alias{i, 2};
    end
end
% An unknown name is returned as given.
s = char(name);
key = regexprep(lower(s), '[^a-z0-9]', '');
t = strtrim(s);
if ~isempty(t) && any(t(1) == ['-', char(8722)]) && isKey(canon, key)
    error('ecg_lead_name:inverted', ...
        'lead name ''%s'': inverted leads are not supported; negate the samples and pass ''%s''', s, canon(key));
end
if isKey(canon, key)
    s = canon(key);
end
end
