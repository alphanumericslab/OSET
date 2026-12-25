function s = detections_12lead_lead_name(name)
% detections_12lead_lead_name - Standard spelling of an ECG lead name (e.g. 'AVR' -> 'aVR', 'MLII' -> 'II').
%
%   Internal helper of the 12-lead delineation and detectors (MATLAB port of
%   oset.ecg._lead_names.lead_name); not part of the public API.
%
%   A lead name is matched case-insensitively with everything but letters and
%   digits removed, so the spellings of the datasets map to one name:
%   PTB-XL's AVR, AVL, AVF, 'aVR' or 'a-VR', the MIT-BIH monitoring lead
%   'MLII', 'V4r'; the monitoring leads MLI-MLIII, 'lead 1'-'lead 3' and the
%   European (Roman) 'DI'-'DIII' are the limb leads I-III. A name that is not
%   a known lead is kept as given, so non-ECG channels (e.g. 'RESP') pass
%   through unchanged.
%
%   A leading minus sign (ASCII '-' or the Unicode minus char(8722)) marks an
%   inverted lead ('-aVR'): a known lead spelled so raises the error
%   'ecg_lead_name:inverted' instead of losing its sign with the punctuation
%   (the samples are not negated here). Negate the samples and pass 'aVR'.
%   Internal hyphens ('a-VR', 'D-III') are punctuation as before.
%
% Syntax:
%   s = detections_12lead_lead_name(name)
%
% Inputs:
%   name: Lead name (char, string or number), or a cell / string array of them
%
% Outputs:
%   s: The standard spelling (char; one of the standard_leads of
%       detections_12lead_constants, e.g. 'aVR', 'II', 'V4R'), or the name
%       as char when it is not a known lead; a cell array of them (1 x n) for
%       a cell or string array input
%
% Example:
%   detections_12lead_lead_name({'AVF', 'MLII', 'RESP'})   % {'aVF', 'II', 'RESP'}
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

% Lookup table built once: key = lower case without punctuation ('aVR', 'AVR' and 'a-VR' share one key).
persistent canon
if isempty(canon)
    c = detections_12lead_constants();
    canon = containers.Map();
    for i = 1 : numel(c.standard_leads)
        canon(regexprep(lower(c.standard_leads{i}), '[^a-z0-9]', '')) = c.standard_leads{i};
    end
    % other spellings of the limb leads (monitoring leads MLI-MLIII, "lead 1", the Roman "DI"-"DIII")
    alias = {'mlii', 'II'; 'mli', 'I'; 'mliii', 'III'; 'lead1', 'I'; 'lead2', 'II'; 'lead3', 'III'; ...
        'di', 'I'; 'dii', 'II'; 'diii', 'III'};
    for i = 1 : size(alias, 1)
        canon(alias{i, 1}) = alias{i, 2};
    end
end
% A list of names: each one in turn.
if iscell(name) || (isstring(name) && ~isscalar(name))
    name = cellstr(string(name));
    s = cell(1, numel(name));
    for i = 1 : numel(name)
        s{i} = detections_12lead_lead_name(name{i});
    end
    return
end
% One name: its standard spelling, or the name itself when unknown.
s = char(string(name));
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
