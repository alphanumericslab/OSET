function k = keep_flags(keep, n, fname)
% keep_flags - One logical per beat from keep (all true for []); an error when keep does not have n items.
%
%   _rhythm_common.keep_flags of the Python version. The flags select the
%   beats whose intervals count (e.g. the normal beats); the callers use an
%   interval only when both of its beats are kept.
%
% Syntax:
%   k = keep_flags(keep, n, fname)
%
% Inputs:
%   keep: Flags per beat (logical or numeric; a nonzero value, NaN included,
%       is true as in Python bool), or [] (all true).
%   n: Number of beats.
%   fname: Name of the calling function (the error identifier is fname:keep).
%
% Outputs:
%   k: 1 x n logical row vector.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(keep) % [] stands for Python None
    k = true(1, n);
    return
end
keep = reshape(keep, 1, []);
if numel(keep) ~= n
    error([fname ':keep'], 'keep has %d items for %d beats', numel(keep), n);
end
k = keep ~= 0; % Python bool(): NaN is true
end
