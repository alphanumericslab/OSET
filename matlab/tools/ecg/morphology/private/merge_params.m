function p = merge_params(defaults, params)
% merge_params - Overlay the fields of a params struct on a struct of defaults.
%
%   The shape functions of tools/ecg/morphology take their tuning values as
%   a struct of overrides; every field of params replaces the default of the
%   same name, and fields absent from params keep their default (the MATLAB
%   counterpart of dict(DEFAULTS, **params) in the Python version). Fields of
%   params that are not in defaults are added as they are.
%
% Syntax:
%   p = merge_params(defaults)
%   p = merge_params(defaults, params)
%
% Inputs:
%   defaults: Struct of default values
%   params: Struct of overrides, or [] for none
%
% Outputs:
%   p: The merged struct
%
%   Errors: merge_params:type when params is neither empty nor a struct.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% No overrides: the defaults as they are.
p = defaults;
if nargin < 2 || isempty(params)
    return
end
if ~isstruct(params)
    error('merge_params:type', 'params must be a struct of overrides');
end
f = fieldnames(params);
for k = 1 : numel(f)
    p.(f{k}) = params.(f{k});
end
end
