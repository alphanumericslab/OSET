function [x, ok] = detections_12lead_number(v, name)
% detections_12lead_number - A delineation value (or point-struct field) as an optional number, with a validity flag.
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.nan_to_none and is_number); not part of the
%   public API.
%
%   The delineation codes a point known to be absent as [] (Python None) and
%   leaves a point not delineated out of its point struct. This function
%   reads such a value as a number: x is the value as a double (NaN for [] or
%   NaN, the MATLAB form of Python's None, as nan_to_none), and ok tells
%   whether it is a usable number (as is_number: a finite numeric scalar that
%   is not a logical). With a field name, the value is that field of a point
%   struct (as Python's dict.get): a field left out and a field [] both give
%   NaN, false.
%
% Syntax:
%   [x, ok] = detections_12lead_number(v)
%   [x, ok] = detections_12lead_number(pts, name)
%
% Inputs:
%   v: A scalar (numeric or logical) or [] (a point known to be absent)
%   pts: A point struct (or any scalar struct); a non-struct is read as an
%       empty one
%   name: The field name
%
% Outputs:
%   x: double(v), NaN for [] or NaN
%   ok: True for a finite numeric scalar that is not a logical
%
%   Errors: detections_12lead_number:input, for a non-scalar, non-empty v or a
%   value that is not numeric or logical.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A point-struct field: a missing field reads as an absent point.
if nargin == 2
    if isstruct(v) && isscalar(v) && isfield(v, name)
        v = v.(name);
    else
        v = [];
    end
end
% An absent point is not a number.
if isempty(v) && (isnumeric(v) || islogical(v))
    x = NaN;
    ok = false;
    return
end
if ~(isnumeric(v) || islogical(v)) || ~isscalar(v)
    error('detections_12lead_number:input', 'not a number: a numeric or logical scalar, or [], is expected');
end
% A logical is a flag, not a measurement, so it is not a usable number.
x = double(v);
ok = isnumeric(v) && isfinite(x);
end
