function [ok, msg] = compare(actual, expected, o)
% compare - Compare a MATLAB output with its golden value.
%   Floating-point outputs pass when |actual - expected| <= rtol*max|expected| + atol
%   (o.elementwise true: rtol*|expected| + atol, element by element, for outputs that
%   span many decades). 'exact' and 'index' outputs must be identical. 'sign_rows' /
%   'sign_cols' accept a sign flip per row / column (eigenvectors).
%   The size must be that of the golden value (a column does not match a row, and
%   singleton dimensions count), so that the output orientation is part of the reference.
%   Cell arrays ('cell' or 'cell:<kind>': the kind of the elements, 'close' by default)
%   must have the same number of cells. Structures must have the same fields; each field
%   is compared as o.fields says (the "fields" map of the case: field name -> kind, "*"
%   for the others, read by jsondecode as x_), 'close' by default.
%   The same rules are applied to the Python outputs by python/tests/reference.py.
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

ok = true; msg = '';
if strcmp(o.compare, 'skip') || (isempty(expected) && isempty(actual))
    return
end
if iscell(expected)
    kind = 'close'; % 'cell:<kind>': how the elements are compared
    if strncmp(o.compare, 'cell:', 5), kind = o.compare(6 : end); end
    if ~iscell(actual) || numel(actual) ~= numel(expected)
        ok = false; msg = sprintf('%s: %d cells vs %d (or not a cell array)', o.name, numel(actual), numel(expected));
        return
    end
    for k = 1 : numel(expected)
        oo = o; oo.compare = kind; oo.name = sprintf('%s{%d}', o.name, k);
        [ok, msg] = oset_ref.compare(actual{k}, expected{k}, oo);
        if ~ok, return; end
    end
    return
end
if isstruct(expected) && numel(expected) ~= 1 % struct array: element by element
    if ~isstruct(actual) || numel(actual) ~= numel(expected)
        ok = false; msg = sprintf('%s: %d structs vs %d', o.name, numel(actual), numel(expected));
        return
    end
    for k = 1 : numel(expected)
        oo = o; oo.name = sprintf('%s(%d)', o.name, k);
        [ok, msg] = oset_ref.compare(actual(k), expected(k), oo);
        if ~ok, return; end
    end
    return
end
if isstruct(expected)
    fields = fieldnames(expected);
    if ~isstruct(actual) || ~isempty(setxor(fields, fieldnames(actual)))
        ok = false; msg = sprintf('%s: the fields differ from those of the reference (or not a structure)', o.name);
        return
    end
    kinds = struct();
    if isfield(o, 'fields') && isstruct(o.fields), kinds = o.fields; end
    for k = 1 : numel(fields)
        oo = o; oo.name = [o.name '.' fields{k}];
        if isfield(kinds, fields{k})
            oo.compare = kinds.(fields{k});
        elseif isfield(kinds, 'x_') % "*" in the case file: the kind of the fields that are not named
            oo.compare = kinds.x_;
        else
            oo.compare = 'close';
        end
        [ok, msg] = oset_ref.compare(actual.(fields{k}), expected.(fields{k}), oo);
        if ~ok, return; end
    end
    return
end
if strncmp(o.compare, 'cell', 4) % a cell array was expected by the case, the reference is not one
    ok = false; msg = sprintf('%s: the case expects a cell array, the reference is a %s', o.name, class(expected));
    return
end
a = double(actual); e = double(expected);
if ~isequal(size(a), size(e))
    ok = false; msg = sprintf('%s: size %s vs %s', o.name, mat2str(size(a)), mat2str(size(e)));
    return
end
switch o.compare
    case {'exact', 'index'}
        ok = isequaln(a, e);
    case 'close'
        ok = close_enough(a, e, o);
    case 'sign_rows'
        for r = 1 : size(e, 1)
            ok = ok && (close_enough(a(r, :), e(r, :), o) || close_enough(-a(r, :), e(r, :), o));
        end
    case 'sign_cols'
        for r = 1 : size(e, 2)
            ok = ok && (close_enough(a(:, r), e(:, r), o) || close_enough(-a(:, r), e(:, r), o));
        end
    otherwise
        error('oset_ref:compare', 'Unknown comparison %s', o.compare);
end
if ~ok
    d = abs(a - e);
    msg = sprintf('%s (%s): max abs diff %g, max|expected| %g', o.name, o.compare, ...
        max(d(:)), max(abs(e(:))));
end
end

function ok = close_enough(a, e, o)
% |a - e| <= rtol*max|e| + atol over finite values; NaN/Inf must match exactly
fin = isfinite(e);
if ~isequal(isfinite(a), fin) || ~isequaln(a(~fin), e(~fin))
    ok = false;
    return
end
ef = e(fin);
if isfield(o, 'elementwise') && ~isempty(o.elementwise) && o.elementwise
    tol = o.rtol * abs(ef(:)) + o.atol; % relative to each element
else
    tol = o.rtol * max([abs(ef(:)); 0]) + o.atol; % relative to the largest element
end
d = a(fin) - ef;
ok = all(abs(d(:)) <= tol);
end
