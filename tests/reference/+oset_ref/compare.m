function [ok, msg] = compare(actual, expected, o)
% compare - Compare a MATLAB output with its golden value.
%   Floating-point outputs pass when |actual - expected| <= rtol*max|expected| + atol
%   (elementwise). 'exact' and 'index' outputs must be identical. 'sign_rows' /
%   'sign_cols' accept a sign flip per row / column (eigenvectors).
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

ok = true; msg = '';
if strcmp(o.compare, 'skip') || (isempty(expected) && isempty(actual))
    return
end
if iscell(expected)
    for k = 1 : numel(expected)
        oo = o; oo.compare = 'close'; oo.name = sprintf('%s{%d}', o.name, k);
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
    for k = 1 : numel(fields)
        oo = o; oo.compare = 'close'; oo.name = [o.name '.' fields{k}];
        [ok, msg] = oset_ref.compare(actual.(fields{k}), expected.(fields{k}), oo);
        if ~ok, return; end
    end
    return
end
a = double(squeeze(actual)); e = double(squeeze(expected));
if isvector(a), a = a(:); end
if isvector(e), e = e(:); end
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
tol = o.rtol * max([abs(ef(:)); 0]) + o.atol;
d = a(fin) - ef;
ok = all(abs(d(:)) <= tol);
end
