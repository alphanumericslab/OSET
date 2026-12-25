function varargout = broadcast_rows(fname, varargin)
% broadcast_rows - Inputs as doubles, vectors as rows, expanded to one common size.
%
%   Private helper of qt_correction, ecg_wave_timing and ecg_wave_point (the numpy
%   broadcasting of their Python versions). When every non-scalar input is a vector and all
%   have one length, they are read element by element whatever their orientation, and the
%   output is a row vector (a Python 1-D array). Otherwise the inputs keep their shape and
%   are expanded to their common size (implicit expansion: a column against a row gives a
%   matrix, as a NumPy (n, 1) array against an (m,) array). Sizes that cannot be expanded
%   raise <fname>:shape.
%
% Syntax:
%   [a, b, ...] = broadcast_rows(fname, a, b, ...)
%
% Inputs:
%   fname: Name of the calling function, for the error identifier.
%   a, b, ...: Numeric arrays.
%
% Outputs:
%   a, b, ...: The inputs as doubles of the common size.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

n = numel(varargin);
vals = cellfun(@double, varargin, 'UniformOutput', false);
% Vectors of one length (any orientation, with or without scalars): element by element, as row vectors.
nonscalar = vals(cellfun(@(v) ~isscalar(v), vals));
if ~isempty(nonscalar) && all(cellfun(@isvector, nonscalar)) && isscalar(unique(cellfun(@numel, nonscalar)))
    for k = 1 : n
        if isvector(vals{k})
            vals{k} = reshape(vals{k}, 1, []);
        end
    end
end
% Common size by implicit expansion: adding zeros of every input's size fails for incompatible sizes.
zero = 0;
for k = 1 : n
    try
        zero = zero + zeros(size(vals{k}));
    catch
        error([fname ':shape'], 'the inputs cannot be broadcast to one shape');
    end
end
% Each input expanded to the common size.
varargout = cell(1, n);
for k = 1 : n
    varargout{k} = vals{k} + zero;
end
end
