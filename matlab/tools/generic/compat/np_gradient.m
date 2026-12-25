function g = np_gradient(f, dim)
% np_gradient - Numerical gradient with numpy.gradient semantics (unit spacing).
%
%   Second-order central differences (f(k+1) - f(k-1)) / 2 inside and
%   first-order one-sided differences at the two ends, as numpy.gradient
%   with unit spacing and edge_order=1. MATLAB's gradient uses the same
%   formulas for vectors; this helper adds numpy's checks (at least 2
%   samples, an error otherwise) and a fixed orientation: a vector is
%   differentiated along its length and returned as a row; a matrix
%   (channels x samples) along dim (default 2, numpy axis=1). The result is
%   the per-sample slope; divide by the sampling period (multiply by fs) to
%   get a derivative in units per second.
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls numpy directly).
%
% Syntax:
%   g = np_gradient(f)
%   g = np_gradient(f, dim)
%
% Inputs:
%   f: Real numeric vector (any orientation) or matrix, at least 2 samples
%       along the differentiation dimension.
%   dim (optional): Dimension of a matrix to differentiate along (1 or 2).
%       Default 2 (samples). Ignored for vectors.
%
% Outputs:
%   g: Gradient (units of f per sample); a row vector for a vector input,
%       else the size of f.
%
% Example:
%   fs = 500;                                   % Hz
%   ecg = sin(2 * pi * 1.2 * (0 : 999) / fs);
%   decg = np_gradient(ecg) * fs;               % slope in units per second
%
% References:
%   numpy.gradient: https://numpy.org/doc/stable/reference/generated/numpy.gradient.html
%
% Revision History:
%   2026: Shared numpy/scipy compatibility helper for the MATLAB ports
%       (ecg-diagnosis project).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~(isnumeric(f) || islogical(f)) || ~isreal(f) || ~ismatrix(f)
    error('np_gradient:input', 'f must be a real numeric vector or matrix');
end
f = double(f);
if isvector(f)
    f = f(:).';
    dim = 2;
elseif nargin < 2 || isempty(dim)
    dim = 2;
end
if ~(isequal(dim, 1) || isequal(dim, 2))
    error('np_gradient:dim', 'dim must be 1 or 2');
end
% Differentiate along the columns by transposing to the row case.
if dim == 1
    g = np_gradient(f.', 2).';
    return
end
n = size(f, 2);
if n < 2
    error('np_gradient:short', 'Shape of array too small to calculate a numerical gradient, at least (edge_order + 1) elements are required.');
end
% Central differences inside, one-sided differences at the two ends.
g = zeros(size(f));
g(:, 2 : n - 1) = (f(:, 3 : n) - f(:, 1 : n - 2)) / 2.0;
g(:, 1) = f(:, 2) - f(:, 1);
g(:, n) = f(:, n) - f(:, n - 1);
end
