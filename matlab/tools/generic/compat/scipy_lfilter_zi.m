function zi = scipy_lfilter_zi(b, a)
% scipy_lfilter_zi - Steady-state initial conditions of a direct-form II transposed filter (scipy.signal.lfilter_zi).
%
%   The state zi of filter(b, a, x, zi) for which a constant input (unit
%   step) gives a constant output from the first sample, computed as
%   scipy.signal.lfilter_zi does: b and a normalized by a(1) (after dropping
%   leading zeros of a) and padded to the same length n, then
%   zi = (I - companion(a).') \ (b(2:n) - a(2:n) * b(1)).
%   Scale it by x(1) to start a filter on the signal x (as scipy's filtfilt).
%   The equation states that the state is a fixed point of the state update
%   for a unit input: z = A.' z + (b(2:n) - a(2:n) b(1)), with A the
%   companion matrix of a (Gustafsson, 1996).
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls scipy directly).
%
% Syntax:
%   zi = scipy_lfilter_zi(b, a)
%
% Inputs:
%   b: Numerator coefficients (vector).
%   a: Denominator coefficients (vector), not all zero; b and a padded to
%       the same length must have at least 2 coefficients (as scipy).
%
% Outputs:
%   zi: Initial state, a column of max(numel(a), numel(b)) - 1 values (the
%       zi argument of MATLAB's filter).
%
% Example:
%   % Start a 50 Hz notch on an ECG lead (500 Hz) without a step transient
%   ecg = 1 + randn(1, 5000);
%   [b, a] = scipy_iirnotch(50, 30, 500);
%   y = scipy_lfilter(b, a, ecg, scipy_lfilter_zi(b, a) * ecg(1));
%
% References:
%   scipy.signal.lfilter_zi: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.lfilter_zi.html
%   Gustafsson F. Determining the initial states in forward-backward
%   filtering. IEEE Trans Signal Process. 1996;44(4):988-992, doi:10.1109/78.492552.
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

if ~isnumeric(b) || ~isnumeric(a) || ~(isvector(b) || isscalar(b)) || ~(isvector(a) || isscalar(a)) || isempty(b) || isempty(a)
    error('scipy_lfilter_zi:input', 'b and a must be non-empty numeric vectors');
end
% Normalize as scipy: drop leading zeros of a, divide by a(1), pad b and
% a to the same length n.
b = double(b(:).');
a = double(a(:).');
while numel(a) > 1 && a(1) == 0
    a = a(2 : end);
end
if a(1) == 0
    error('scipy_lfilter_zi:a', 'There must be at least one nonzero `a` coefficient.');
end
if a(1) ~= 1
    b = b / a(1);
    a = a / a(1);
end
n = max(numel(a), numel(b));
a = [a, zeros(1, n - numel(a))];
b = [b, zeros(1, n - numel(b))];
if n < 2
    error('scipy_lfilter_zi:length', 'The length of `a` along the last axis must be at least 2.');
end
C = [-a(2 : n); eye(n - 2, n - 1)];          % scipy.linalg.companion(a), a(1) = 1
IminusA = eye(n - 1) - C.';
B = (b(2 : n) - a(2 : n) * b(1)).';
zi = gesv(IminusA, B);
end

function x = gesv(M, x)
% gesv - Solve M x = b as numpy.linalg.solve (LAPACK dgesv) orders the
% operations: LU with partial pivoting (unblocked, column by column), the
% multipliers and the back substitution scaled by the reciprocal of the
% pivot. MATLAB's mldivide may round differently, which matters for the
% ill-conditioned systems of narrow-band filters. M is square, x the
% right-hand side on input and the solution on output.
n = size(M, 1);
% LU factorization in place: pivot, scale the column, update the rest.
for j = 1 : n
    [~, p] = max(abs(M(j : n, j)));
    p = p + j - 1;
    if M(p, j) == 0
        error('scipy_lfilter_zi:singular', 'Singular matrix');
    end
    if p ~= j
        M([j, p], :) = M([p, j], :);
        x([j, p]) = x([p, j]);
    end
    r = 1.0 / M(j, j);
    M(j + 1 : n, j) = M(j + 1 : n, j) * r;
    for k = j + 1 : n
        M(j + 1 : n, k) = M(j + 1 : n, k) - M(j + 1 : n, j) * M(j, k);
    end
end
for k = 1 : n                               % L (unit lower) solve
    x(k + 1 : n) = x(k + 1 : n) - x(k) * M(k + 1 : n, k);
end
for k = n : -1 : 1                          % U solve
    x(k) = x(k) * (1.0 / M(k, k));
    x(1 : k - 1) = x(1 : k - 1) - x(k) * M(1 : k - 1, k);
end
end
