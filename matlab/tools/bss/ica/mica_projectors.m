function [P_tilde, P] = mica_projectors(A)
% mica_projectors - Multidimensional independent component analysis (MICA) projection matrices.
%
%   Given an n x n mixing matrix A, estimated for example by independent
%   component analysis (ICA) of mixtures that follow the model x = A*s,
%   returns the projectors that split x into the sum of its per-component
%   contributions, x = sum_p x_p, with x_p = P_tilde{p} * x = A(:, p)*s(p).
%   Each x_p is the multichannel signal that component p alone would produce
%   on the sensors (e.g. the maternal or fetal ECG part of abdominal
%   recordings), so groups of components can be added to reconstruct a
%   multidimensional subspace, as proposed by Cardoso for MICA.
%
% Syntax:
%   [P_tilde, P] = mica_projectors(A)
%
% Inputs:
%   A: (n x n) estimated mixing matrix of the ICA model (columns are the
%       spatial signatures of the components); e.g. pinv(W) for a separating
%       matrix W.
%
% Outputs:
%   P_tilde: 1 x n cell array of (n x n) oblique projectors; P_tilde{p}*x is
%       the contribution of component p to the observations x.
%   P: 1 x n cell array of (n x n) orthogonal rank-one projectors onto the
%       columns of A, used to build P_tilde.
%
% Method:
%   P{p} = a_p*a_p'/(a_p'*a_p) is the orthogonal projector onto the p-th
%   column a_p of A. Their sum S = sum_p P{p} = A*D*A', with
%   D = diag(1/||a_p||^2), is invertible when A is, and the oblique
%   projectors P_tilde{p} = P{p}*inv(S) satisfy:
%     - P_tilde{p} = a_p*b_p', with b_p' the p-th row of inv(A), so
%       P_tilde{p}*x = a_p*s(p);
%     - sum_p P_tilde{p} = I (the decomposition is complete).
%   S is inverted with pinv for robustness to an ill-conditioned A.
%
% Notes:
%   - A zero column of A gives NaN projectors (division by its zero norm).
%   - The projectors are invariant to the scale and sign of the columns of A,
%     so the ICA scale and sign ambiguities do not affect x_p.
%
% Example:
%   % Per-component contributions of an ICA decomposition of x (n x T)
%   W = jade_r(x);
%   [P_tilde, ~] = mica_projectors(pinv(W));
%   x1 = P_tilde{1} * x;     % contribution of the first component
%
% References:
%   J.-F. Cardoso, "Multidimensional independent component analysis," Proc.
%   IEEE International Conference on Acoustics, Speech and Signal Processing
%   (ICASSP'98), vol. 4, pp. 1941-1944, 1998. doi: 10.1109/ICASSP.1998.681443
%
% Revision History:
%   2023: First release.
%   2026: Moved to bss/ica (same name); help expanded.
%
% Authors:
%   Reza Sameni, 2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

n = size(A, 2); % Number of components (A is square)

P = cell(1, n);
S = zeros(n);   % Sum of the orthogonal projectors

for k = 1 : n
   % Orthogonal projector onto the k-th column of A
   P{k} = A(:, k) * A(:, k)' / (A(:, k)' * A(:, k));
   S = S + P{k};
end

P_tilde = cell(1, n);
S_inv = pinv(S);      % S = A*D*A' is invertible for a non-singular A

for k = 1 : n
    % Oblique projector P{k}*inv(S) = A(:, k)*inv(A)(k, :); these sum to I
    P_tilde{k} = P{k} * S_inv;
end

end
