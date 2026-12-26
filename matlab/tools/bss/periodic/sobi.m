function [y, W, A] = sobi(varargin)
% sobi - Blind separation of temporally colored sources by SOBI (second-order blind identification).
%   Separates mutually uncorrelated sources with different autocorrelations,
%   Gaussian sources included, by whitening and joint diagonalization of the
%   symmetrized covariances at the lags 1..n_lags (Jacobi rotations). SOBI
%   extends amuse, which uses a single lag and fails when two sources have
%   the same autocorrelation at that lag. This function is the OSET entry
%   point of an independent implementation of SOBI, the method of
%   A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso and E. Moulines, which is
%   kept with its own terms (see third_party/README.md) in
%   third_party/sobi/oset-port/ as the MATLAB package oset_sobi (added to
%   the path by setup_oset); it holds no SOBI code and calls oset_sobi.sobi
%   with the same arguments. The method is described there:
%   help oset_sobi.sobi.
%
% Syntax:
%   [y, W, A] = sobi(x)
%   [y, W, A] = sobi(x, n_lags, max_sweeps, tol)
%
% Inputs:
%   x: Observations (channels x samples; any units, the same for all the
%       channels). The channel means are removed.
%   n_lags (optional): Number of lags (samples): the lags 1..n_lags are
%       used; 1 <= n_lags < samples. Default 10.
%   max_sweeps (optional): Maximum number of Jacobi sweeps over all the
%       channel pairs (>= 1). Default 100.
%   tol (optional): Rotations whose sine is below tol (unitless) are
%       skipped; the iteration stops after a sweep without a rotation.
%       Default 1e-10.
%
% Outputs:
%   y: Components (channels x samples; unitless, unit variance),
%       y = W (x - mean(x, 2)), ranked by decreasing mean autocorrelation
%       over the lags 1..n_lags (the slowest components first).
%   W: Separating matrix (channels x channels; inverse units of x), one
%       separating vector per row; the entry of largest magnitude of each
%       row is positive.
%   A: Mixing matrix (channels x channels; units of x), the inverse of W;
%       its columns are the spatial maps of the components.
%
% Notes:
%   - Errors of oset_sobi.sobi: 'sobi:input' (x is not a matrix with at
%     least two samples), 'sobi:n_lags', 'sobi:max_sweeps' (out of range),
%     'sobi:rank' (linearly dependent channels: reduce the dimension first,
%     e.g. by principal component analysis).
%   - OSET:missingDependency when oset_sobi is not on the path (run
%     setup_oset from a clone of the repository).
%   - The Python sobi gives the same results.
%
% Example:
%   % Three autoregressive sources mixed on three channels
%   s = [filter(1, [1, -0.95], randn(1, 20000)); filter(1, [1, -0.5], randn(1, 20000)); ...
%       filter(1, [1, 0.6], randn(1, 20000))];
%   [y, W, A] = sobi(randn(3) * s);
%
% References:
%   A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso, and E. Moulines, "A blind
%   source separation technique using second-order statistics," IEEE
%   Transactions on Signal Processing, vol. 45, no. 2, pp. 434-444, 1997,
%   doi:10.1109/78.554307.
%
%   J.-F. Cardoso and A. Souloumiac, "Jacobi angles for simultaneous
%   diagonalization," SIAM Journal on Matrix Analysis and Applications,
%   vol. 17, no. 1, pp. 161-164, 1996, doi:10.1137/S0895479893259546.
%
% Revision History:
%   2026 (v5.1.0): First version.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(which('oset_sobi.sobi'))
    error('OSET:missingDependency', ['sobi needs the SOBI implementation (MATLAB package oset_sobi), kept in ' ...
        'third_party/sobi/oset-port of the OSET repository, which is not on the path: run setup_oset from a ' ...
        'clone of the repository, or add third_party/sobi/oset-port/matlab to the path with addpath.']);
end
[y, W, A] = oset_sobi.sobi(varargin{:});
end
