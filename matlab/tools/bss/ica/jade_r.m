function B = jade_r(varargin)
% jade_r - Blind separation of real signals with JADE (joint approximate diagonalization of eigenmatrices).
%   Estimates a separating matrix B such that the rows of S = B*X are as
%   statistically independent as possible (the real-valued JADE of
%   J.-F. Cardoso). This function is the OSET entry point of the port of
%   jadeR, which is kept with the terms of the JADE package (see
%   third_party/README.md) in third_party/jade/oset-port/ as the MATLAB package
%   oset_jade (added to the path by setup_oset); it holds no JADE code and
%   calls oset_jade.jade_r with the same arguments. The method is described
%   there: help oset_jade.jade_r.
%
% Syntax:
%   B = jade_r(X)
%   B = jade_r(X, m)
%
% Inputs:
%   X: (n x T) real data matrix, n sensors (channels) by T samples (any
%       amplitude unit, the same for all channels).
%   m: number of sources to extract (default n); m must not exceed n.
%
% Outputs:
%   B: (m x n) separating matrix (inverse units of X); S = B*X are the
%       estimated sources, dimensionless with unit variance, sorted by decreasing norm of the columns of the mixing
%       matrix pinv(B); the first column of B is non-negative.
%
% Notes:
%   - m > n raises the error 'jade_r:sources'.
%   - OSET:missingDependency when oset_jade is not on the path (run
%     setup_oset from a clone of the repository).
%
% Example:
%   T = 5000; t = 0 : T-1; rng(1);
%   s = [mod(t, 97) / 97 - 0.5; rand(1, T) - 0.5];
%   x = [1 0.5; 0.3 1] * s;
%   B = jade_r(x);          % x: channels x samples
%   y = B * x;              % separated (unit-variance) sources
%
% References:
%   J.-F. Cardoso and A. Souloumiac, "Blind beamforming for non Gaussian
%   signals," IEE Proceedings-F, vol. 140, no. 6, pp. 362-370, 1993,
%   doi:10.1049/ip-f-2.1993.0054.
%   J.-F. Cardoso, "High-order contrasts for independent component
%   analysis," Neural Computation, vol. 11, no. 1, pp. 157-192, 1999,
%   doi:10.1162/089976699300016863.
%
% Revision History:
%   2026: the JADE port moved to third_party/jade/oset-port/ (package
%       oset_jade, kept with its own terms); this function calls it
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(which('oset_jade.jade_r'))
    error('OSET:missingDependency', ['jade_r needs the JADE port (MATLAB package oset_jade), kept in ' ...
        'third_party/jade/oset-port of the OSET repository, which is not on the path: run setup_oset from a ' ...
        'clone of the repository, or add third_party/jade/oset-port/matlab to the path with addpath.']);
end
B = oset_jade.jade_r(varargin{:});
end
