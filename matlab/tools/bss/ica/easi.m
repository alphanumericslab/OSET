function [y, B, conv] = easi(x, nsou, lambda, nlintype)
% easi - Adaptive blind source separation with the EASI (equivariant adaptive separation via independence) algorithm.
%
%   Estimates a separation matrix B sample by sample, so that the outputs
%   y(:, t) = B * x(:, t) are white and as independent as possible. No
%   prewhitening is needed: decorrelation and independence are enforced by a
%   single serial (relative-gradient) update applied at every sample,
%
%       G = (y*y' - I) / (1 + lambda*y'*y)
%           + (g(y)*y' - y*g(y)') / (1 + lambda*|g(y)'*y|)
%       B <- B - lambda * G * B
%
%   The symmetric term drives the output covariance toward the identity
%   (whitening); the skew-symmetric term, built from a componentwise
%   nonlinearity g, cancels the higher-order dependence between the outputs.
%   The denominators normalize the step so that large outputs (e.g. artifacts
%   or QRS spikes) cannot make the update diverge. Because the update is
%   multiplied by B on the right, the algorithm is equivariant: its behavior
%   does not depend on the mixing matrix, only on the source distributions.
%
%   The stability of each nonlinearity depends on the source distributions
%   (Cardoso & Laheld, 1996): the cubic g (nlintype = 1) is stable for
%   sub-Gaussian sources; the other options are alternatives kept from the
%   original demo and should be validated on the data at hand. The algorithm is
%   online, so it can track slowly varying mixtures (e.g. multichannel ECG with
%   changing electrode contact) and converges after a number of samples that
%   scales with 1/lambda; the input can be repeated to obtain more iterations.
%
% Syntax:
%   [y, B, conv] = easi(x, nsou, lambda, nlintype)
%
% Inputs:
%   x: observed mixtures, (ncap x T) matrix, ncap channels by T samples (any
%       amplitude unit, the same for all channels).
%   nsou: number of sources to extract (scalar, nsou <= ncap).
%   lambda: adaptation step (positive scalar, e.g. 1e-3 to 1e-2). Larger
%       values converge faster but with more misadjustment.
%   nlintype: nonlinearity g applied componentwise (integer 1 to 8; y2 is the
%       outer product y(:, t)*y(:, t)', so diag(y2) = y(:, t).^2):
%             1: g = diag(y2) .* y(:, t)                (y.^3)
%             2: g = y(:, t) .* diag(0.1 * y2) .* diag(y2)   (0.1*y.^5)
%             3: g = y(:, t) .* sqrt(diag(y2))          (y.*|y|)
%             4: g = y(:, t) .* log(diag(y2))           (y.*log(y.^2))
%             5: g = -y(:, t) .* (diag(y2) < 0.9)       (-y for y.^2 < 0.9, else 0)
%             6: g = y(:, t) ./ log(diag(y2))
%             7: g = -y(:, t) ./ sqrt(diag(y2))         (-sign(y))
%             8: g = -y(:, t) ./ diag(y2)               (-1./y)
%
% Outputs:
%   y: separated sources, (nsou x T) matrix; y(:, t) is computed with the
%       separation matrix available at sample t, so the first samples are
%       not yet separated. Dimensionless: the algorithm drives their
%       covariance toward the identity.
%   B: final separation matrix, (nsou x ncap; inverse units of x).
%   conv: spectral norm of the update matrix G at each sample, (1 x T); it
%       decays toward a noise floor as the algorithm converges.
%
% Notes:
%   - B is initialized with randn, so results depend on the random generator
%     state; call rng(seed) beforehand for reproducible runs.
%   - The sources are recovered up to permutation, sign and scale, as in any
%     blind source separation method.
%   - Types 4 and 6 to 8 divide by, or take the logarithm of, y.^2 and give
%     Inf or NaN when an output is exactly zero.
%   - nlintype outside 1 to 8 raises an error (g undefined).
%
% Example:
%   % Separate a square wave and uniform noise (both sub-Gaussian) from two
%   % mixtures; the data are repeated three times to let the update converge.
%   t = 0 : 1999; rng(1);
%   s = [sign(sin(0.05 * t)); 3.4 * (rand(1, 2000) - 0.5)];
%   x = [1 0.6; 0.4 1] * s;
%   [y, B, conv] = easi(repmat(x, 1, 3), 2, 0.005, 1);
%   plot(conv);
%
% References:
%   J.-F. Cardoso and B. H. Laheld, "Equivariant adaptive source separation,"
%   IEEE Transactions on Signal Processing, vol. 44, no. 12, pp. 3017-3030,
%   1996, doi:10.1109/78.553476.
%   B. Laheld and J.-F. Cardoso, "Adaptive source separation without
%   prewhitening," Proc. EUSIPCO'94, pp. 183-186, Edinburgh, Sep. 1994.
%   This code has been adapted from a demo file obtained from:
%   http://bsp.teithe.gr/members/downloads/easidemo/easi_demo.m (no longer
%   online).
%
% Revision History:
%   2019: First release.
%   2023: Added help and renamed from deprecated version EASI().
%   2026: Renamed easi (was easi_source_separation; no alias); the deprecated
%       EASI calls easi. Help expanded.
%   2026 (v5.1.0): The former name easi_source_separation is kept
%       as a deprecated wrapper (matlab/tools/deprecated; version 5.0.0
%       had dropped it).
%   2026 (v5.1.0): Help: the address of the demo file the code was adapted from
%       is marked as no longer online.
%
% Authors:
%   Reza Sameni, 2019-2026 (adapted from the EASI demo cited above)
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

ncap = size(x, 1); % Number of input channels
T = size(x, 2); % Length of the signal
idsou = eye(nsou); % Identity matrix for nsou sources

B = randn(nsou, ncap); % Initialization of the separation matrix
y = zeros(nsou, T); % Initialization of the separated sources
conv = zeros(1, T); % Initialization of the convergence vector

for t = 1:T
    y(:, t) = B * x(:, t); % Separation of sources using the separation matrix
    y2 = y(:, t) * y(:, t)'; % Instantaneous output covariance (outer product)
    
    % Componentwise nonlinearity g(y) that measures higher-order dependence
    switch nlintype
        case 1
            g = diag(y2) .* y(:, t);
        case 2
            g = y(:, t) .* diag(0.1 * y2) .* diag(y2);
        case 3
            g = y(:, t) .* sqrt(diag(y2));
        case 4
            g = y(:, t) .* log(diag(y2));
        case 5
            g = -y(:, t) .* (diag(y2) < 0.9);
        case 6
            g = y(:, t) ./ log(diag(y2));
        case 7
            g = -y(:, t) ./ sqrt(diag(y2));
        case 8
            g = -y(:, t) ./ diag(y2);
    end
    
    % Normalized relative gradient: the symmetric term whitens the outputs,
    % the skew-symmetric term (gy - gy') cancels their higher-order dependence;
    % the denominators bound the step for large outputs.
    gy = g * y(:, t)'; % Outer product g(y) * y'
    G = (y2 - idsou) / (1 + lambda * trace(y2)) + (gy - gy') / (1 + lambda * abs(g' * y(:, t)));
    % Equivariant (right-multiplied) update of the separation matrix
    B = B - lambda * G * B;
    conv(t) = norm(G); % Spectral norm of the update, used as a convergence index
end
