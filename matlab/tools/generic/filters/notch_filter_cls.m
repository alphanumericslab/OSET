function y = notch_filter_cls(x, ff, gamma)
% notch_filter_cls - Constrained least squares (regularized) notch filter for powerline interference.
%
%   A sinusoid s_k of normalized frequency ff satisfies the second-order
%   oscillator equation
%
%       s_{k+1} - 2*cos(2*pi*ff)*s_k + s_{k-1} = 0.
%
%   The recorded signal is modeled as x_k = s_k + n_k, with s_k the
%   powerline interference and n_k the signal of interest. Per channel, the
%   interference is estimated as the record S that stays close to the data
%   while satisfying the oscillator equation as closely as gamma demands:
%
%       S_opt = argmin_S ( gamma*||H*S||^2 + ||X - S||^2 )
%             = (I + gamma*H'*H)^(-1) * X,
%
%   where H is the (N-2) x N Toeplitz matrix of the oscillator equation
%   (rows [1, -2*cos(2*pi*ff), 1]), X the samples x_k and S the samples s_k.
%   The output is y = x - S_opt. Away from the record edges this is a
%   zero-phase notch filter with frequency response
%
%       G(f) = 4*gamma*(cos(2*pi*f) - cos(2*pi*ff))^2 / (1 + 4*gamma*(cos(2*pi*f) - cos(2*pi*ff))^2),
%
%   which is zero at ff and 1/2 (-6 dB) where |cos(2*pi*f) - cos(2*pi*ff)|
%   = 1/(2*sqrt(gamma)): a larger gamma enforces the oscillator model more and
%   gives a narrower notch. Near the edges the solution adapts to the shorter
%   data support (the filter is time varying), with no startup transient.
%   This is the batch (least squares) counterpart of the Kalman notch filter
%   of the references.
%
% Syntax:
%   y = notch_filter_cls(x, ff, gamma)
%
% Inputs:
%   x: Input signal, vector or matrix (channels x samples; N samples,
%       N >= 3). A vector in any orientation is one channel, and the
%       output has the orientation of the input. Any amplitude unit.
%   ff: Powerline (mains) frequency divided by the sampling frequency.
%   gamma: Regularization factor (positive scalar, dimensionless), the weight of the
%       oscillator constraint; it sets the notch width (see above).
%
% Outputs:
%   y: Denoised signal after powerline cancellation, same size as x. Units of x.
%
% Notes:
%   Due to the N x N linear system solved, this method is only
%   computationally efficient for relatively short signals. Consider using
%   the Kalman notch filters in OSET or a conventional IIR notch filter for
%   long records.
%
% Example:
%   % Remove 50 Hz interference from a 10 s ECG segment sampled at fs = 500 Hz
%   y = notch_filter_cls(ecg, 50/500, 1e4);
%
% References:
%   R. Sameni, "A linear Kalman notch filter for power-line interference
%       cancellation," in Proc. 16th CSI International Symposium on
%       Artificial Intelligence and Signal Processing (AISP 2012), IEEE,
%       2012. https://doi.org/10.1109/aisp.2012.6313817
%   R. Sameni, "Online filtering using piecewise smoothness priors:
%       Application to normal and abnormal electrocardiogram denoising,"
%       Signal Processing, vol. 133, pp. 52-63, 2017.
%       https://doi.org/10.1016/j.sigpro.2016.10.019
%
% Revision History:
%   2024: First release.
%   2026: The diagnostic SVD of H and the per-sample filter response plot
%       are kept as commented-out blocks (options in Python).
%   2026 (v5.1.0): A column vector is one channel, processed along its
%       length and returned as a column (it stopped with a dimension error).
%
% Authors:
%   Reza Sameni, 2024-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A vector in any orientation is one channel: a column is processed along its length and returned
% as a column
col_in = iscolumn(x) && ~isscalar(x);
if col_in, x = x.'; end

N = size(x, 2); % the signal length in time

% Oscillator equation in Toeplitz form: (H*s)_k = s_k - 2*cos(2*pi*ff)*s_{k+1} + s_{k+2}
H = toeplitz([1 ; zeros(N-3, 1)], [1, -2*cos(2*pi*ff), 1, zeros(1, N-3)]);
% Variant (not used): the oscillator equation times a first-order factor with a root at alpha
% alpha = 1e-3;
% H = toeplitz([1 ; zeros(N-4, 1)], [1, -(alpha + 2*cos(2*pi*ff)), 1 + 2*alpha*cos(2*pi*ff), -alpha, zeros(1, N-4)]);

% Interference estimate (I + gamma*H'*H)^-1 * x per channel, subtracted from the data
y = x - ((eye(N) + gamma*(H'*H)) \ x')';
if col_in, y = y.'; end

% Diagnostic (not run): SVD of H; s are the eigenvalues of H'*H
%{
[U, S, V] = svd(H);
s = diag(S'*S);
%}

% Diagnostic (not run): rows of (I + gamma*H'*H)^-1, the filter response at each sample
%{
if 0 % visualize the per-sample time-varient filter response
    A = inv(eye(N) + gamma*(H'*H));
    B = zeros(size(A));
    % A = eye(size(A, 1)) - A;
    for kk = 1 : size(A, 1)
        B(kk, :) = circshift(A(kk, :), size(A, 1)/2 -kk);
    end

    figure
    plot(B');
    grid
end
%}

end
