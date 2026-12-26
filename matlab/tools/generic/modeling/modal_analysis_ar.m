function modes = modal_analysis_ar(x, fs, order, wlen, step, method, n_surrogates, surrogate_percentile)
% modal_analysis_ar - Damped oscillatory modes of a signal, from autoregressive (AR) models in a sliding window.
%
%   An AR model of order p,
%
%       x(k) = a_1 x(k-1) + ... + a_p x(k-p) + e(k),
%
%   is fitted in every window, and its transfer function 1/A(z) is expanded
%   in partial fractions. Each pair of complex conjugate poles
%   r exp(+-1j a) is a damped sinusoid of frequency a fs / (2 pi) Hz and
%   each real pole is an exponential decay; both decay with the time
%   constant -1 / (fs log(r)) s. The power of a mode is that of its part of
%   the impulse response, driven by the residual e. The shares of the modes
%   in the total modal power show whether one oscillation dominates the
%   signal, for example the respiratory (about 0.25 Hz) or the Mayer (about
%   0.1 Hz) waves of a heart rate series. An AR fit gives p poles for any
%   input, noise included, so the dominance should be compared with that of
%   surrogates: copies of the signal with randomly permuted samples, which
%   keep its amplitude distribution and have no dynamics (white-noise null
%   hypothesis).
%
% Syntax:
%   modes = modal_analysis_ar(x, fs)
%   modes = modal_analysis_ar(x, fs, order, wlen, step, method, n_surrogates, surrogate_percentile)
%
% Inputs:
%   x: Signal: a vector in any orientation and any units, zero-mean (or
%       detrended), without NaN.
%   fs: Sampling frequency (Hz). For a beat-indexed series (e.g. RR
%       intervals), the mean number of beats per second, which gives
%       approximate frequencies in Hz, or 1 for frequencies in cycles per
%       beat.
%   order (optional): AR order p (>= 1). Default 7. The poles of a white
%       noise are spread about fs / order apart in frequency.
%   wlen (optional): Number of predicted samples per window (samples): the
%       window holds wlen + order samples. Default 60; at least 5 times the
%       order is recommended.
%   step (optional): Shift between consecutive windows (samples), >= 1.
%       Default 1.
%   method (optional): AR estimator: 'burg' (default; Burg's method, whose
%       poles are always inside the unit circle) or 'ls' (least squares of
%       the forward prediction error).
%   n_surrogates (optional): Number of surrogates. Default 0: none.
%   surrogate_percentile (optional): Percentile (0 to 100) of the dominance
%       of the surrogate windows returned as dominance_threshold.
%       Default 99.
%
% Outputs:
%   modes: Struct. Fields of size order x windows, with one row per pole
%       (the poles of each window are sorted by increasing angle) and NaN
%       except in the row of one pole per decaying mode (the pole of
%       positive angle of a conjugate pair, or the real pole):
%         freq: damped frequency (Hz); 0 for a positive real pole, fs/2 for
%             a negative one.
%         tau: decay time constant (s).
%         damping: damping ratio (unitless, 0 to 1).
%         amp: amplitude of the mode in the impulse response, times the
%             residual standard deviation (units of x).
%         share: fraction of the total modal power (unitless; the shares of
%             a window sum to 1).
%       poles: all the poles (complex, order x windows; NaN where no model
%       was fitted: a constant window, or a model of lower order). Per
%       window (1 x windows row vectors): dominance (the largest share),
%       n_effective (effective number of modes, 1 / sum(share^2): 1 for a
%       single mode, the number of modes for equal shares), dominant_freq
%       (frequency of the mode of largest share, Hz) and last (index of the
%       last sample of the window, 1-based). dominance_threshold: the
%       surrogate_percentile-th percentile of the dominance of the
%       surrogates (scalar, linear interpolation between the order
%       statistics, as numpy.percentile; NaN without surrogates).
%
% Requirements:
%   Signal Processing Toolbox, optional (arburg): with the default method 'burg'
%
% Notes:
%   - The estimate describes the middle of its window: subtract
%     (wlen + order - 1) / 2 samples from last for a time axis without delay.
%   - The power shares neglect the cross terms between the modes, and are
%     not reliable for nearly equal poles (the partial fractions assume
%     distinct poles). Modes on or outside the unit circle (possible with
%     method 'ls') have no power: their rows stay NaN.
%   - The surrogates are drawn with rand (the permutation that sorts
%     rand(1, N)): call rng beforehand for a reproducible threshold. The
%     Python modal_analysis_ar gives the same results (a dict with the same
%     keys, 0-based last), and the same threshold after the same rng seed.
%   - 'burg' uses arburg (Signal Processing Toolbox).
%   - Errors: 'modal_analysis_ar:method', 'modal_analysis_ar:arguments'
%     (an order, wlen, step or n_surrogates that is not an integer in its
%     range), 'modal_analysis_ar:length' (a signal shorter than one window,
%     wlen + order samples).
%
% Example:
%   % A noise-driven resonance at 0.25 Hz, sampled at 4 Hz
%   x = filter(1, [1, -2 * 0.97 * cos(2 * pi * 0.25 / 4), 0.97 ^ 2], randn(1, 3000));
%   modes = modal_analysis_ar(x, 4, 4, 200, 20);
%   median(modes.dominant_freq, 'omitnan')   % about 0.25
%
% References:
%   S. L. Marple, Digital Spectral Analysis with Applications. Englewood
%   Cliffs, NJ: Prentice-Hall, 1987 (AR models, Burg's method, poles and
%   damped sinusoids).
%
%   J. Theiler, S. Eubank, A. Longtin, B. Galdrikian, and J. D. Farmer,
%   "Testing for nonlinearity in time series: the method of surrogate
%   data," Physica D, vol. 58, no. 1-4, pp. 77-94, 1992,
%   doi:10.1016/0167-2789(92)90102-S.
%
% Revision History:
%   2026 (v5.1.0): First version.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(order), order = 7; end
if nargin < 4 || isempty(wlen), wlen = 60; end
if nargin < 5 || isempty(step), step = 1; end
if nargin < 6 || isempty(method), method = 'burg'; end
if nargin < 7 || isempty(n_surrogates), n_surrogates = 0; end
if nargin < 8 || isempty(surrogate_percentile), surrogate_percentile = 99; end
x = double(x(:)');
if ~((ischar(method) || isstring(method)) && any(strcmp(method, {'burg', 'ls'})))
    error('modal_analysis_ar:method', 'method must be ''burg'' or ''ls''.');
end
method = char(method);
is_integer = @(v, lowest) isnumeric(v) && isscalar(v) && isreal(v) && v == round(v) && v >= lowest;
if ~is_integer(order, 1) || ~is_integer(wlen, 1) || ~is_integer(step, 1) || ~is_integer(n_surrogates, 0)
    error('modal_analysis_ar:arguments', ...
        'order, wlen and step must be positive integers, and n_surrogates a nonnegative integer.');
end
order = double(order); wlen = double(wlen); step = double(step);
if numel(x) < wlen + order
    error('modal_analysis_ar:length', ...
        'The signal (%d samples) is shorter than one window (wlen + order = %d samples).', numel(x), wlen + order);
end

modes = analyze(x, fs, order, wlen, step, method);

% Shuffling keeps the amplitude distribution and destroys the dynamics
null = [];
for s = 1 : n_surrogates
    [~, shuffle] = sort(rand(1, numel(x)));
    surrogate = analyze(x(shuffle), fs, order, wlen, step, method);
    null = [null, surrogate.dominance]; %#ok<AGROW>
end
null = null(isfinite(null));
modes.dominance_threshold = NaN;
if ~isempty(null)
    modes.dominance_threshold = np_percentile(null, surrogate_percentile);
end
end

function out = analyze(sig, fs, order, wlen, step, method)
% Modes of every window of sig
last = wlen + order : step : numel(sig);
nw = numel(last);
out = struct('freq', nan(order, nw), 'tau', nan(order, nw), 'damping', nan(order, nw), 'amp', nan(order, nw), ...
    'share', nan(order, nw), 'poles', complex(nan(order, nw), nan(order, nw)), 'last', last);
for w = 1 : nw
    k = last(w);
    seg = sig(k - wlen - order + 1 : k);
    if max(seg) == min(seg)
        continue % constant window: no dynamics
    end

    % Poles of the AR model: roots of z^p - a_1 z^(p-1) - ... - a_p
    [a, sigma] = fit_ar(seg, order, method);
    pol = complex(roots([1; -a])); % complex: log of a negative real pole
    if numel(pol) ~= order || any(pol == 0) || ~all(isfinite(pol))
        continue % a zero coefficient a_p lowers the order: no p modes
    end
    [~, by_angle] = sort(angle(pol));
    pol = pol(by_angle);
    d = pol - pol.' + eye(order); % 1 on the diagonal: the product skips j = i

    % Partial fractions of 1/A(z): amplitude of each mode in the impulse response
    residue = pol .^ (order - 1) ./ prod(d, 2);

    % Continuous-time poles s = fs log(z): decay rate and angular frequency
    r = abs(pol);
    s = log(pol) * fs;
    pair = abs(imag(pol)) > 1e-8 * max(1, max(r)); % complex pole, above the round-off of the roots
    rep = ~pair | imag(pol) > 0; % one row per physical mode
    amp = abs(residue) * sigma .* (1 + pair);

    % Sum over n of amp^2 r^(2n), halved for a sinusoid (mean of cos^2)
    power = (1 - 0.5 * pair) .* amp .^ 2 ./ (1 - r .^ 2);
    use = rep & r < 1 & isfinite(power); % a growing mode has no power or decay time
    out.poles(:, w) = pol;
    freq = abs(imag(s)) / (2 * pi); % Hz
    tau = -1 ./ (fs * log(r)); % s
    damping = -real(s) ./ abs(s);
    out.freq(use, w) = freq(use);
    out.tau(use, w) = tau(use);
    out.damping(use, w) = damping(use);
    out.amp(use, w) = amp(use);

    % Share of each mode in the total modal power
    if any(use)
        out.share(use, w) = power(use) / sum(power(use));
    end
end
share = out.share;
share(~isfinite(share)) = 0;
valid = sum(share, 1) > 0;
[largest, row] = max(share, [], 1);
out.dominance = nan(1, nw);
out.dominance(valid) = largest(valid);

% Inverse participation ratio: 1 for a single mode, p for equal shares
out.n_effective = nan(1, nw);
out.n_effective(valid) = 1 ./ sum(share(:, valid) .^ 2, 1);
out.dominant_freq = nan(1, nw);
picked = out.freq(sub2ind([order, nw], row, 1 : nw));
out.dominant_freq(valid) = picked(valid);
end

function [a, sigma] = fit_ar(seg, p, method)
% AR coefficients a of seg(k) = sum_i a(i) seg(k-i) + e(k), and the residual standard deviation
seg = seg(:);
n = numel(seg);

% Linear prediction from the p previous samples
lagged = zeros(n - p, p);
for i = 1 : p
    lagged(:, i) = seg(p - i + 1 : n - i);
end
target = seg(p + 1 : n);
if strcmp(method, 'ls')
    a = pinv(lagged) * target;
else
    c = arburg(seg, p);
    a = -c(2 : end).';
end
e = target - lagged * a;
sigma = sqrt(sum(e .^ 2) / max(numel(target) - p, 1));
end
