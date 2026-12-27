function similarity = similarity_sync_avg_cov(x1, x2, fs, event_width, peak_indexes1, peak_indexes2, f0, num_rounds, kappa, reg)
% similarity_sync_avg_cov - Similarity of the channels of two signals, from the covariances of their stacked events.
%
%   The events (e.g. the heart beats) of each channel are stacked in windows
%   of event_width samples, and the covariance matrix of the window samples
%   over the events is estimated: it describes the deviations of the events
%   from their average (the beat-to-beat variations and the noise), whatever
%   the sign of the channel. The average event itself is subtracted: its
%   shape is not compared. Two channels, with covariances C_i and C_j, are
%   compared by the squared affine-invariant (Riemannian) distance of the
%   covariances, per window sample,
%
%       delta(i, j) = mean(log(lambda_k)^2),
%
%   with lambda_k the generalized eigenvalues of the pair (C_i, C_j); it is
%   zero for equal covariances and is mapped to the similarity
%   exp(-delta / epsilon), with epsilon = kappa median(delta) over all the
%   channel pairs. The function is used to match the components of two
%   source separation runs (e.g. the fetal ECG components extracted from two
%   segments, or by two algorithms), whose order, sign and scale are
%   arbitrary.
%
% Syntax:
%   similarity = similarity_sync_avg_cov(x1, x2, fs, event_width, peak_indexes1, peak_indexes2)
%   similarity = similarity_sync_avg_cov(x1, x2, fs, event_width, [], [], f0)
%   similarity = similarity_sync_avg_cov(x1, x2, fs, event_width, peak_indexes1, peak_indexes2, f0, num_rounds, kappa, reg)
%
% Inputs:
%   x1, x2: Multichannel signals (N1 x samples and N2 x samples; any units,
%       each channel is standardized). A vector (row or column) is one
%       channel. The two signals may have different lengths.
%   fs: Sampling frequency (Hz); used only with f0, for the peak detection.
%   event_width: Event window (samples; an even value is increased by one).
%   peak_indexes1, peak_indexes2 (optional): Event indexes of x1 and of x2
%       (1-based), the same for all the channels of a signal. Default ([]):
%       the peaks of each channel are detected by peak_det_local_search,
%       which needs f0.
%   f0 (optional): Approximate event rate (Hz; e.g. the heart rate in Hz),
%       required when one of the event lists is not given.
%   num_rounds (optional): Number of rounds of the peak detection
%       (peak_det_local_search). Default 3.
%   kappa (optional): Scale of the distance-to-similarity map, in medians of
%       the distances (unitless, > 0): a pair at the median distance has the
%       similarity exp(-1 / kappa). Default 1.
%   reg (optional): Diagonal loading of the covariances, relative to their
%       mean eigenvalue (unitless, > 0). With fewer events than window
%       samples the covariances are singular and their generalized
%       eigenvalues do not exist without it. Default 1e-3.
%
% Outputs:
%   similarity: Similarities (N1 x N2; unitless, in [0, 1]); 1 for equal
%       covariances.
%
% Notes:
%   - The similarity is relative to the median distance of the compared
%     set, so that its values are not comparable between two calls with
%     different channels; a single pair of different channels always gives
%     exp(-1 / kappa). When the median distance is zero up to round-off (at
%     least half of the pairs have equal covariances), the similarities are
%     the limit of the map for a scale of zero: 1 for the pairs at zero
%     distance and 0 for the others.
%   - Two components are matched by the way their events vary from beat to
%     beat (for example the amplitude of a waveform that changes with the
%     respiration), and two different waveforms with similar deviations are
%     not told apart. Channels without repeating events (noise-like
%     components), or with only a few events, are matched less reliably than
%     by similarity_autocorr_spectral.
%   - Errors: 'similarity_sync_avg_cov:f0' (f0 missing while an event list
%     is not given), 'similarity_sync_avg_cov:constant' (a constant
%     channel), 'similarity_sync_avg_cov:events' (a channel with fewer than
%     two events), 'similarity_sync_avg_cov:identical' (the events of a
%     channel are identical: their covariance is zero, up to the rounding of
%     the samples, and has no distance to another one),
%     'similarity_sync_avg_cov:scale' (kappa or reg not positive).
%   - The Python similarity_sync_avg_cov gives the same results (with
%     0-based event indexes).
%
% Example:
%   sim = similarity_sync_avg_cov(y1, y2, fs, 71, peaks, peaks);
%
% References:
%   X. Pennec, P. Fillard, and N. Ayache, "A Riemannian framework for tensor
%   computing," International Journal of Computer Vision, vol. 66, no. 1,
%   pp. 41-66, 2006, doi:10.1007/s11263-005-3222-z (affine-invariant
%   distance of covariance matrices).
%
% Revision History:
%   2026 (v5.1.0): First version.
%   2026 (v5.1.1): A zero median distance gives 1 for the pairs at zero
%       distance and 0 for the others (all were 1); identical events are an
%       error. Help: the covariance describes the deviations from the
%       average event.
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 5, peak_indexes1 = []; end
if nargin < 6, peak_indexes2 = []; end
if nargin < 7, f0 = []; end
if nargin < 8 || isempty(num_rounds), num_rounds = 3; end
if nargin < 9 || isempty(kappa), kappa = 1; end
if nargin < 10 || isempty(reg), reg = 1e-3; end
if isempty(f0) && (isempty(peak_indexes1) || isempty(peak_indexes2))
    error('similarity_sync_avg_cov:f0', 'f0 is required when the event indexes of a signal are not given.');
end
if ~(kappa > 0) || ~(reg > 0)
    error('similarity_sync_avg_cov:scale', 'kappa and reg must be positive.');
end
event_width = 2 * floor(double(event_width) / 2) + 1; % odd, as event_stacker requires

c1 = covariances(x1, peak_indexes1, fs, event_width, f0, num_rounds, reg);
c2 = covariances(x2, peak_indexes2, fs, event_width, f0, num_rounds, reg);

% Zero for equal covariances, and invariant to a common linear transform of the window samples
delta = zeros(numel(c1), numel(c2));
for i = 1 : numel(c1)
    for j = 1 : numel(c2)
        lam = eig(c1{i}, c2{j}, 'chol');
        delta(i, j) = mean(log(lam) .^ 2);
    end
end

% The median distance is the scale of the exponential map, so that the map adapts to the data. The rounding of delta
% is the square of that of the eigenvalues: eps times the size and the condition number of the loaded covariances (at
% most event_width / reg + 1)
scale = median(delta(:));
zero = (event_width * eps * (event_width / reg + 1)) ^ 2;
if scale <= zero
    similarity = double(delta <= zero); % limit of the map for a scale of zero
else
    similarity = exp(-delta / (kappa * scale));
end
end

function out = covariances(x, peaks, fs, event_width, f0, num_rounds, reg)
x = double(x);
if isvector(x)
    x = x(:)'; % a vector is one channel
end
sd = std(x, 0, 2);
if any(sd == 0)
    error('similarity_sync_avg_cov:constant', 'A channel is constant: it has no events to compare.');
end

% Source components have an arbitrary scale: unit variance. rounding is that of the samples, in this scale
rounding = eps * max(abs(x), [], 2) ./ sd;
x = (x - mean(x, 2)) ./ sd;
out = cell(1, size(x, 1));
for ch = 1 : size(x, 1)
    if isempty(peaks)
        [~, indexes] = peak_det_local_search(x(ch, :), f0 / fs, [], num_rounds);
    else
        indexes = double(peaks(:)');
    end
    if numel(indexes) < 2
        error('similarity_sync_avg_cov:events', ...
            'A channel has fewer than two events: no covariance can be estimated.');
    end

    % Covariance between the samples of the event window, over the events
    events = event_stacker(x(ch, :), indexes, event_width);
    c = cov(events);
    power = trace(c) / event_width; % mean variance over the events
    if power <= (numel(indexes) * rounding(ch)) ^ 2 % rounding of a sum over the events
        error('similarity_sync_avg_cov:identical', ...
            'The events of a channel are identical: their covariance is zero and cannot be compared.');
    end

    % Diagonal loading, for the generalized eigenvalues to exist
    c = c + reg * power * eye(event_width);
    out{ch} = (c + c') / 2;
end
end
