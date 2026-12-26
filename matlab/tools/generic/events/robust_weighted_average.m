function [mn, vr_mn, varargout] = robust_weighted_average(x, nan_flag)
% robust_weighted_average - Robust weighted averaging of the ensembles of an event-related signal.
%
%   Estimates the common waveform of N noisy, time-aligned ensembles of an
%   event-related signal (heartbeats stacked by event_stacker, trials of an
%   evoked potential) when the noise power varies from one ensemble to
%   another. The model is x_k(t) = s(t) + v_k(t), with v_k zero-mean noise
%   of ensemble-dependent variance s_k^2. Weighting each ensemble by the
%   inverse of its noise variance,
%
%       s_hat(t) = sum_k w_k x_k(t),   w_k = (1/s_k^2) / sum_j (1/s_j^2),
%
%   gives, for known variances, the minimum-variance linear unbiased
%   estimate of s (the maximum likelihood estimate for white Gaussian
%   noise): noisy or artefacted ensembles are down-weighted instead of
%   degrading the average. The noise variances are estimated in one pass,
%   as the residual variance over time of each ensemble around an initial
%   estimate of s:
%   - mn uses the plain mean of the ensembles as initial estimate;
%   - md uses the plain median of the ensembles, which is less affected by
%     outlying ensembles, so the residual variances (and the weights) are
%     more robust. md is a weighted average, not a median; the name refers
%     to its initialization.
%   The best beat is the single ensemble with the smallest residual
%   variance around the plain median: an actual ensemble, free of the
%   smoothing introduced by averaging.
%
% Syntax:
%   [mn, vr_mn] = robust_weighted_average(x)
%   [mn, vr_mn, md, vr_md, best_beat, vr_best_beat, best_beat_index] = robust_weighted_average(x)
%   [...] = robust_weighted_average(x, nan_flag)
%
% Inputs:
%   x: N x T matrix of N time-aligned ensembles (rows) of length T. Any amplitude unit.
%   nan_flag (optional): treatment of NaN samples in x. 'includenan'
%       (default): a NaN propagates (see Notes). 'omitnan': NaN samples are
%       missing data (e.g. beats stacked near the record edges or across
%       gaps); see Notes. [] takes the default.
%
% Outputs:
%   mn: 1 x T weighted average with mean initialization. Units of x.
%   vr_mn: 1 x T variance across the N ensembles of the residuals x - mn at
%       each time sample (the dispersion of the ensembles around mn, not
%       the variance of the estimate mn itself). Units of x^2.
%   md: 1 x T weighted average with median initialization (optional). Units of x.
%   vr_md: 1 x T variance across the ensembles of x - md (optional). Units of x^2.
%   best_beat: 1 x T ensemble closest to the plain median (optional). Units of x.
%   vr_best_beat: 1 x T variance across the ensembles of x - best_beat
%       (optional). Units of x^2.
%   best_beat_index: Row index of best_beat in x (1-based; optional); empty
%       when N = 0.
%
% Notes:
%   - Only the requested outputs are computed (md and the best beat cost a
%     median over the ensembles).
%   - With a single ensemble (N = 1), every estimate is that ensemble, the
%     variances are zero and best_beat_index is 1.
%   - With no ensemble (N = 0, a 0 x T x, e.g. event_stacker with no
%     events), the estimates and variances are empty 0 x T matrices (x
%     itself) and best_beat_index is empty.
%   - The residual variances are floored at eps times the mean power of x
%     (a numerical guard; realmin for an all-zero x): ensembles identical
%     to the initial estimate (zero residual variance) then share the
%     weight equally instead of giving 0*Inf = NaN weights. The floor
%     leaves any other residual variance unchanged. The weights are
%     computed relative to the smallest residual variance, so any number of
%     ensembles at the floor (e.g. an all-zero x, a flat or blanked channel)
%     share the weight without overflow: the estimates of an all-zero x are
%     exactly zero in both modes.
%   - With nan_flag = 'includenan', a NaN sample in x makes the initial
%     estimate NaN at that time sample, hence all residual variances NaN:
%     mn, md and their variances are then NaN, and best_beat falls back to
%     the first ensemble.
%   - With nan_flag = 'omitnan', the initial estimates are the mean and
%     median of the available samples, and each residual variance is taken
%     over the time samples where the ensemble and the initial estimate are
%     both available (undefined, and the ensemble excluded, with fewer than
%     two such samples, e.g. an all-NaN ensemble). At each time sample the
%     inverse-variance weights of the ensembles available there are
%     renormalized to sum to one; a time sample with no available ensemble
%     gives NaN. The output variances are taken over the available
%     samples, and the best beat is the ensemble with the smallest defined
%     residual variance. Without NaN in x, both settings give the same
%     results (to round-off).
%   - Variances use the unbiased normalization (N - 1 across the
%     ensembles, T - 1 over time).
%
% Example:
%   % Average ECG beat, robust to noisy beats:
%   stacked_beats = event_stacker(ecg, r_peaks, 2*round(0.3*fs) + 1);
%   [~, ~, ecg_template] = robust_weighted_average(stacked_beats);
%
% References:
%   J. M. Leski, "Robust weighted averaging," IEEE Transactions on
%       Biomedical Engineering, vol. 49, no. 8, pp. 796-804, 2002.
%       doi:10.1109/TBME.2002.800757
%       (signal averaging as criterion minimization and weighted averaging
%       with variable noise power; this function implements a single pass
%       of inverse-variance weighting with mean or median initialization.)
%
% Revision History:
%   2008: First release (RWAverage)
%   2019: Return the average beat variance
%   2021: Return the median beat and its variance
%   2023: Renamed from the deprecated RWAverage; varargout to skip the
%       median estimates when they are not requested
%   2026: Best beat outputs added; residual variances floored at eps times
%       the mean power of x (zero residual variance gave NaN weights)
%   2026: No ensemble (N = 0) returns empty outputs (0 x T estimates and
%       variances, empty best_beat_index); MATLAB returned best_beat_index
%       = 1 and Python raised IndexError
%   2026: nan_flag input: 'omitnan' ignores NaN samples (from Sajjad
%       Karimi's 2024-2025 version of the staging branch, in which an
%       all-NaN ensemble made every weight NaN and the averages zero; such
%       an ensemble is now excluded)
%   2026 (v5.1.0): The inverse-variance weights are computed relative to the
%       smallest residual variance (min(vr)./vr, normalized), so that their
%       sum cannot overflow: four or more ensembles with a floored (zero)
%       residual variance, e.g. an all-zero ensemble matrix, gave NaN
%       ('omitnan') or zero weights ('includenan'); they now share the
%       weight equally. Other results change at round-off only.
%
% Authors:
%   Reza Sameni, 2008-2026
%   Sajjad Karimi, 2024-2025: NaN-tolerant weighting (omitnan)
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2 || isempty(nan_flag)
    nan_flag = 'includenan';
end
if ~(ischar(nan_flag) || isstring(nan_flag)) || ~any(strcmp(nan_flag, {'includenan', 'omitnan'}))
    error('robust_weighted_average:nanFlag', 'nan_flag must be ''includenan'' or ''omitnan''.');
end
omit_nan = strcmp(nan_flag, 'omitnan');

num_beats = size(x, 1);
if num_beats > 1
    % Numerical guard: floor of the residual variances (avoids 1/0 for ensembles equal to the
    % initial estimate), relative to the power of x so that it is scale invariant; realmin keeps
    % the floor positive for an all-zero (or all-NaN) x; NaN variances are left as they are
    vr_floor = eps * mean(x(:).^2, 'omitnan');
    if ~(vr_floor >= realmin)
        vr_floor = realmin;
    end

    if omit_nan
        % NaN samples are missing data: the initial estimates, residual variances and
        % per-sample weights use the available samples only
        mn = weighted_omitnan(x, mean(x, 1, 'omitnan'), vr_floor);
        vr_mn = var(x - mn, [], 1, 'omitnan');
        if nargout > 2
            md0 = median(x, 1, 'omitnan');
            md = weighted_omitnan(x, md0, vr_floor);
            varargout{1} = md;
            if nargout > 3
                varargout{2} = var(x - md, [], 1, 'omitnan');
            end
        end
        if nargout > 4
            % Ensemble with the smallest residual variance around the median (first one when
            % no residual variance is defined)
            [~, selected_beat_index] = min(residual_variance_omitnan(x, md0));
            best_beat = x(selected_beat_index, :);
            varargout{3} = best_beat;
            if nargout > 5
                varargout{4} = var(x - best_beat, [], 1, 'omitnan');
            end
            if nargout > 6
                varargout{5} = selected_beat_index;
            end
        end
        return
    end

    % Weighted average initialized by the mean: residual variance of each ensemble around
    % the mean, then normalized inverse-variance weights (sum to one)
    mn0 = mean(x, 1);
    noise0 = x - mn0;
    vr = var(noise0, [], 2);
    vr(vr < vr_floor) = vr_floor;
    % Inverse variances relative to the smallest one (at most 1 each): 1./vr itself overflows
    % when summed over ensembles whose variance is at the floor
    rel = min(vr, [], 'includenan') ./ vr;
    weight = rel / sum(rel);
    mn = weight' * x;
    noise = x - mn;
    vr_mn = var(noise, [], 1); % dispersion of the ensembles around mn, per time sample

    if nargout > 2
        % Same weighting, initialized by the median (robust to outlying ensembles)
        md0 = median(x, 1);
        noise0 = x - md0;
        vr = var(noise0, [], 2);
        vr(vr < vr_floor) = vr_floor;
        rel = min(vr, [], 'includenan') ./ vr; % relative inverse variances, as for mn
        weight = rel / sum(rel);
        md = weight' * x;
        varargout{1} = md;
        if nargout > 3
            noise = x - md;
            vr_md = var(noise, [], 1);
            varargout{2} = vr_md;
        end
    end

    if nargout > 4
        % Single ensemble with the smallest residual variance around the median
        md0 = median(x, 1);
        noise0 = x - md0;
        vr = var(noise0, [], 2);
        [~, selected_beat_index] = min(vr);
        best_beat = x(selected_beat_index, :);
        varargout{3} = best_beat;
        if nargout > 5
            noise = x - best_beat;
            vr_best_beat = var(noise, [], 1);
            varargout{4} = vr_best_beat;
        end
        if nargout > 6
            varargout{5} = selected_beat_index;
        end
    end
else
    % A single ensemble is its own estimate, with zero dispersion; no ensemble (N = 0) gives
    % empty outputs
    mn = x;
    vr_mn = zeros(size(x));
    if nargout > 2
        varargout{1} = x;
    end
    if nargout > 3
        varargout{2} = zeros(size(x));
    end
    if nargout > 4
        varargout{3} = x;
    end
    if nargout > 5
        varargout{4} = zeros(size(x));
    end
    if nargout > 6
        if num_beats == 1
            varargout{5} = 1;
        else
            varargout{5} = []; % no ensemble: no best beat
        end
    end
end
end


function est = weighted_omitnan(x, init, vr_floor)
% Inverse-variance weighted average of the rows of x ignoring NaN samples: at each time sample
% the weights of the ensembles available there are renormalized to sum to one; ensembles whose
% residual variance is undefined get no weight, and a time sample with no weighted ensemble is NaN
vr = residual_variance_omitnan(x, init);
vr(vr < vr_floor) = vr_floor;
% Inverse variances relative to the smallest defined one (at most 1 each): 1./vr itself overflows
% when summed over ensembles whose variance is at the floor
w = min(vr, [], 'omitnan') ./ vr;
w = w / sum(w, 'omitnan');
w(isnan(w)) = 0;
available = ~isnan(x);
w_mat = w .* available;
w_sum = sum(w_mat, 1);
x(~available) = 0;
est = sum(w_mat .* x, 1) ./ w_sum;
est(w_sum == 0) = NaN;
end

function vr = residual_variance_omitnan(x, init)
% Variance over time of the residual of each ensemble around init, over the samples where both
% are available; NaN when fewer than two such samples (the variance cannot be estimated)
r = x - init;
vr = var(r, [], 2, 'omitnan');
vr(sum(~isnan(r), 2) < 2) = NaN;
end
