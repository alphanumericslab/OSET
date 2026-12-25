function y = saturation_recovery(x, th_bottom, th_top, n_itr, ff_low, ff_high, th_bottom_end, th_top_end, verbose)
% saturation_recovery - Recover a saturated signal by iterative band-limited filtering.
%
%   The saturated samples are re-estimated iteratively by band-pass filtering
%   while the unsaturated samples are kept, which is a nonuniform sampling
%   recovery of a bandlimited signal with sparse saturations.
%
% Syntax:
%   y = saturation_recovery(x, th_bottom, th_top, n_itr, ff_low, ff_high)
%   y = saturation_recovery(x, th_bottom, th_top, n_itr, ff_low, ff_high, th_bottom_end, th_top_end, verbose)
%
% Inputs:
%   x: Input signal (vector).
%   th_bottom, th_top: Lower and upper saturation thresholds.
%   n_itr: Number of iterations.
%   ff_low: High-pass cut-off frequency, normalized by the sampling frequency
%       ([] for no high-pass filter).
%   ff_high: Low-pass cut-off frequency, normalized by the sampling frequency.
%   th_bottom_end, th_top_end (optional): Bounds of the recovered samples.
%       Defaults: th_bottom - 0.09*|th_bottom| and th_top + 0.09*|th_top|.
%   verbose (optional): Display the iterations. Default: false.
%
% Outputs:
%   y: Recovered signal.
%
% References:
%   [1] F. Marvasti, A unified approach to zero-crossings and nonuniform
%       sampling of single and multidimensional signals and systems,
%   [2] F. Marvasti (Ed.), Nonuniform sampling: theory and practice, Kluwer
%       Academic/Plenum Publishers, 2001.
%
% Revision History:
%   2024: First release
%   2026: Renamed from band_lim_sig_sat_recov (purpose-based names), then moved to
%       under-development (open issues below); band_lim_sig_sat_recov is a deprecated name
%       without a replacement in the toolbox
%
%   TODO (under development, 2026-11-02):
%   1) Samples equal to the thresholds count as unsaturated, so a signal clipped exactly at
%      th_bottom/th_top is returned unchanged with a warning (the test script does that).
%   2) The output is the last band-pass filtered iterate: the unsaturated samples are not
%      restored and the saturated ones are not kept beyond the thresholds (a recovered ECG
%      R-peak can end below the clipping level).
%   3) The saturation masks are computed on the raw signal, but the thresholds are applied
%      after the mean removal.
%   4) Default bounds: the help said 0.25*|th|, the code uses 1.0*|th|; the maintainer
%      proposes 0.09*|th| (Gibbs overshoot), better than 1.0 in the tests (to re-test after
%      1-3).
%
% Authors:
%   Reza Sameni, 2024
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% The default factor beyond max/min that the signal should never exceed

default_upper_lower_extreme_scale_factor = 0.09;

if nargin < 7 || isempty(th_bottom_end)
    th_bottom_end = th_bottom - default_upper_lower_extreme_scale_factor*abs(th_bottom);
end

if nargin < 8 || isempty(th_top_end)
    th_top_end = th_top + default_upper_lower_extreme_scale_factor*abs(th_top);
end

if nargin < 9
    verbose = false;
end

% Check if the signal is saturated
if max(x) <= th_top && min(x) >= th_bottom
    warning('Signal is not saturated; returning input signal unchanged');
    y = x;
    return
end

% Identify the indexes of the unsaturated parts of the signal
maintained_indexes = x <= th_top & x >= th_bottom;
% saturated_indexes = ~ maintained_indexes;

% Compute the power of the unsaturated part of the signal
pre_filter_unsaturated_signal_power = std(x(maintained_indexes));
% pre_filter_unsaturated_signal_power = std(x);

% Remove mean
x_dc = mean(x);
x = x - x_dc;

% Initialize
y = x;

% set the satrurated segments to the extreme max/min range
y(y > th_top) = th_top_end;
y(y < th_bottom) = th_bottom_end;

% Iterate
for k = 1 : n_itr
    % Preserve the unsaturated sampled of the signal in each iteration
    y(maintained_indexes) = x(maintained_indexes);

    % Make sure the output does not exceed the defined extreme cases
    y(y > th_top_end) = th_top_end;
    y(y < th_bottom_end) = th_bottom_end;

    % Apply a low-pass filter with zero phase
    y_bp = lp_filter_zero_phase(y, ff_high);

    % Apply a high-pass filter
    if ~isempty(ff_low)
        y_bp = y_bp - lp_filter_zero_phase(y_bp, ff_low);
    end

    % Normalize the power to maintain the power of the unsaturated portions' of the original signal
    y = y_bp / std(y_bp(maintained_indexes)) * pre_filter_unsaturated_signal_power;
    % Normalize to the input power
    % y = y / std(y) * pre_filter_unsaturated_signal_power;

    if verbose
        disp(['Iteration = ', num2str(k)]);
    end
end

% Add back the signal mean
y = y + x_dc;

end
