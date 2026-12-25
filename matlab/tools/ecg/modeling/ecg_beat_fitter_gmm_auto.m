function [params, model, error_pct, indexes, method] = ecg_beat_fitter_gmm_auto(ecg_mean, phase, approach, stopth, divisions, maxitr, varargin)
% ecg_beat_fitter_gmm_auto - Automatic fit of Gaussian kernels in the phase domain to an ECG beat.
%
%   Searches for a set of initial kernel positions from which the
%   phase-domain Gaussian mixture model of the beat (ecg_gen_from_phase)
%   reaches a target error. The beat is referred to its initial isoelectric
%   level (median of the first 10% of the samples, assumed to precede the P
%   wave), smoothed (median filter over 5 samples and zero-phase lowpass
%   filter at 45/N cycles/sample, i.e. about the 45th harmonic of the beat;
%   skipped for beats of N <= 90 samples, whose harmonics are all below
%   the 45th since 45/N would be at or above the Nyquist frequency 0.5)
%   and fitted by ecg_beat_fitter_gmm_optimize with one kernel at each
%   candidate sample. Candidate sets are tried in a fixed order, from the
%   most physiological (wave peaks) to generic ones (uniform and random
%   points), until the model error falls below stopth percent:
%     'min error': candidates from local peaks and zero crossings of the
%       beat, tried in this order (method id in parentheses): peaks (0);
%       peaks with random shifts (7); zero crossings (1); zero crossings and
%       peaks (2); uniform points (3); zero crossings and their mid-points
%       (4); peaks and their mid-points (5); all of them with their
%       mid-points (6); random shifts of the peaks and mid-points (8);
%       random shifts of the zero crossings and peaks (9); all raw zero
%       crossings (10); all raw peaks (11); random shifts of uniform points
%       (12). If no candidate set reaches stopth, the 'fixed number' search
%       follows.
%     'fixed number': about 'divisions' uniformly spaced kernels with random
%       shifts (method 13).
%   The peaks are local maxima (positive) and minima (negative) of the
%   smoothed beat over +/-wlen samples; the zero crossings are sign changes
%   of the smoothed beat. Only the "significant" ones are kept (the raw sets
%   10 and 11 keep all of them): the candidates after the first 10% of the
%   beat (sample L0 = ceil(N/10)) are scanned in order, and a candidate is
%   kept when the segment from the segment start to it (both samples
%   included) holds more than energyth of the beat energy (sum of squares;
%   the beat referred to its initial level for the zero crossings, the
%   smoothed beat for the peaks). The first segment runs from the first
%   candidate after L0 to the next candidate, and both of its end points are
%   kept when it is significant; each next segment starts at the last kept
%   point, so the energy of every stretch of the beat is counted once (only
%   the boundary samples are shared). Each candidate is kept at most once.
%   With legacy = true the rule of ECGBeatFitterAuto is used: the segment of
%   the i-th candidate after L0 (i = 1, 2, ...) starts at the (1 + p)-th
%   one, p being the number of tests passed before it. The first test is
%   then the single sample of the first candidate, which is stored twice when
%   it passes (two identical initial kernels), and after skipped candidates
%   the segment can start before the last kept point and count the energy of
%   waves already counted. Random shifts are uniform within +/-N/40 samples
%   for the peaks (method 7) and +/-N/20 samples otherwise. The best fit over
%   all trials is returned; method 14 means that stopth was not reached.
%
% Syntax:
%   [params, model, error_pct, indexes, method] = ecg_beat_fitter_gmm_auto(ecg_mean, phase, approach, stopth, divisions, maxitr)
%   [...] = ecg_beat_fitter_gmm_auto(ecg_mean, phase, approach, stopth, divisions, maxitr, energyth, wlen, plot_results)
%   [...] = ecg_beat_fitter_gmm_auto(ecg_mean, phase, approach, stopth, divisions, maxitr, energyth, wlen, plot_results, legacy)
%
% Inputs:
%   ecg_mean: ECG beat (vector, any orientation, N samples; any amplitude
%       unit, e.g. mV, which the model amplitudes keep), e.g. from
%       avg_beat_calculator_phase_domain.
%   phase: Cardiac phase (rad) of each sample of the beat (same length).
%   approach: 'min error' or 'fixed number'.
%   stopth: Target model error (percent), e.g. 1.
%   divisions: Number of uniformly spaced candidate kernels (the uniform set
%       of 'min error' has about 0.8*divisions points).
%   maxitr: Number of random trials of each randomized candidate set.
%   energyth (optional): Minimum energy of the beat segment that makes a
%       candidate significant (see above), as a fraction of the beat energy
%       (dimensionless). Default ([] or omitted): 0.001.
%   wlen (optional): Half-length of the local peak search window (samples).
%       Default ([] or omitted): ceil(N/100).
%   plot_results (optional): Plot the beat, the smoothed beat, the model and
%       the kernel positions, and print the error (true/false). Default: false.
%   legacy (optional): Significant-point rule of ECGBeatFitterAuto (true) or
%       the 2026 rule (false; see above). Default ([] or omitted): false.
%       The deprecated ECGBeatFitterAuto passes true.
%
% Outputs:
%   params: Fitted parameters [alpha_1..L, b_1..L, theta_1..L] (row vector;
%       amplitudes alpha in the unit of ecg_mean, widths b and centres theta
%       in rad; [] if no candidate set could be tried).
%   model: Fitted model of the smoothed beat (row vector, 1 x N; unit of
%       ecg_mean).
%   error_pct: Model error percentage of the smoothed beat (with respect to
%       the smoothed beat, not ecg_mean): 100*mean((y - model).^2)/mean(y.^2).
%   indexes: 1-based sample indexes of the initial kernel positions of the
%       best fit (row vector).
%   method: Candidate set of the best fit (0 to 13, 14 if stopth was not
%       reached).
%
% Requirements:
%   Signal Processing Toolbox (via lp_filter_zero_phase)
%
% Notes:
%   - The random shifts use rand: call rng(seed) beforehand for reproducible
%     results.
%   - An approach other than 'min error' or 'fixed number' tries no
%     candidates and returns params = [] and method 14.
%   - A message is displayed when 'min error' falls back to 'fixed number'.
%
% Example:
%   % Fit a mean beat to within 1% error (mn, ph from avg_beat_calculator_phase_domain)
%   rng(0);
%   [params, model, er, idx, method] = ecg_beat_fitter_gmm_auto(mn, ph, 'min error', 1, 10, 20);
%   synthetic = ecg_gen_from_phase(params, ph);
%
% References:
%   P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A
%   dynamical model for generating synthetic electrocardiogram signals,"
%   IEEE Transactions on Biomedical Engineering, vol. 50, no. 3,
%   pp. 289-294, 2003, doi:10.1109/TBME.2003.808805.
%   R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear
%   Bayesian filtering framework for ECG denoising," IEEE Transactions on
%   Biomedical Engineering, vol. 54, no. 12, pp. 2172-2185, 2007, doi:10.1109/TBME.2007.897817.
%
% Revision History:
%   2010: First release.
%   2026: Renamed from ECGBeatFitterAuto (snake_case); ECGBeatFitterAuto
%       remains as a deprecated wrapper. The fits (lsqnonlin) are computed by
%       ecg_beat_fitter_gmm. Fixes: energyth and wlen are optional as
%       documented (energyth was always read from the 7th input); when
%       'min error' fails, the 'fixed number' search does run (the switch to
%       it had no effect, and 'fixed number' alone failed when stopth was not
%       reached); empty candidate sets are skipped. The plot and the printed
%       error are optional (plot_results).
%   2026: The lowpass filter is skipped when 45/N >= 0.5 (N <= 90): its
%       cut-off aliased to 1 - 45/N (stronger smoothing for shorter beats)
%       and N <= 45 raised an error.
%   2026 update: Significant points. Each
%       segment is measured from the last kept point (it started at a
%       candidate advanced by one per kept point, so after a skipped
%       candidate it re-counted the energy of waves already counted), and the
%       first test spans the first two candidates after L0 (it was the
%       single sample of the first candidate, stored twice when it passed: a
%       duplicate kernel). legacy = true keeps the former rule
%       (ECGBeatFitterAuto). On the mean beats (250 phase bins, first 5 min of
%       the first lead) of 143 MIT-BIH Arrhythmia and QT database records,
%       'min error' with stopth 1% and 0.5%: the significant peaks changed in
%       22 records (20 of them a legacy duplicate kernel) and the zero
%       crossings in 13; the final fit error was unchanged in 120 and 118
%       records, paired difference (2026 - legacy) median 0 (bootstrap 95%
%       CI [0, 0]), mean -0.007 and -0.011 percentage points, Wilcoxon
%       p = 0.86 and 0.70; median number of kernels unchanged (7 and 9);
%       stopth not reached: 1 record with the legacy rule, none with the
%       2026 rule.
%
% Authors:
%   Reza Sameni, 2010-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Inputs and defaults
N = length(ecg_mean);
ecg_mean = ecg_mean(:)';
phase = phase(:)';
L0 = ceil(N/10); % idle segment at the beginning of the beat
if nargin > 6 && ~isempty(varargin{1})
    th = varargin{1};
else
    th = 0.001;
end
if nargin > 7 && ~isempty(varargin{2})
    wlen = varargin{2};
else
    wlen = ceil(N/100);
end
if nargin > 8 && ~isempty(varargin{3})
    plot_results = varargin{3};
else
    plot_results = false;
end
if nargin > 9 && ~isempty(varargin{4})
    legacy = logical(varargin{4});
else
    legacy = false;
end

% Preprocessing: remove the isoelectric level of the first samples, then a
% 5-sample median filter (spikes) and a lowpass filter (high-frequency noise)
base = median(ecg_mean(1 : L0));
x = ecg_mean - base;
y = baseline_sliding_window(x, 5, 'md');
if 45/N < 0.5 % keep the first 45 harmonics; a shorter beat has none above them
    y = lp_filter_zero_phase(y, 45/N);
end

% Best fit so far over all candidate sets; method 14 until stopth is reached
best = struct('params', [], 'model', zeros(1, N), 'er', inf, 'indexes', [], 'method', 14);
done = false;

    function try_candidates(indx, method_id)
        % Fit kernels started at the samples indx and keep the fit if its
        % error is lower than the best one; the search stops (done) and the
        % method id is recorded once the error is below stopth. Empty
        % candidate sets are skipped.
        if isempty(indx)
            return
        end
        [p, m, e] = ecg_beat_fitter_gmm_optimize(y, indx, phase);
        if e < best.er
            best = struct('params', p, 'model', m, 'er', e, 'indexes', indx, 'method', best.method);
            if e < stopth
                best.method = method_id;
                done = true;
            end
        end
    end

    function indx = shifted(indx, spread)
        % Random shifts of the candidates (uniform in +/-spread/2 samples),
        % sorted, with the shifted points outside the beat dropped
        indx = indx + round((rand(size(indx)) - .5) * spread);
        indx = sort(indx);
        indx = indx(indx >= 1 & indx <= N);
    end

if strcmp(approach, 'min error')
    % Zero crossings of the smoothed beat (sign changes) that delimit
    % segments of significant energy of the unsmoothed beat
    zc = [0 y(1 : end - 1) .* y(2 : end)];
    I = find(zc <= 0);
    II = significant_points(I, x, th, L0, legacy);

    % Local peaks: positive maxima and negative minima of the smoothed beat
    % over +/-wlen samples (flat windows excluded), away from the beat ends,
    % then reduced to those delimiting segments of significant energy
    pk = zeros(1, N);
    for i = L0 : N - L0
        ind = max(i - wlen, 1) : min(i + wlen, N);
        if (y(i) == max(y(ind)) && y(i) > 0 && std(y(ind)) ~= 0) || (y(i) == min(y(ind)) && y(i) < 0 && std(y(ind)) ~= 0)
            pk(i) = 1;
        end
    end
    J = find(pk);
    JJ = significant_points(J, y, th, L0, legacy);

    % Merged significant points, and uniform points within the beat (ends excluded)
    KK = sort([II JJ]);
    UU = L0 : round(N/divisions) : N - L0; % uniform points

    % Candidate sets, from the most physiological to the most generic,
    % until the error falls below stopth
    try_candidates(JJ, 0);                                                      % peaks
    for i = 1 : maxitr                                                          % peaks with random shifts
        if done, break, end
        try_candidates(shifted(JJ, N/20), 7);
    end
    if ~done, try_candidates(II, 1); end                                        % zero crossings
    if ~done, try_candidates(KK, 2); end                                        % zero crossings and peaks
    if ~done, try_candidates(UU, 3); end                                        % uniform points
    if ~done, try_candidates(sort([II round((II(1 : end - 1) + II(2 : end))/2)]), 4); end   % zero crossings and mid-points
    if ~done, try_candidates(sort([JJ round((JJ(1 : end - 1) + JJ(2 : end))/2)]), 5); end   % peaks and mid-points
    if ~done, try_candidates(sort([KK round((KK(1 : end - 1) + KK(2 : end))/2)]), 6); end   % both, with mid-points
    for i = 1 : maxitr                                                          % peaks and mid-points with random shifts
        if done, break, end
        try_candidates(shifted([JJ round((JJ(1 : end - 1) + JJ(2 : end))/2)], N/10), 8);
    end
    for i = 1 : maxitr                                                          % zero crossings and peaks with random shifts
        if done, break, end
        try_candidates(shifted(KK, N/10), 9);
    end
    if ~done, try_candidates(I, 10); end                                        % raw zero crossings
    if ~done, try_candidates(J, 11); end                                        % raw peaks
    for i = 1 : maxitr                                                          % uniform points with random shifts
        if done, break, end
        try_candidates(shifted(UU, N/10), 12);
    end
    if ~done
        disp('Info: The specified requirements have not been met with fixed error model; continuing with random point approach.');
        approach = 'fixed number';
    end
end
% Uniformly spaced kernels between the beat ends, with random shifts
if strcmp(approach, 'fixed number')
    UU = L0 : round((N - 2*L0)/divisions) : N - L0;
    for i = 1 : maxitr
        if done, break, end
        try_candidates(shifted(UU, N/10), 13);
    end
end

params = best.params;
model = best.model;
error_pct = best.er;
indexes = best.indexes;
method = best.method;

if plot_results
    disp(['Final model fitting error percentage: ', num2str(error_pct)]);
    n = 1 : N;
    figure;
    plot(n, x);
    hold on;
    plot(n, y, 'r');
    plot(n, model, 'g');
    plot(n(indexes), x(indexes), 'ro', 'linewidth', 2);
    grid
    legend('beat', 'smoothed beat', 'model', 'initial kernels');
end
end

function P = significant_points(P0, s, th, L0, legacy)
% Significant points among the sorted candidate samples P0 (1-based): the
% candidates after sample L0 are scanned in order, and P0(i) is kept when
% the segment of s from the segment start to P0(i) (both included) holds
% more than th of the energy of s, so that weak oscillations (noise) between
% strong waves are skipped.
%   legacy = false: the first segment starts at the first candidate after
%       L0 and ends at the next candidate (the first test spans two
%       candidates); each next segment starts at the last kept point, so that
%       the energy of a segment is counted once (the boundary samples are
%       shared by adjacent segments). The first kept segment contributes both
%       of its end points. Each candidate is kept at most once.
%   legacy = true (ECGBeatFitterAuto): the segment starts at the candidate
%       P0(m); m starts at the first candidate after L0 (the first test is the
%       single sample P0(m):P0(m)) and advances by one candidate each time a
%       test passes. The first kept segment contributes both of its end points
%       (P0(m) twice when the single-sample test passes); after skipped
%       candidates the segment can start before the last kept point and count
%       again the energy of waves already counted.
% Returns [] when no segment is significant.
E = sum(s.^2);
P = [];
m0 = find(P0 > L0, 1);
if legacy
    m = m0;
    for i = m0 : length(P0)
        ind = P0(m) : P0(i);
        if sum(s(ind).^2) > th * E
            if isempty(P)
                P = [P0(m) P0(i)];
            else
                P = [P P0(i)];
            end
            m = m + 1;
        end
    end
    return
end
if isempty(m0)
    return
end
start = P0(m0);
for i = m0 + 1 : length(P0)
    if sum(s(start : P0(i)).^2) > th * E
        if isempty(P)
            P = [start P0(i)];
        else
            P = [P P0(i)];
        end
        start = P0(i);
    end
end
end
