function [params, model, error_pct, approach] = ecg_beat_fitter_gmm_auto_segments(ecg_mean, phase, min_segment_energy, rank_tol)
% ecg_beat_fitter_gmm_auto_segments - Automatic fit of Gaussian kernels to an ECG beat, with initial
%   kernels placed by six rules on the segments between zero crossings.
%
%   The beat is smoothed (moving average over 5 samples) and divided at its
%   zero crossings (sign changes of the smoothed beat; the first and last
%   samples are segment ends too). Each segment between consecutive zero
%   crossings is a monophasic wave or part of one. In every segment holding
%   at least min_segment_energy of the beat energy, six rules place initial
%   kernels. A segment is "off-center" when the sample of its largest
%   absolute value is farther than floor(w/10) samples from its middle (w:
%   segment length), i.e. the wave is skewed:
%     1: the middle of the segment;
%     2: the peak (largest absolute value) of the segment;
%     3: off-center: two kernels, one third of the segment from each end;
%        otherwise the peak;
%     4: off-center: the peak and the middle; otherwise the peak;
%     5: off-center: the quarter, half and three-quarter points of the
%        segment; otherwise the peak;
%     6: off-center: the quarter and half points of the segment (two
%        kernels); otherwise two kernels a quarter segment before and after
%        the peak (clipped to the segment).
%   Each rule is fitted by ecg_beat_fitter_gmm (unbounded Levenberg-Marquardt
%   fit; initial amplitude = smoothed beat at the kernel center, width
%   0.01 rad), and the rule with the smallest model error among the
%   non-singular fits is kept.
%
%   The energy threshold keeps the kernels on the waves. Below about 0.002 of
%   the beat energy, the segments between the zero crossings of the noise
%   also receive kernels (tens of them on a noisy beat); the fit is then
%   over-parameterised and ill-posed (singular Levenberg-Marquardt system),
%   and its parameters depend on the linear-algebra library (MATLAB and
%   NumPy differ).
%
%   A fit is singular when the Jacobian of the model at the fitted
%   parameters has a smallest over largest singular value below rank_tol:
%   its parameters are then not unique (e.g. two kernels merged, or a kernel
%   so wide that it is a constant), and they depend on the linear-algebra
%   library. The rule with the most kernels usually has the smallest error
%   and is often singular; such rules are skipped. When every rule is
%   singular, the smallest error is kept and the warning
%   ecg_beat_fitter_gmm_auto_segments:singular is issued.
%
% Syntax:
%   [params, model, error_pct, approach] = ecg_beat_fitter_gmm_auto_segments(ecg_mean, phase)
%   [params, model, error_pct, approach] = ecg_beat_fitter_gmm_auto_segments(ecg_mean, phase, min_segment_energy)
%   [params, model, error_pct, approach] = ecg_beat_fitter_gmm_auto_segments(ecg_mean, phase, min_segment_energy, rank_tol)
%
% Inputs:
%   ecg_mean: ECG beat (vector, any orientation; any amplitude unit, e.g.
%       mV), e.g. from avg_beat_calculator_phase_domain; the baseline is
%       assumed removed (zero crossings delimit the waves).
%   phase: Cardiac phase (rad) of each sample of the beat (same length).
%   min_segment_energy (optional): Smallest energy of a segment between zero
%       crossings, as a fraction of the beat energy, for the segment to
%       receive kernels. Default ([] or omitted): 0.002 (the deprecated
%       ECGBeatFitterAuto0 keeps the legacy 0.0002).
%   rank_tol (optional): Smallest singular value ratio of the Jacobian (see
%       ecg_beat_fitter_gmm, info.jacobian_sv_ratio) for a fit to be kept.
%       Default ([] or omitted): sqrt(eps), about 1.5e-8. 0 keeps every fit
%       (the legacy selection, used by ECGBeatFitterAuto0).
%
% Outputs:
%   params: Fitted parameters [alpha_1..L, b_1..L, theta_1..L] (row vector):
%       amplitudes (unit of ecg_mean), widths (rad) and centers (rad).
%   model: Fitted model of the smoothed beat (row vector, unit of ecg_mean).
%   error_pct: Model error percentage with respect to the smoothed beat.
%   approach: Index (1 to 6) of the kernel placement rule kept.
%
% Example:
%   % Kernels of a mean beat (mn, ph from avg_beat_calculator_phase_domain)
%   [params, model, er, rule] = ecg_beat_fitter_gmm_auto_segments(mn, ph);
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
%   2010: First release (file ECGBeatFitterAuto0.m)
%   2026: Renamed from ECGBeatFitterAuto0 (snake_case); ECGBeatFitterAuto0
%       remains as a deprecated wrapper. The fits (nlinfit, Statistics
%       Toolbox) are computed by ecg_beat_fitter_gmm. Rules without kernels
%       are skipped. Segment energy threshold as an input
%       (min_segment_energy), default 0.002 of the beat energy instead of
%       0.0002. Rules whose fit is singular are skipped (rank_tol).
%       ECGBeatFitterAuto0 keeps the legacy threshold (0.0002) and selection
%       (rank_tol = 0).
%   2026: Rule 6 places two kernels (quarter and half points) on an
%       off-center segment, as in the original; an earlier 2026 revision had
%       added the three-quarter point, which made rule 6 identical to rule 5
%       there.
%
% Authors:
%   Reza Sameni, 2010-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(min_segment_energy)
    min_segment_energy = 0.002;
end
if nargin < 4 || isempty(rank_tol)
    rank_tol = sqrt(eps); % numerical rank: singular values below sqrt(eps) are lost in rounding
end
% Smoothed beat; segments are delimited by its sign changes
ecg_mean = ecg_mean(:)';
phase = phase(:)';
bins = length(ecg_mean);
sm = baseline_sliding_window(ecg_mean, 5, 'mn');

% localpeaks(r, n) = 1 when rule r places a kernel at sample n
localpeaks = zeros(6, bins);
prd = [1 sm(1 : end - 1) .* sm(2 : end)];
prd(1) = -1; % the beat ends are segment ends
prd(end) = -1;
II = find(prd <= 0);
S = sum(sm.^2);
for j = 1 : length(II) - 1
    indj = II(j) : II(j + 1);
    % Low-energy segments (noise between zero crossings) get no kernels.
    if sum(sm(indj).^2) >= min_segment_energy * S
        winjlen = length(indj);
        [~, maxj] = max(abs(sm(indj)));
        % Skewed wave: its peak is farther than a tenth of the segment from the middle
        off_center = abs(maxj - winjlen/2) > floor(winjlen/10);

        localpeaks(1, round(mean([indj(1), indj(end)]))) = 1;       % middle of the segment
        localpeaks(2, maxj + indj(1) - 1) = 1;                      % peak of the segment
        if off_center                                               % thirds of the segment
            localpeaks(3, indj(1) - 1 + ceil(winjlen/3)) = 1;
            localpeaks(3, indj(end) - ceil(winjlen/3)) = 1;
        else
            localpeaks(3, indj(1) - 1 + maxj) = 1;
        end
        if off_center                                               % peak and middle
            localpeaks(4, indj(1) - 1 + maxj) = 1;
            localpeaks(4, round(mean([indj(1), indj(end)]))) = 1;
        else
            localpeaks(4, indj(1) - 1 + maxj) = 1;
        end
        if off_center                                               % quarters of the segment
            localpeaks(5, indj(1) - 1 + ceil(winjlen/4)) = 1;
            localpeaks(5, indj(1) - 1 + ceil(winjlen/2)) = 1;
            localpeaks(5, indj(1) - 1 + ceil(3*winjlen/4)) = 1;
        else
            localpeaks(5, indj(1) - 1 + maxj) = 1;
        end
        if off_center                                               % quarter and half, or around the peak
            % (the original's three-quarter line wrote to row 5, which already had it: no kernel)
            localpeaks(6, indj(1) - 1 + ceil(winjlen/4)) = 1;
            localpeaks(6, indj(1) - 1 + ceil(winjlen/2)) = 1;
        else
            localpeaks(6, max(indj(1) - 1 + maxj - ceil(winjlen/4), indj(1))) = 1;
            localpeaks(6, min(indj(1) - 1 + maxj + ceil(winjlen/4), indj(end))) = 1;
        end
    end
end

% Fit each rule from its kernels (amplitude = smoothed beat, width 0.01 rad)
% and record whether the fit is singular
n_rules = size(localpeaks, 1);
models = zeros(n_rules, bins);
er = inf(n_rules, 1);
singular = false(n_rules, 1);
opt_params = cell(n_rules, 1);
for i = 1 : n_rules
    I = find(localpeaks(i, :));
    if isempty(I)
        continue
    end
    init_params = [sm(I), 0.01 * ones(1, length(I)), phase(I)];
    [opt_params{i}, models(i, :), er(i), info] = ecg_beat_fitter_gmm(sm, phase, init_params);
    singular(i) = info.jacobian_sv_ratio < rank_tol;
end

% Smallest error among the non-singular fits; all singular: smallest error, with a warning.
er_kept = er;
er_kept(singular) = inf;
if all(isinf(er_kept)) && any(isfinite(er))
    warning('ecg_beat_fitter_gmm_auto_segments:singular', ...
        'every kernel placement rule gives a singular fit; the smallest error is kept and its parameters are not unique');
    er_kept = er;
end
[~, approach] = min(er_kept);
error_pct = er(approach);
params = opt_params{approach};
model = models(approach, :);
end
