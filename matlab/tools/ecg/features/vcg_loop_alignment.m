function [aligned, tau, alpha, Q, residual, theta, euler] = vcg_loop_alignment(vcg, centers, seg_len, max_shift, reference, proper_rotation)
% vcg_loop_alignment - Beat-to-beat VCG loop alignment by time shift, rotation and scaling (Sornmo 1998).
%
%   Each observed loop segment Y (L leads x N samples, N = seg_len) is
%   modeled as Y = alpha Q Y_R J_tau + W (Sornmo 1998, eqs. 1-2): Y_R is a
%   reference loop of N + 2 Delta samples (Delta = max_shift), J_tau selects
%   N of its samples shifted by tau = -Delta, ..., Delta samples, Q is an
%   L x L orthonormal matrix, alpha a scale and W noise. For each tau of the
%   grid, Q = U V', with U S V' the SVD of Y (Y_R J_tau)' (the orthogonal
%   Procrustes solution, eqs. 12-15), alpha = tr((Y_R J_tau)' Q' Y) /
%   tr((Y_R J_tau)' Y_R J_tau) (eq. 16), and the residual
%   ||Y - alpha Q Y_R J_tau||_F is computed; the tau with the smallest
%   residual is kept (eq. 17), the first one on a tie. The aligned loop is
%   the observed window mapped onto the reference with the inverse
%   transformation, (1/alpha) Q' Y~ J_(-tau), Y~ being the observed window of
%   N + 2 Delta samples (the dual form, eqs. 18 and 22).
%
%   As in Sornmo (1998), Q is by default only constrained to be orthonormal
%   (Q'Q = I), so it may include a reflection (det Q = -1); Sornmo (Sec. V)
%   notes that this may give erroneous 180-degree rotations in serial
%   analysis. With proper_rotation = true, Q is constrained to a rotation
%   (det Q = +1) by the Kabsch correction: the sign of the last singular
%   vector is flipped when det(U V') = -1, Q = U diag(1, ..., 1, det(U V')) V',
%   the least-squares rotation (Kabsch 1976). The rotation angles theta and
%   euler are only defined for a rotation of three leads (det Q = +1, L = 3);
%   they are NaN otherwise.
%
%   The per-beat parameters (tau, alpha, the rotation angles and the
%   residual) describe the beat-to-beat variation of the loop: respiration
%   rotates and scales the loop (Sornmo 1998), and the series of rotation
%   angles is used to estimate the respiratory frequency (Bailon et al. 2006).
%
% Syntax:
%   [aligned, tau, alpha, Q, residual, theta, euler] = vcg_loop_alignment(vcg, centers, seg_len, max_shift)
%   [...] = vcg_loop_alignment(vcg, centers, seg_len, max_shift, reference)
%   [...] = vcg_loop_alignment(vcg, centers, seg_len, max_shift, reference, proper_rotation)
%
% Inputs:
%   vcg: VCG, L leads x T samples (L >= 2; e.g. the Frank leads X, Y, Z; any
%     amplitude unit, e.g. mV).
%   centers: Segment centers (e.g. the R-peaks), 1-based sample indexes, K
%     values (any orientation). The window of segment k spans the samples
%     centers(k) - floor(seg_len/2) - max_shift to centers(k) - floor(seg_len/2)
%     + seg_len + max_shift - 1; its central seg_len samples are the segment.
%   seg_len: Segment length N (samples), e.g. the QRS duration times fs.
%   max_shift: Largest time shift Delta (samples, >= 0); the shifts
%     tau = -max_shift, ..., max_shift are searched.
%   reference: Reference loop, L x (seg_len + 2 max_shift) (units of vcg).
%     Default [] : the mean of the windows of all the segments that lie
%     inside the record.
%   proper_rotation: true constrains Q to a rotation (det Q = +1, Kabsch
%     correction). Default false: orthonormal Q, as in Sornmo (1998).
%
% Outputs:
%   aligned: Aligned segments, L x N x K (units of vcg): each window mapped
%     onto the reference, (1/alpha) Q' window J_(-tau).
%   tau: Time shifts (samples), 1 x K; divide by fs for seconds.
%   alpha: Scales (unitless), 1 x K.
%   Q: Orthonormal (or rotation) matrices, L x L x K (unitless).
%   residual: Fit residuals ||Y - alpha Q Y_R J_tau||_F, 1 x K (units of vcg).
%   theta: Rotation angles (rad, 0 to pi), acos((tr Q - 1)/2), 1 x K; NaN
%     unless det Q = +1 and L = 3.
%   euler: Angles (rad) about the X, Y and Z axes, 3 x K, with
%     Q = R_x(phi_x) R_y(phi_y) R_z(phi_z) (R_a: the right-handed rotation
%     about axis a; phi_y in [-pi/2, pi/2]); NaN unless det Q = +1 and L = 3.
%   A segment whose window leaves the record or contains a non-finite
%   sample (NaN, Inf) has NaN in every output (and is not averaged into the
%   default reference). A shift at which the reference samples are all zero
%   has no scale (0/0) and is skipped; a segment for which no shift gives a
%   finite residual (e.g. an all-zero reference) has NaN in every output.
%
% Example:
%   % Align the QRS loops (100 ms, shifts up to 10 ms) of a Frank-lead VCG at
%   % 1 kHz around its R-peaks:
%   [aligned, tau, alpha, Q, res, theta, euler] = vcg_loop_alignment(vcg, rpeaks, 100, 10);
%
% References:
%   L. Sornmo, Vectorcardiographic loop alignment and morphologic beat-to-beat
%   variability, IEEE Trans Biomed Eng 1998;45(12):1401-1413,
%   doi:10.1109/10.730434.
%   M. Astrom, E. Carro Santos, L. Sornmo, P. Laguna, B. Wohlfart,
%   Vectorcardiographic loop alignment and the measurement of morphologic
%   beat-to-beat variability in noisy signals, IEEE Trans Biomed Eng
%   2000;47(4):497-506, doi:10.1109/10.828149.
%   R. Bailon, L. Sornmo, P. Laguna, A robust method for ECG-based estimation
%   of the respiratory frequency during stress testing, IEEE Trans Biomed Eng
%   2006;53(7):1273-1285, doi:10.1109/TBME.2006.871888.
%   W. Kabsch, A solution for the best rotation to relate two sets of vectors,
%   Acta Crystallogr A 1976;32(5):922-923, doi:10.1107/S0567739476001873.
%
% Revision History:
%   2005: First release (legacy example testVCGLoopAlignment, Reza Sameni)
%   2026: Toolbox function (MATLAB and Python), from the example code;
%       proper-rotation option and rotation angles
%   2026: A window with a non-finite sample gives NaN outputs and stays out
%       of the default reference (the SVD failed on it, and a single NaN
%       sample stopped the whole record)
%   2026 (v5.1.0): A segment for which no shift has a finite residual (e.g.
%       an all-zero reference) has NaN in every output (it stopped with an
%       undefined variable, or reused the result of the previous segment);
%       a shift whose residual is not finite is skipped (Python kept it)
%
% Authors:
%   Reza Sameni, 2005-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 5, reference = []; end
if nargin < 6 || isempty(proper_rotation), proper_rotation = false; end
x = double(vcg);
if ~ismatrix(x) || size(x, 1) < 2
    error('vcg_loop_alignment:input', 'vcg must be a matrix of L >= 2 leads x T samples');
end
[num_leads, num_samples] = size(x);
c = double(centers(:)');
if any(c ~= round(c))
    error('vcg_loop_alignment:input', 'centers must be integer sample indexes');
end
if ~isscalar(seg_len) || seg_len ~= round(seg_len) || seg_len < 1
    error('vcg_loop_alignment:input', 'seg_len must be a positive integer (samples)');
end
if ~isscalar(max_shift) || max_shift ~= round(max_shift) || max_shift < 0
    error('vcg_loop_alignment:input', 'max_shift must be a non-negative integer (samples)');
end
n = seg_len;
d = max_shift;
w = n + 2*d; % window length (samples)
starts = c - floor(n/2) - d;
valid = starts >= 1 & starts + w - 1 <= num_samples;
% A window with a missing (non-finite) sample is not aligned (NaN outputs), and not averaged into the reference
for k = find(valid)
    valid(k) = all(isfinite(x(:, starts(k) : starts(k) + w - 1)), 'all');
end
k_seg = numel(c);
if isempty(reference)
    if ~any(valid)
        error('vcg_loop_alignment:input', 'no window lies inside the record');
    end
    ref = zeros(num_leads, w);
    for k = find(valid)
        ref = ref + x(:, starts(k) : starts(k) + w - 1);
    end
    ref = ref / nnz(valid);
else
    ref = double(reference);
    if ~isequal(size(ref), [num_leads, w])
        error('vcg_loop_alignment:input', 'reference must be %d x %d (leads x seg_len + 2 max_shift)', num_leads, w);
    end
end

aligned = nan(num_leads, n, k_seg);
tau = nan(1, k_seg);
alpha = nan(1, k_seg);
Q = nan(num_leads, num_leads, k_seg);
residual = nan(1, k_seg);
theta = nan(1, k_seg);
euler = nan(3, k_seg);
for k = find(valid)
    win = x(:, starts(k) : starts(k) + w - 1);
    y = win(:, d + 1 : d + n); % the segment
    best_e = inf; best_t = [];
    for t = -d : d
        r = ref(:, d + t + 1 : d + t + n); % Y_R J_tau
        q = procrustes_q(y * r', proper_rotation);
        a = sum(sum((q * r) .* y)) / sum(sum(r .* r));
        e = sqrt(sum(sum((y - a * q * r).^2)));
        % a shift without a finite residual (all-zero reference samples: a = 0/0) is not a candidate
        if isfinite(e) && (isempty(best_t) || e < best_e)
            best_e = e; best_t = t; best_q = q; best_a = a;
        end
    end
    if isempty(best_t)
        continue % no usable shift: every output of this segment stays NaN
    end
    residual(k) = best_e;
    tau(k) = best_t;
    Q(:, :, k) = best_q;
    alpha(k) = best_a;
    % Dual form: the window mapped onto the reference, (1/alpha) Q' Y~ J_(-tau)
    aligned(:, :, k) = (best_q' * win(:, d - best_t + 1 : d - best_t + n)) / best_a;
    if num_leads == 3 && det(best_q) > 0
        theta(k) = acos(min(max((trace(best_q) - 1) / 2, -1), 1));
        euler(:, k) = [atan2(-best_q(2, 3), best_q(3, 3)); asin(min(max(best_q(1, 3), -1), 1)); ...
            atan2(-best_q(1, 2), best_q(1, 1))];
    end
end
end

function q = procrustes_q(m, proper_rotation)
% Orthonormal (or rotation) Q maximizing tr(Q' m): U V' of the SVD of m, Kabsch-corrected if asked.
[u, ~, v] = svd(m);
if proper_rotation && det(u * v') < 0
    u(:, end) = -u(:, end); % flip the last singular vector: Q = U diag(1, ..., 1, -1) V'
end
q = u * v';
end
