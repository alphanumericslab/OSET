function out = ecg_wave_components_nsca(x, r_peaks, windows, opts)
% ecg_wave_components_nsca - One component per ECG wave (P, QRS, T) by
%   nonstationary component analysis.
%
%   A first delineation gives, on the beat axis, the window of each wave
%   (onset to end, in samples from the R peak). For each wave, the samples of
%   that window in every given beat are the active epochs theta of the wave,
%   and NSCA (Sameni, Jutten and Shamsollahi 2010, eq. 10, p. 3) finds the
%   linear combination of the leads w that maximizes E_theta{y^2} / E_t{y^2}:
%   the generalized eigenvector of the pair (covariance over theta,
%   covariance over the whole record) of the largest eigenvalue. Its
%   component y = w' x is the projection of the leads in which the wave
%   carries the largest share of the energy, against the rest of the signal
%   (the other waves, the baseline and the noise). The leads given should be
%   linearly independent (e.g. I, II, V1-V6 of a 12-lead ECG: the other four
%   limb leads are combinations of I and II and make the covariance
%   singular). Typical use: a second delineation pass on the component of
%   each wave, where a low-amplitude wave (often the P wave) stands out more
%   clearly than in any single lead. All sample indices are 1-based.
%
% Syntax:
%   out = ecg_wave_components_nsca(x, r_peaks, windows)
%   out = ecg_wave_components_nsca(..., Name=Value)
%
% Inputs:
%   x: Leads x samples, linearly independent leads (baseline removed).
%   r_peaks: The beats' alignment samples (R peaks), 1-based, vector.
%   windows: Struct, wave name -> [start, end]: the wave's window in samples
%       relative to the R peak (inclusive); [] skips the wave.
%   Name-Value options:
%   min_samples: Fewest active samples for a wave (count). Default (or []):
%       2 x the number of leads, so that the epoch covariance has full rank.
%   keep: Also return field x, the leads back-projected from the first keep
%       components alone (the others set to zero):
%       x_w = A(:, 1:keep) y(1:keep, :), a subspace filter of the leads for
%       the wave (as in PCA denoising, here with the wave's NSCA
%       components). Default [] (none; 0 is also none). A keep that is not
%       finite (NaN, Inf) raises an error.
%
% Outputs:
%   out: Struct, wave name -> struct with fields
%       y: The component in the units of x (1 x samples).
%       w: The row of W (1 x leads).
%       a: Its column of the mixing matrix A, as a row (1 x leads).
%       eig: The generalized eigenvalues, descending (1 x leads); eig(1) is
%           the ratio maximized.
%       x: (with keep) leads x samples.
%   Every field name of windows is a field of out: a wave skipped (window []
%   or empty) or without enough active samples maps to [] (the field set is
%   fixed). The component is scaled by max|a|: it is its back-projection
%   a y in the lead where its mixing weight is largest in magnitude, up to the
%   sign of that weight (the units of x, so that amplitude thresholds on the
%   largest lead keep their meaning).
%
% References:
%   R. Sameni, C. Jutten, M.B. Shamsollahi, A deflation procedure for
%   subspace decomposition, IEEE Trans Signal Process 2010;58(4):2363-2374,
%   doi:10.1109/TSP.2009.2037353 (eq. 10, p. 3: the NSCA objective
%   E_theta{y^2} / E_t{y^2}). Pages cited as "p. N" are PDF page indices.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in step with it
%   2026: A keep that is not finite raises an error (it gave an empty subspace)
%   2026: Calls nsca (nonstationary_component_analysis renamed; its shared GEVD regularizes a
%       rank-deficient covariance; results unchanged otherwise)
%   2026 (v5.1.0): a keep that is not an integer from 0 to the number of leads is the error
%       ecg_wave_components_nsca:keep (a larger one stopped with an indexing error and a negative
%       one returned zeros); help: the component is the back-projection up to the sign of the weight
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    r_peaks {mustBeNumeric}
    windows struct
    opts.min_samples = []
    opts.keep = []
end
min_samples = opts.min_samples;
keep = opts.keep;
% A NaN or Inf keep has no meaning as a number of components.
if ~isempty(keep) && ~isfinite(keep)
    error('ecg_wave_components_nsca:keep', 'keep must be a finite count, got %s', lower(sprintf('%g', keep))); % nan, inf as in Python
end
x = double(x);
if ~ismatrix(x)
    error('ecg_wave_components_nsca:input', 'x must be leads x samples');
end
[nl, n] = size(x);
% The number of components kept is a count from 0 to the number of leads.
if ~isempty(keep) && (keep ~= fix(keep) || keep < 0 || keep > nl)
    error('ecg_wave_components_nsca:keep', 'keep must be an integer from 0 to the number of leads (%d), got %g', ...
        nl, keep);
end
r = fix(double(r_peaks(:)));
% Fewest active samples (count): twice the number of leads, so that the epoch covariance has full rank.
if isempty(min_samples)
    need = 2 * nl;
else
    need = fix(double(min_samples));
end
out = struct();
% The reference covariance is over the whole record.
every = 1 : n;
names = fieldnames(windows);
for q = 1 : numel(names)
    name = names{q};
    % Every name is a field; [] until the wave is computed.
    out.(name) = [];
    win = windows.(name);
    if isempty(win)
        continue
    end
    win = double(win); a = fix(win(1)); b = fix(win(2));
    if b < a % an empty window skips the wave
        continue
    end
    % Active epochs theta: the window around every R peak, clipped to the record; overlapping windows count once.
    idx = r + (a : b);
    idx = unique(idx(idx >= 1 & idx <= n));
    if numel(idx) < need
        continue
    end
    % Generalized eigendecomposition (epoch covariance against the record's); components in descending order.
    [y, W, A, ~, ~, lam] = nsca(x, idx, every);
    % First component, scaled by the largest magnitude of its mixing weights (max|a|): its back-projection, up to
    % sign, in the lead where that weight is largest (the units of x).
    col = A(:, 1);
    s = struct('y', y(1, :) * max(abs(col)), 'w', W(1, :), 'a', col.', 'eig', lam(:).');
    % Subspace filter: the leads rebuilt from the first keep components only.
    if ~isempty(keep) && keep ~= 0
        kk = fix(double(keep));
        s.x = A(:, 1 : kk) * y(1 : kk, :);
    end
    out.(name) = s;
end
end
