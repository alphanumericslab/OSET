function [corr, best_lag] = masked_lag_correlation(x, fs, lags, opts)
% masked_lag_correlation - Self-similarity of a multilead signal at given
%   lags, over the samples outside a mask: the normalized multilead
%   correlation between the signal and itself shifted by each lag (best lag
%   within a tolerance), computed only where neither sample is masked.
%
%   Used to tell atrial activity that repeats at a fraction of the
%   ventricular cycle across the whole cardiac cycle, including the ST-T
%   segment (e.g. the flutter waves of 2:1 atrial flutter, one hidden in the
%   T wave: a high correlation at half the RR interval), from P waves that
%   repeat only once per cycle (sinus tachycardia: the signal shifted by
%   half the RR interval puts the T wave over the P wave and the TP segment,
%   a low correlation). The QRS complexes are masked; the T waves are left
%   in on purpose, since the waves hidden in them are what is sought.
%
%   1. Every channel is band-passed (band_hz, zero-phase Butterworth of
%      order 2, scipy sosfiltfilt semantics).
%   2. For every lag L (in samples) and every candidate lag l within tol_pct
%      of L (the integers in [L (1 - tol_pct/100), L (1 + tol_pct/100)];
%      when this interval holds no integer, as for short or fractional lags,
%      the integer nearest to L): r(l) = sum_c sum_t a_c(t) b_c(t) / sqrt(sum a^2 sum b^2), with
%      a_c(t) = y_c(t), b_c(t) = y_c(t + l) over the samples t where neither
%      t nor t + l is masked, each channel's a and b with their mean
%      removed; the result for L is the largest r(l).
%
%   Lags are in samples (sampling frequency fs, Hz); a lag with too few
%   unmasked sample pairs, or not finite, or below one sample, gives NaN.
%
% Syntax:
%   [corr, best_lag] = masked_lag_correlation(x, fs, lags)
%   [corr, best_lag] = masked_lag_correlation(x, fs, lags, Name=Value)
%
% Inputs:
%   x: Channels x samples signal (e.g. the ECG leads where atrial activity
%       is seen), or a vector (one channel, any orientation).
%   fs: Sampling frequency (Hz).
%   lags: Lags (in samples) to test, vector.
%   Name-Value options:
%       'mask': Logical vector of the samples excluded from the correlation
%           (e.g. the QRS intervals). Default [] (none).
%       'band_hz': Band-pass before the correlation [low, high] (Hz); []: no
%           filter. Default [3, 15].
%       'tol_pct': Every lag is searched within this percentage of its value:
%           the candidates are the integer lags in [L (1 - tol_pct/100),
%           L (1 + tol_pct/100)], or the integer nearest to L (half up) when
%           there is none in that interval. Default 8.
%       'min_samples_ms': Fewest unmasked sample pairs (as a duration, ms)
%           for a result. Default 500.
%       'nyquist_frac': The band's upper edge is at most this fraction of fs
%           (unitless). Default 0.45.
%       'min_pairs': Fewest unmasked sample pairs (count) for a result,
%           whatever min_samples_ms gives. Default 4.
%
% Outputs:
%   corr: Row vector, per lag the best normalized multilead correlation (NaN
%       when not enough unmasked samples or the lag exceeds the signal).
%   best_lag: Row vector, per lag the integer lag (samples) at which it was
%       found (NaN as above): within tol_pct of the requested lag, or the
%       nearest integer when no integer is.
%
% Example:
%   % 2:1 flutter test: correlation at half the RR interval (rr, s), QRS samples masked.
%   c = masked_lag_correlation(ecg, fs, rr * fs / 2, mask=qrs_mask);
%
% References:
%   Bollmann A, Husser D, Mainardi L, et al. Analysis of surface
%   electrocardiograms in atrial fibrillation: techniques, research, and
%   clinical applications. Europace 2006;8(11):911-926.
%   doi:10.1093/europace/eul113 (atrial cycle length of the surface ECG from
%   the periodicity of the atrial signal).
%   M. Fatemi, An Overview of Electrocardiography: Devices, Features and
%   Diagnosis (Emory report, 2016), p. 70 (PDF page index) (flutter: 'Rapid
%   regular atrial undulations (flutter or "F" waves) usually at a rate of
%   240-340 bpm').
%   The band and the lag tolerance are chosen here, not taken from a
%   published source (parameters).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with the reviewed Python version
%   2026: Python fixed to read a column vector as one channel, as here;
%       results unchanged here.
%   2026-12-24: A lag leaving exactly the minimum number of sample pairs
%       is evaluated (the early exit rejected it, although the pair count
%       test accepts equality); same in Python.
%   2026 (v5.1.0): The candidate lags are the integers inside the tolerance
%       interval (the bounds were rounded outwards, so that e.g. the lags 2,
%       3 and 4 were searched for a lag of 3 at 8 % and the best lag could
%       lie outside the tolerance); an interval without an integer takes the
%       integer nearest to the lag; same in Python.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    lags {mustBeNumeric}
    opts.mask = []
    opts.band_hz {mustBeNumeric} = [3.0, 15.0]
    opts.tol_pct (1,1) double = 8.0
    opts.min_samples_ms (1,1) double = 500.0
    opts.nyquist_frac (1,1) double = 0.45
    opts.min_pairs (1,1) double = 4
end
opt = opts;
y = double(x);
if isvector(y)
    y = y(:)';
end
n = size(y, 2);
if isempty(opt.mask)
    m = false(1, n);
else
    m = logical(opt.mask(:)');
end
% Step 1: zero-phase band-pass, the upper edge kept below the Nyquist frequency.
if ~isempty(opt.band_hz)
    hi = min(opt.band_hz(2), opt.nyquist_frac * fs);
    sos = scipy_butter_sos(2, [opt.band_hz(1), hi], 'bandpass', fs);
    y = scipy_sosfiltfilt(sos, y);
end
good = ~m;
% Fewest unmasked pairs (samples) for a correlation (numpy rounding: half to even).
v = opt.min_samples_ms * fs / 1000.0;
nmin = max(double(opt.min_pairs), np_round(v));
lags = double(lags(:)');
corr = nan(1, numel(lags));
best_lag = nan(1, numel(lags));
for i = 1 : numel(lags)
    L = lags(i);
    % A lag that is not finite or below one sample gives NaN.
    if ~isfinite(L) || L < 1
        continue
    end
    % Step 2: every integer lag within tol_pct of L (at least one sample): the lower bound
    % rounded up and the upper bound down; the guard keeps a bound that is an integer up to
    % round-off (e.g. 25 * 1.08 = 27.000000000000004).
    guard = L * 1e-9;
    lo = max(1, ceil(L * (1.0 - opt.tol_pct / 100.0) - guard));
    hi = floor(L * (1.0 + opt.tol_pct / 100.0) + guard);
    if hi < lo % no integer within the tolerance (short or fractional lag): the nearest one
        lo = max(1, floor(L + 0.5));
        hi = lo;
    end
    best = -inf; bl = NaN;
    for l = lo : hi
        % Longer lags leave fewer than nmin sample pairs (n - l pairs at lag l).
        if l > n - nmin
            break
        end
        % Pairs (t, t + l) where neither sample is masked.
        g = good(1 : n - l) & good(1 + l : n);
        if sum(g) < nmin
            continue
        end
        a = y(:, 1 : n - l); a = a(:, g);
        b = y(:, 1 + l : n); b = b(:, g);
        % Multilead correlation, each channel's mean removed; a flat pair of segments is skipped.
        a = a - mean(a, 2);
        b = b - mean(b, 2);
        den = sqrt(sum(a(:) .* a(:)) * sum(b(:) .* b(:)));
        if den <= 0
            continue
        end
        val = sum(a(:) .* b(:)) / den;
        if val > best
            best = val; bl = l;
        end
    end
    if isfinite(best)
        corr(i) = best; best_lag(i) = bl;
    end
end
end
