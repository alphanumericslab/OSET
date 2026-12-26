"""
masked_lag_correlation - Self-similarity of a multilead signal at given lags, over
the samples outside a mask: the normalized multilead correlation between the
signal and itself shifted by each lag (best lag within a tolerance), computed
only where neither sample is masked.

Used to tell atrial activity that repeats at a fraction of the ventricular cycle
across the whole cardiac cycle, including the ST-T segment (e.g. the flutter waves
of 2:1 atrial flutter, one hidden in the T wave: a high correlation at half the RR
interval), from P waves that repeat only once per cycle (sinus tachycardia: the
signal shifted by half the RR interval puts the T wave over the P wave and the
TP segment, a low correlation). The QRS complexes are masked; the T waves are left
in on purpose, since the waves hidden in them are what is sought.

1. Every channel is band-passed (`band_hz`, zero-phase Butterworth of order 2).
2. For every lag L (in samples) and every candidate lag l within `tol_pct` of L (the integers
   in [L (1 - tol_pct/100), L (1 + tol_pct/100)]; when this interval holds no integer, as for
   short or fractional lags, the integer nearest to L):
   r(l) = sum_c sum_t a_c(t) b_c(t) / sqrt(sum a^2 sum b^2), with a_c(t) = y_c(t),
   b_c(t) = y_c(t + l) over the samples t where neither t nor t + l is masked,
   each channel's a and b with their mean removed; the result for L is the largest
   r(l).

Lags are in samples (sampling frequency `fs`, Hz); a lag with too few unmasked
sample pairs, or not finite, or below one sample, gives NaN.

Revision History:
    2026: First release (ecg-diagnosis project); comments and help text reviewed
    2026: A column vector (n, 1) is one channel, as in MATLAB (it was read as n one-sample channels)
    2026-12-24: A lag leaving exactly the minimum number of sample pairs is evaluated (the early
        exit rejected it, although the pair count test accepts equality)
    2026 (v5.1.0): The candidate lags are the integers inside the tolerance interval (the bounds
        were rounded outwards, so that e.g. the lags 2, 3 and 4 were searched for a lag of 3 at
        8 % and the best lag could lie outside the tolerance); an interval without an integer
        takes the integer nearest to the lag

Authors:
    Reza Sameni, 2026

References:
    Bollmann A, Husser D, Mainardi L, et al. Analysis of surface electrocardiograms in
    atrial fibrillation: techniques, research, and clinical applications. Europace
    2006;8(11):911-926. doi:10.1093/europace/eul113 (atrial cycle length of the
    surface ECG from the periodicity of the atrial signal).
    M. Fatemi, An Overview of Electrocardiography: Devices, Features and Diagnosis
    (Emory report, 2016), p. 70 (PDF page index) (flutter: 'Rapid regular atrial
    undulations (flutter or "F" waves) usually at a rate of 240-340 bpm').
    The band and the lag tolerance are chosen here, not taken from a published source
    (parameters).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import butter, sosfiltfilt


def masked_lag_correlation(x, fs, lags, mask=None, band_hz=(3.0, 15.0), tol_pct=8.0, min_samples_ms=500.0,
                           nyquist_frac=0.45, min_pairs=4):
    """Multilead self-similarity at given lags, outside a mask.

    Parameters
    ----------
    x : array_like
        Channels x samples signal (e.g. the ECG leads where atrial activity is seen), or a vector (1-D, row or
        column: one channel).
    fs : float
        Sampling frequency (Hz).
    lags : array_like of float
        Lags (in samples) to test.
    mask : array_like of bool, optional
        Samples excluded from the correlation (e.g. the QRS intervals).
    band_hz : tuple of float, optional
        Band-pass before the correlation (Hz); None: no filter. Default (3, 15).
    tol_pct : float, optional
        Every lag is searched within this percentage of its value: the candidates are the
        integer lags in [L (1 - tol_pct/100), L (1 + tol_pct/100)], or the integer nearest to L
        (half up) when there is none in that interval. Default 8.
    min_samples_ms : float, optional
        Fewest unmasked sample pairs (as a duration, ms) for a result. Default 500.
    nyquist_frac : float, optional
        The band's upper edge is at most this fraction of fs (unitless). Default 0.45.
    min_pairs : int, optional
        Fewest unmasked sample pairs (count) for a result, whatever `min_samples_ms` gives. Default 4.

    Returns
    -------
    corr : ndarray
        Per lag the best normalized multilead correlation (NaN when not enough unmasked
        samples or the lag exceeds the signal).
    best_lag : ndarray
        Per lag the integer lag (samples) at which it was found (NaN as above): within
        `tol_pct` of the requested lag, or the nearest integer when no integer is.

    Examples
    --------
    2:1 flutter test: correlation at half the RR interval (rr, s), QRS samples masked:

    >>> c, _ = masked_lag_correlation(ecg, fs, [rr * fs / 2], mask=qrs_mask)  # doctest: +SKIP
    """
    y = np.atleast_2d(np.asarray(x, dtype=float))
    if y.shape[1] == 1 and y.shape[0] > 1:
        y = y.T  # a column vector is one channel (as MATLAB)
    _nch, n = y.shape
    m = np.zeros(n, dtype=bool) if mask is None else np.asarray(mask, dtype=bool).ravel()
    # Step 1: zero-phase band-pass, the upper edge kept below the Nyquist frequency.
    if band_hz is not None:
        hi = min(band_hz[1], nyquist_frac * fs)
        sos = butter(2, [band_hz[0], hi], btype="bandpass", fs=fs, output="sos")
        y = sosfiltfilt(sos, y, axis=1)
    good = ~m
    # Fewest unmasked pairs (samples) for a correlation (numpy rounding: half to even).
    nmin = max(min_pairs, int(np.round(min_samples_ms * fs / 1000.0)))
    lags = np.atleast_1d(np.asarray(lags, dtype=float))
    corr = np.full(lags.size, np.nan)
    blag = np.full(lags.size, np.nan)
    for i, L in enumerate(lags):
        # A lag that is not finite or below one sample gives NaN.
        if not np.isfinite(L) or L < 1:
            continue
        # Step 2: every integer lag within tol_pct of L (at least one sample): the lower bound
        # rounded up and the upper bound down; the guard keeps a bound that is an integer up to
        # round-off (e.g. 25 * 1.08 = 27.000000000000004).
        guard = L * 1e-9
        lo = max(1, int(np.ceil(L * (1.0 - tol_pct / 100.0) - guard)))
        hi = int(np.floor(L * (1.0 + tol_pct / 100.0) + guard))
        if hi < lo:  # no integer within the tolerance (short or fractional lag): the nearest one
            lo = hi = max(1, int(np.floor(L + 0.5)))
        best, bl = -np.inf, np.nan
        for l in range(lo, hi + 1):
            # Longer lags leave fewer than nmin sample pairs (n - l pairs at lag l).
            if l > n - nmin:
                break
            # Pairs (t, t + l) where neither sample is masked.
            g = good[:-l] & good[l:]
            if g.sum() < nmin:
                continue
            a = y[:, :-l][:, g]
            b = y[:, l:][:, g]
            # Multilead correlation, each channel's mean removed; a flat pair of segments is skipped.
            a = a - a.mean(axis=1, keepdims=True)
            b = b - b.mean(axis=1, keepdims=True)
            den = np.sqrt(np.sum(a * a) * np.sum(b * b))
            if den <= 0:
                continue
            v = float(np.sum(a * b) / den)
            if v > best:
                best, bl = v, l
        if np.isfinite(best):
            corr[i], blag[i] = best, bl
    return corr, blag
