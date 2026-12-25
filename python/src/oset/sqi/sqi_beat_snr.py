"""
sqi_beat_snr - Signal quality index: signal-to-noise ratio (dB) of the ensemble of
beats of each channel, with the beats given.

The beats (windows around the given R peaks) of each channel are stacked; the mean
beat is the signal and the deviation of each beat from it the noise. The index is
10 log10(P_signal / P_noise), where P_signal is the mean power of the mean beat minus
the share of the noise that remains in a mean of N beats (P_noise / N), and P_noise is
the mean power of the deviations, corrected for the N - 1 degrees of freedom. Higher
is better; noise that is not locked to the beats (muscle artifact, mains, baseline
wander left after filtering, electrode motion) lowers it, and so does beat-to-beat
variability of the waveform itself (e.g. respiration, alternans). Unlike the ranking
indexes of oset.sqi, the index takes the R peaks from the caller (one set for all
channels) and is on an absolute scale (dB).

    snr_db, n_beats = sqi_beat_snr(x, peaks, fs)

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: A column vector (samples x 1) is one channel, as in MATLAB (it was samples channels).

Authors:
    Reza Sameni, 2026

References:
    G. D. Clifford, J. Behar, Q. Li, I. Rezek, Signal quality indices and data fusion
    for determining clinical acceptability of electrocardiograms, Physiological
    Measurement 2012;33(9):1419-1433, doi:10.1088/0967-3334/33/9/1419 (beat-based
    signal quality indices of the 12-lead ECG).
    L. Sornmo, P. Laguna, Bioelectrical Signal Processing in Cardiac and Neurological
    Applications, Elsevier 2005, chapter 4 (ensemble averaging: the noise power of a
    mean of N beats falls as 1/N).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def sqi_beat_snr(x, peaks, fs, pre_ms=250.0, post_ms=450.0):
    """Ensemble-average SNR of each channel (dB), with the beats given.

    The beats (windows of ``pre_ms`` before to ``post_ms`` after each R peak) are stacked; each
    beat is taken about its own mean, the mean beat is the signal and the deviation of each beat
    from it the noise. With N beats, P_noise is the power of the deviations divided by N - 1
    degrees of freedom, and P_signal the power of the mean beat minus the P_noise / N of noise
    that remains in a mean of N beats; the index is 10 log10(P_signal / P_noise). See the module
    docstring for the interpretation and the references.

    Parameters
    ----------
    x : array_like
        Channels x samples, baseline wander removed; a vector (1-D, row or column) is one channel.
        Any amplitude unit: the SNR does not depend on it.
    peaks : array_like of int
        0-based R-peak samples of the beats to use (e.g. the beats of the dominant
        shape), any shape (flattened); beats whose window leaves the signal are skipped.
    fs : float
        Sampling frequency (Hz).
    pre_ms, post_ms : float, optional
        Window of each beat before and after its R peak (ms). Defaults 250 and 450.

    Returns
    -------
    snr_db : ndarray
        Per channel, the SNR in dB; NaN with fewer than 3 beats (or for identical beats
        without power), -inf when the mean beat carries no power above the noise, +inf for
        identical beats with power.
    n_beats : int
        Number of beats used.
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    if 1 in x.shape:                      # a vector, any orientation, is one channel
        x = x.reshape(1, -1)
    n_ch, n = x.shape
    # Beat window in samples; beats whose window leaves the record are dropped.
    pre, post = int(np.round(pre_ms * fs / 1000.0)), int(np.round(post_ms * fs / 1000.0))
    pk = np.asarray(peaks, dtype=int).ravel()
    pk = pk[(pk - pre >= 0) & (pk + post < n)]
    nb = pk.size
    snr = np.full(n_ch, np.nan)
    # Fewer than 3 beats: no SNR (NaN).
    if nb < 3:
        return snr, nb
    # Beats x window-samples index matrix, one row per beat.
    idx = pk[:, None] + np.arange(-pre, post + 1)[None, :]
    for c in range(n_ch):
        b = x[c][idx]
        # Each beat is taken about its own mean, so an offset between beats does not count as noise.
        b = b - b.mean(axis=1, keepdims=True)
        # Signal: the mean beat. Noise: the deviations from it; their power is divided by N - 1 (not N), since the
        # mean beat is estimated from the same N beats.
        m = b.mean(axis=0)
        p_noise = np.sum((b - m) ** 2) / ((nb - 1) * b.shape[1])
        # The mean of N beats still carries P_noise / N of noise power; it is subtracted from the mean beat's power.
        p_sig = np.mean(m ** 2) - p_noise / nb
        # Identical beats: +inf when they carry power, NaN when they are flat. No signal power above the noise: -inf.
        if p_noise == 0:
            snr[c] = np.inf if p_sig > 0 else np.nan
        elif p_sig <= 0:
            snr[c] = -np.inf
        else:
            snr[c] = 10.0 * np.log10(p_sig / p_noise)
    return snr, nb
