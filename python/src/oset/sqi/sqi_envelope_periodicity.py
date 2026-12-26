"""
sqi_envelope_periodicity - Signal quality index: periodicity of the local energy envelope.

A channel that carries the ECG (or the fetal ECG) has an energy envelope that repeats at the
beat rate, so its spectrum is concentrated on the harmonics of that rate; noise channels have
a flat envelope spectrum. The index is the envelope spectrum on the first five beat-rate
harmonics relative to its mean; it is used to rank channels, e.g. the components of a source
separation of abdominal recordings.

Revision History:
    2019: First release
    2026: Renamed from ChannelIndex15; Python implementation. The unused threshold input
        removed (ChannelIndex15 still accepts it).
    2026: The harmonic bands are centered on the DFT bins of the harmonics (the 0-based bin was
        used as a 1-based index, one bin low), the bin of harmonic h is round(h*nfft*ff/fs),
        not h*round(nfft*ff/fs); DC is excluded from the bands and from the mean spectrum and
        the Nyquist bin is included.

Authors:
    Reza Sameni, 2019

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import filtfilt, mround
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search


def sqi_envelope_periodicity(x, ff, fs, wlen, guard):
    """Envelope spectrum around the first five beat-rate harmonics relative to its mean.

    For each channel:

    1. the power envelope is sqrt of the zero-phase moving average of x^2 over wlen samples
       (filtfilt of a wlen-sample boxcar);
    2. the beat rate is refined from the envelope peaks (peak_det_local_search at the expected
       rate ff): fs over the median peak spacing;
    3. the index is the mean magnitude of the envelope DFT over +/-guard bins around the bin
       nearest to each of the first five harmonics of the refined rate (bin
       round(h*T*f/fs) for harmonic h, T samples), divided by the mean magnitude of the
       positive frequencies up to fs/2. DC is excluded from both, since the DC of a positive
       envelope would dominate them; the Nyquist bin is included.

    Periodic (ECG-like) channels have larger indexes.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit: the index does not depend on
        it).
    ff : float
        Expected beat rate (Hz), e.g. 2.2 for a fetal heart rate of 132 bpm.
    fs : float
        Sampling frequency (Hz).
    wlen : int
        Power envelope window length (samples), e.g. about a QRS width.
    guard : int
        Half-width (DFT bins) of the band around each harmonic.

    Returns
    -------
    ind : ndarray
        Index of each channel (unitless). Each channel needs at least two envelope peaks (the
        refined rate is undefined otherwise and the function raises an error).
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    N, T = x.shape
    ind = np.zeros(N)
    for i in range(N):
        # Local RMS envelope: zero-phase moving average of the power (no delay between the
        # envelope peaks and the beats)
        env = np.sqrt(filtfilt(np.ones(wlen), [float(wlen)], x[i] ** 2))
        # Beat rate refined from the envelope peaks: fs over their median spacing (robust to a
        # few missed or extra peaks)
        peaks = np.ravel(peak_det_local_search(env, ff / fs, 1)[0])
        ff_updated = fs / np.median(np.diff(np.flatnonzero(peaks)))
        XX = np.abs(np.fft.fft(env, T))
        # Bands of +/- guard bins around the first five harmonics: the 0-based DFT bin of
        # harmonic h is round(h*T*ff_updated/fs)
        kk = np.concatenate([int(mround(h * T * ff_updated / fs)) + np.arange(-guard, guard + 1)
                             for h in range(1, 6)])
        # Positive frequencies up to Nyquist, without DC (bin 0): the DC of a positive envelope
        # would dominate both means
        kk = kk[(kk <= T // 2) & (kk >= 1)]
        # Harmonic share: mean spectrum on the harmonics over the mean spectrum
        ind[i] = np.mean(XX[kk]) / np.mean(XX[1:T // 2 + 1])
    return ind
