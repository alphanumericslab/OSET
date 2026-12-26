"""
pvc_detect_beat_snr - Candidate premature ventricular contractions (PVC) of a single-lead ECG, from
the similarity of each beat to the median beat.

Revision History:
    2026 (v5.1.0): First version (under development: see the README of this folder).

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import imodwt, modwt
from oset.generic.events import event_snr, event_stacker


def pvc_detect_beat_snr(ecg, fs, peak_indexes, snr_threshold=10.0, snr_percentile=5.0, event_width=None,
                        band=(18.0, 49.0), wavelet="sym4"):
    """Candidate premature ventricular contractions (PVC), from the similarity of each beat to the median beat.

    Ectopic ventricular beats are wide and differ from the dominant beat. The wavelet scales of the
    normal QRS complexes are removed, which emphasizes the slow ventricular waveforms; the beats
    are windowed, normalized to unit variance and compared with their median beat. The beat SNR
    (event_snr) is the variance of the median beat over that of the residual of the beat. Beats
    with an SNR below both an absolute threshold and a percentile of the record are returned.

    Parameters
    ----------
    ecg : array_like
        Single-lead ECG (vector in any orientation, any units), with its baseline wander removed.
    fs : float
        Sampling frequency (Hz).
    peak_indexes : array_like of int
        R-peak indexes of all the beats, ectopic included (0-based).
    snr_threshold : float, optional
        Absolute SNR threshold (dB). Default 10.
    snr_percentile : float, optional
        Percentile (0 to 100) of the beat SNRs that a candidate must also be below; it is the
        largest percentage of beats that can be returned. Default 5; 100 disables it.
    event_width : int, optional
        Beat window (samples; an even value is increased by one). Default (None): the median RR
        interval.
    band : (float, float), optional
        Band removed (Hz), rounded to dyadic wavelet scales. Default (18, 49).
    wavelet : str, optional
        Mother wavelet. Default 'sym4'.

    Returns
    -------
    pvc_indexes : ndarray of int
        R-peak indexes of the candidate beats (0-based).
    beat_snr : ndarray
        SNR of every beat (dB).

    Notes
    -----
    A detector of atypical beats, not a diagnosis: noisy and aberrant beats are returned too. The
    method assumes that the ectopic beats are a minority.
    """
    ecg = np.asarray(ecg, dtype=float).ravel()
    peaks = np.asarray(peak_indexes, dtype=int).ravel()
    if peaks.size < 3:
        raise ValueError("At least three beats are needed.")
    if not 0 < band[0] < band[1]:
        raise ValueError("band must be an increasing pair of positive frequencies (Hz).")

    # Window of a typical beat: from one R-peak to the next
    if event_width is None:
        event_width = int(np.median(np.diff(peaks)))
    event_width = int(event_width) | 1

    # Dyadic scales that cover the band of the normal QRS
    top = max(1, int(round(np.log2(fs / min(band[1], fs / 2)))))
    bottom = int(round(np.log2(fs / band[0])))
    if top > bottom:
        raise ValueError("The band is too narrow or fs is too low.")

    # Scale j covers fs/2^(j+1) to fs/2^j: subtract the scales of the band
    w = np.asarray(modwt(ecg, wavelet, bottom))
    in_band = np.zeros_like(w)
    in_band[top - 1:bottom] = w[top - 1:bottom]

    # Without the sharp normal QRS, the wide ectopic complexes stand out
    y = ecg - np.ravel(imodwt(in_band, wavelet))

    # The taper reduces the influence of the neighboring beats
    beats = event_stacker(y, peaks, event_width)[0] * np.hamming(event_width)

    # Unit variance: compare the shapes, not the respiratory amplitude modulation
    sd = beats.std(axis=1, ddof=1, keepdims=True)
    beats = beats / np.where(sd > 0, sd, 1.0)

    # The normalized beats in a row are a signal with one event per event_width samples; the SNR is
    # against the median beat, which a minority of ectopic beats does not change
    centers = np.arange(len(beats)) * event_width + event_width // 2
    beat_snr = np.asarray(event_snr(beats.ravel(), centers, event_width)[0], dtype=float).ravel()

    # Both conditions: atypical for this record, and dissimilar in absolute terms
    pick = (beat_snr <= np.percentile(beat_snr, snr_percentile)) & (beat_snr < snr_threshold)
    return peaks[pick], beat_snr
