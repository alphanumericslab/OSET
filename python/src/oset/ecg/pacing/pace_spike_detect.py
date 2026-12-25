"""
pace_spike_detect - Detection of artificial pacemaker stimuli (pace spikes) in a
multichannel surface ECG.

A pacemaker stimulus lasts 0.1 to 2 ms (often 0.2-0.5 ms), much less than any wave of
cardiac origin (a QRS component lasts 10 ms or more). On the body surface it is a
narrow, steep deflection seen at the same instant in most leads. The detector takes
the residual of each channel after a short sliding median filter (a median over
`median_ms`, which removes a deflection narrower than half the window and leaves the
cardiac waves almost unchanged: on a QRS slope the residual is at most about one sample
step) and marks the instants where the residual exceeds `amp_th` in at least
`min_channels` channels at once (each channel's residual magnitude is taken as its
largest over the sample and its two neighbours, since the recorder's anti-alias filter
smears a stimulus over one or two samples). Instants at most `merge_ms` apart are one
stimulus; its sample is the candidate instant with the largest residual energy summed
over the channels.

Sampling limit: at 500 Hz (2 ms per sample, the rate of most resting ECG machines and
of PTB-XL) a stimulus shorter than one sample is seen only through the recorder's
anti-alias filter, smeared over one or two samples and reduced in amplitude, or not at
all; the detector finds only stimuli that leave such a trace (Fairweather et al. 2007:
'artificial electronic pacing stimuli can be as brief as 0.2 ms, so many are not
detected and displayed' at 500 samples/s; Jennings et al. 2009: 46 of 63 paced ECGs
correct at 500 samples/s, 62 of 63 at 32,000 samples/s). The two stimuli of a
biventricular pacemaker, 2-11 ms apart (Fairweather et al. 2007), are resolved only
when they are more than `merge_ms` apart. Signals recorded by machines that remove or
replace the spikes before storing the samples cannot be analysed this way.

Revision History:
    2026: First release (ecg-diagnosis project); moved to OSET, with a MATLAB port kept
        in sync.

Authors:
    Reza Sameni, 2026: Python version and MATLAB port

References:
    J. A. A. Fairweather, P. Johnston, S. Luo, P. W. Macfarlane, Computer analysis of
    implanted cardiac pacemaker rhythm, Computers in Cardiology 2007;34:193-196,
    doi:10.1109/CIC.2007.4745454.
    M. Jennings, B. Devine, S. Luo, P. W. Macfarlane, Enhanced software based detection
    of implanted cardiac pacemaker stimuli, Computers in Cardiology 2009;36:833-836.
    S. Luo, P. Johnston, W. Hong, Performance study of digital pacer spike detection as
    sampling rate changes, Computers in Cardiology 2008;35:349-352
    (cited by Jennings et al. 2009), doi:10.1109/CIC.2008.4749050.
    AAMI EC11 / IEC 60601-2-25: diagnostic electrocardiographs must indicate pacemaker
    pulses of 0.1 to 2 ms width (the test ranges of the standards; not a detection
    rule).
    GE Healthcare, Marquette 12SL ECG Analysis Program, Physician's Guide, 2056246-002C
    (12SL v23, Rev C, 2019), p. 22 (PDF page index): pacemaker artifact as "large
    amplitude spikes (greater than 1000 µV) or lower amplitude spikes (greater than
    250 µV) that pass further scrutiny".

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.ndimage import median_filter


def pace_spike_detect(x, fs, amp_th=250.0, min_channels=3, median_ms=10.0, merge_ms=4.0, min_median_samples=3):
    """Pace spikes of a multichannel ECG (method in the module docstring).

    Parameters
    ----------
    x : array_like
        Channels x samples, in µV, as recorded (no low-pass filtering beyond the
        recorder's; a 1-D array is one channel). Pass linearly independent leads (e.g. I, II, V1-V6): a derived lead
        repeats the spike of the leads it is computed from.
    fs : float
        Sampling frequency (Hz).
    amp_th : float, optional
        Smallest residual (µV) of a spike in one channel. Default 250 µV (chosen on
        PTB-XL 500 Hz records; it equals the lower spike amplitude printed in the GE
        12SL Physician's Guide, p. 22).
    min_channels : int, optional
        Smallest number of channels in which the spike exceeds `amp_th` at the same
        instant (within one sample); all channels when `x` has fewer. Default 3.
    median_ms : float, optional
        Length of the sliding median (ms), rounded (half to even) to samples, at least
        `min_median_samples`, then made odd. Default 10 ms (5 samples at 500 Hz).
    merge_ms : float, optional
        Detections at most this far apart (ms, rounded to samples; at least one sample) are
        one spike. Default 4 ms.
    min_median_samples : int, optional
        Smallest length of the sliding median (samples), before it is made odd. Default 3.

    Returns
    -------
    spikes : ndarray of int
        0-based sample index of each spike (empty when none is found).
    amplitude : ndarray
        Channels x spikes: the signed residual (µV) of each channel at each spike (the
        largest-magnitude residual within one sample of the spike).
    extent : ndarray of int
        2 x spikes: the first and last 0-based sample of each spike (the samples, merged as
        above, where the residual exceeds `amp_th` in `min_channels` channels).
    residual : ndarray
        Channels x samples: the residual after the sliding median (µV).
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    n_ch, n = x.shape
    # Odd median length in samples (at least min_median_samples), so the window is centred on the sample.
    w = max(min_median_samples, int(np.round(median_ms * fs / 1000.0)))
    if w % 2 == 0:
        w += 1
    # Residual after the sliding median: the narrow spikes stand out, the cardiac waves nearly vanish.
    residual = x - median_filter(x, size=(1, w), mode="nearest")
    a = np.abs(residual)
    # Within one sample: the largest magnitude of the sample and its two neighbours (the recorder's anti-alias filter
    # smears a spike over one or two samples, so the channels may peak one sample apart).
    a1 = a.copy()
    a1[:, 1:] = np.maximum(a1[:, 1:], a[:, :-1])
    a1[:, :-1] = np.maximum(a1[:, :-1], a[:, 1:])
    # A spike instant: above amp_th in at least min_channels channels (all channels when there are fewer).
    hits = (a1 > amp_th).sum(axis=0) >= min(min_channels, n_ch)
    cand = np.flatnonzero(hits)
    if cand.size == 0:
        return np.zeros(0, dtype=int), np.zeros((n_ch, 0)), np.zeros((2, 0), dtype=int), residual
    # Instants at most merge_ms apart (at least one sample) are one spike; its sample has the largest residual energy
    # summed over the channels.
    gap = max(1, int(np.round(merge_ms * fs / 1000.0)))
    groups = np.split(cand, np.flatnonzero(np.diff(cand) > gap) + 1)  # +1: a group starts after each gap
    energy = (residual ** 2).sum(axis=0)
    spikes = np.array([g[np.argmax(energy[g])] for g in groups], dtype=int)
    extent = np.array([[g[0] for g in groups], [g[-1] for g in groups]], dtype=int)
    # Signed amplitude per channel: the residual of largest magnitude within one sample of the spike.
    amplitude = np.zeros((n_ch, spikes.size))
    for j, s in enumerate(spikes):
        lo, hi = max(s - 1, 0), min(s + 2, n)
        seg = residual[:, lo:hi]
        amplitude[:, j] = seg[np.arange(n_ch), np.argmax(np.abs(seg), axis=1)]
    return spikes, amplitude, extent, residual
