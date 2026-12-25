"""
wave_synchrony_index - How well a wave of an average beat is time-locked to the
beats it was averaged from.

Revision History:
    2026: First release (ecg-diagnosis project, R90); PTB-XL check of the P-wave correlations in the same round

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def wave_synchrony_index(x, positions, template, center, onset, offset):
    """How well a wave of an average beat is time-locked to the beats it was averaged from.

    Typical question: is the P wave of a median beat a real P wave conducted with every QRS, or the residue of
    fibrillatory or dissociated atrial activity that the averaging did not fully cancel? For the segment
    [onset, offset] of the average beat (multilead, each lead minus its segment mean), the same segment is cut from
    every beat at its alignment sample (no lag search, no margin), and two indices are returned:

    - the median over the beats of the multilead correlation coefficient of the beat's segment with the average
      segment;
    - the ratio of the average segment's energy to the mean energy of the beats' segments.

    A wave locked to the alignment sample is the same in every beat, so it survives the averaging and both indices
    are close to 1. Activity not locked to it averages out: the average segment is small and uncorrelated with each
    beat's segment, while each beat's segment is not small. Under a signal-plus-independent-noise model with
    signal-to-noise ratio SNR per beat, the energy ratio tends to about SNR/(1 + SNR) for many beats. On PTB-XL,
    P waves of sinus rhythm gave correlations of 0.76-0.97 and the P segments of atrial fibrillation 0.0-0.34.

    Parameters
    ----------
    x : array_like
        ECG, channels x samples (a 1-D vector is one channel), the signal the average beat was built from, any
        unit.
    positions : array_like of int
        0-based alignment sample of every beat (corresponds to ``center``).
    template : array_like
        Channels x samples average beat (same unit as `x`).
    center : int
        0-based alignment sample of the average beat.
    onset, offset : int
        0-based samples of the wave's segment on the average beat (inclusive).

    Returns
    -------
    corr : float
        Median correlation coefficient of the beats' segments with the average segment
        (NaN when no beat has the segment inside the record).
    energy_ratio : float
        Energy of the average segment divided by the mean energy of the beats' segments (unitless; NaN when no
        beat is used or the beats' segments are flat).
    n : int
        Number of beats used (those whose segment lies inside the record).

    References
    ----------
    No printed source defines the index (it applies time-locked averaging); compare the GE description of
    "asynchronous P wave activity" for which no P onset is defined:

    GE Healthcare. Marquette 12SL ECG Analysis Program, Physician's Guide, 2056246-002C (12SL v23, Rev C, 2019),
    p. 196 (PDF page index).

    Examples
    --------
    Is the P wave of the median beat locked to the QRS? (12-lead ECG, 12 x N, sampled at ``fs``; P segment
    ``p_on`` ... ``p_off`` on the median beat, 0-based):

    >>> _, r = peak_det_local_search(ecg[1], 1.2 / fs)  # doctest: +SKIP
    >>> pre = round(0.3 * fs)  # doctest: +SKIP
    >>> beat, _ = avg_beat_multilead(ecg, r, pre, round(0.5 * fs))  # doctest: +SKIP
    >>> c, er, n = wave_synchrony_index(ecg, r, beat, pre, p_on, p_off)  # doctest: +SKIP
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    tpl = np.atleast_2d(np.asarray(template, dtype=float))
    # The segment relative to the alignment sample, and the average segment minus its mean per lead
    a, b = int(onset) - int(center), int(offset) - int(center)
    t = tpl[:, int(onset):int(offset) + 1]  # offset inclusive
    t = t - t.mean(axis=1, keepdims=True)
    et = float(np.sum(t * t))
    cors, ens = [], []
    # Same segment of every beat at its alignment sample (no lag search); beats whose segment leaves the record are
    # skipped. A flat segment correlates 0.
    for p in np.asarray(positions, dtype=int).ravel():
        if p + a < 0 or p + b >= x.shape[1]:
            continue
        s = x[:, p + a:p + b + 1]
        s = s - s.mean(axis=1, keepdims=True)
        es = float(np.sum(s * s))
        ens.append(es)
        cors.append(float(np.sum(s * t) / np.sqrt(es * et)) if es > 0 and et > 0 else 0.0)
    if not cors:
        return float("nan"), float("nan"), 0
    # Median correlation over the beats; energy of the average over the mean energy of the beats
    return float(np.median(cors)), (et / float(np.mean(ens)) if np.mean(ens) > 0 else float("nan")), len(cors)
