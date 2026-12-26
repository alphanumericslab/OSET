"""
t_wave_alternans_index - Beat-to-beat (ABAB) alternation of the T-wave amplitude in consecutive beats of a
multilead ECG.

    amplitude, share, n_beats = t_wave_alternans_index(x, fs, qrs_onsets, t_onsets, t_offsets)

T-wave alternans (TWA) is a beat-to-beat alternation of the ST-T amplitude or shape (ABAB pattern), a marker of
the risk of ventricular arrhythmia (Verrier et al. 2011). This is a simple time-domain estimate in the spirit of
the even/odd comparison of the guideline: for every beat and lead the T-wave amplitude is the mean of the signal
over the T window (T onset to T offset of the beat, inclusive) minus the mean over the `ref_ms` before the beat's
QRS onset (a local isoelectric reference that removes the baseline wander). Over the longest stretch of
consecutive usable beats (the first one on a tie), per lead: the alternans amplitude is half the absolute
difference between the mean amplitude of the even and of the odd beats, and the alternation share is the
fraction of successive amplitude differences whose sign alternates. The returned values are per lead; the
decision (amplitude and share limits) is the caller's.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: A negative T onset is clipped at sample 0 (it was read from the end of the record); a T window with no
        sample in the record gives NaN for that beat without a RuntimeWarning; a NaN or None in `usable` is read
        as False (NaN was True)
    2026 (v5.1.0): One channel given as a column (n x 1) is read as one channel, as in MATLAB (it was read as n
        channels of one sample and returned NaN for each)

Authors:
    Reza Sameni, 2026

References:
    R.L. Verrier, T. Klingenheben, M. Malik, et al., Microvolt T-wave alternans: physiological basis, methods of
    measurement, and clinical utility - consensus guideline by International Society for Holter and Noninvasive
    Electrocardiology, J Am Coll Cardiol 2011;58(13):1309-1324, doi:10.1016/j.jacc.2011.06.029: alternans as the
    ABAB beat-to-beat change of the T-wave amplitude (time-domain estimate, even/odd beats). The T window and the
    reference level are this function's own choices; the guideline does not prescribe them.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def t_wave_alternans_index(x, fs, qrs_onsets, t_onsets, t_offsets, usable=None, ref_ms=20.0, min_beats=6):
    """T-wave alternans amplitude and alternation share per lead.

    For every beat and lead the T-wave amplitude is the mean of the signal over the T window (T onset to T offset,
    inclusive) minus the mean over the `ref_ms` before the QRS onset. Over the longest stretch of consecutive usable
    beats, the alternans amplitude is half the absolute difference between the mean amplitudes of the even and the
    odd beats, and the share is the fraction of successive amplitude differences whose sign alternates (1 for a
    perfect ABAB pattern, about 2/3 for independent random fluctuations).

    Parameters
    ----------
    x : array_like
        ECG, channels x samples (a vector is one channel), any unit.
    fs : float
        Sampling frequency (Hz).
    qrs_onsets, t_onsets, t_offsets : array_like
        Per-beat 0-based sample indices (None or NaN when not delineated); a beat enters only when all three are
        finite and the T offset is after the T onset. Indices are truncated toward zero; the T window is clipped to
        the record.
    usable : array_like of bool, optional
        Beats that may enter (e.g. dominant, not noisy); NaN or None is read as False. Default all.
    ref_ms : float, optional
        Length (ms) of the reference window before the QRS onset (at least one sample). Default 20.
    min_beats : int, optional
        Fewest consecutive usable beats. Default 6.

    Returns
    -------
    amplitude : ndarray
        Alternans amplitude per lead (unit of x), NaN when fewer than `min_beats` beats. A beat of the stretch whose
        T window has no sample in the record makes it NaN.
    share : ndarray
        Share of alternating successive differences per lead (0-1); NaN likewise, or when the stretch has fewer
        than 3 beats. Differences involving a NaN amplitude count as not alternating.
    n_beats : int
        Number of beats of the stretch used.

    Examples
    --------
    TWA of a 12-lead Holter excerpt in uV from a delineation, dominant beats only:

    >>> amp, share, n = t_wave_alternans_index(x, fs, qrs_on, t_on, t_off, usable=is_dominant)  # doctest: +SKIP
    >>> suspect = (amp > 20) & (share > 0.8)  # illustrative limits, set by the caller  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    # Any vector (1-D, 1 x n or n x 1) is one channel, as in MATLAB.
    x = x.reshape(1, -1) if x.ndim <= 1 or 1 in x.shape else x
    nch, n = x.shape
    # Fiducials as float arrays, None read as NaN.
    f = lambda v: np.array([np.nan if u is None else float(u) for u in v], dtype=float)
    qo, to, tf = f(qrs_onsets), f(t_onsets), f(t_offsets)
    nb = qo.size
    # A beat enters only with all three fiducials and a T window of positive length.
    ok = np.isfinite(qo) & np.isfinite(to) & np.isfinite(tf) & (tf > to)
    if usable is not None:
        ok &= np.array([False if u is None or (isinstance(u, (float, np.floating)) and np.isnan(u)) else bool(u)
                        for u in np.asarray(usable, dtype=object).ravel()], dtype=bool)
    # Longest stretch of consecutive usable beats: the even/odd comparison needs an unbroken ABAB sequence.
    best, cur, start, bstart = 0, 0, 0, 0
    for i in range(nb):
        if ok[i]:
            if cur == 0:
                start = i
            cur += 1
            if cur > best:
                best, bstart = cur, start
        else:
            cur = 0
    amp = np.full(nch, np.nan)
    share = np.full(nch, np.nan)
    # Too short a stretch: no estimate (NaN).
    if best < min_beats:
        return amp, share, int(best)
    idx = range(bstart, bstart + best)
    # Reference window: the ref_ms (at least one sample) before the QRS onset, clipped at the start of the record.
    k = max(1, int(np.round(ref_ms * fs / 1000.0)))
    A = np.empty((nch, best))
    for m, i in enumerate(idx):
        a, b, q = max(int(to[i]), 0), min(int(tf[i]), n - 1), int(qo[i])  # T window clipped into the record
        # A QRS onset at sample 0 still has one reference sample (sample 0).
        ref = x[:, max(q - k, 0):max(q, 1)].mean(axis=1)
        if b < a:       # the T window has no sample in the record
            A[:, m] = np.nan
            continue
        # T amplitude: mean over the T window (ends included) above the reference level.
        A[:, m] = x[:, a:b + 1].mean(axis=1) - ref
    # Alternans amplitude: half the difference between the mean T amplitudes of the even and the odd beats.
    amp = 0.5 * np.abs(A[:, 0::2].mean(axis=1) - A[:, 1::2].mean(axis=1))
    # Alternation share: fraction of successive amplitude differences that change sign (ABAB); a zero difference
    # does not count as a change, nor does a NaN one. With fewer than 3 beats there is no pair of differences (NaN).
    d = np.diff(A, axis=1)
    alt = np.sign(d[:, 1:]) * np.sign(d[:, :-1]) < 0
    share = alt.mean(axis=1) if alt.shape[1] else np.full(nch, np.nan)
    return amp, share, int(best)
