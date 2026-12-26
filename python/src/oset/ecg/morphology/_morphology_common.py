"""
_morphology_common - Private helpers of oset.ecg.morphology: index handling, smoothing, the reference
level of a beat and the split of a segment into deflections (waves) of one sign.

The shape functions of oset.ecg.morphology work on one lead of an average beat in microvolts, with sample indices
0-based. These helpers give them a common way to turn a fiducial point into a valid index, a duration in ms into a
number of samples, to smooth a beat without shifting it (centered moving average) and to split a stretch of the beat
into one-signed deflections against a reference level.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: split_signed and beat_array raise ValueError("beat contains NaN") on a NaN sample (a NaN broke the sign
          split silently); the public morphology functions check their beat with beat_array
    2026: level_at gives NaN for a missing point (it raised TypeError)
    2026: beat_array accepts a 2-D row or column vector (an N x 1 beat raised "object too deep")
    2026 (v5.1.0): smooth sums the window and divides once (it multiplied every sample by 1/w first), so the
          average of integer-valued samples is exact and equal in MATLAB and Python; split_signed reads a sample
          within ZERO_TOL_UV of the level as on the level (its sign was that of the round-off). WaveWindowError:
          the ValueError of a wave window that is missing or too short (p_wave_notches, t_wave_morphology,
          qrs_wave_segments), which the 12-lead detectors read as "lead not measured"

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from itertools import pairwise

import numpy as np

NAN_BEAT_MESSAGE = "beat contains NaN"
#: uV: a sample of a segment within this distance of its reference level is on the level (sign 0) in split_signed.
#: A numerical tolerance, not a physiological one: far above the round-off of a smoothed level in uV (about 1e-12)
#: and far below any amplitude threshold
ZERO_TOL_UV = 1e-9


class WaveWindowError(ValueError):
    """The wave window given to a morphology function is missing, outside the beat or too short to measure.

    A ValueError (the callers that catch ValueError are not affected); the 12-lead detectors read it as "this lead
    is not measured" and go on with the other leads.
    """


def beat_array(x):
    """Return the beat as a float array, refusing a beat with a NaN sample.

    This is the entry check of the public morphology functions: a NaN sample has no sign or level, so the beat is not
    measured (never guessed).

    Parameters
    ----------
    x : array_like
        The beat (µV).

    Returns
    -------
    numpy.ndarray
        `x` as float (a 2-D row or column vector is flattened to 1-D).

    Raises
    ------
    ValueError
        "beat contains NaN" when a sample is NaN.
    """
    x = np.asarray(x, dtype=float)
    if x.ndim > 1 and sum(d > 1 for d in x.shape) <= 1:
        x = x.ravel()  # a row or column vector (e.g. N x 1) is one beat, as in MATLAB
    if np.isnan(x).any():
        raise ValueError(NAN_BEAT_MESSAGE)
    return x


def as_index(i, n):
    """Round a (possibly fractional) sample index and clip it into [0, n-1].

    Parameters
    ----------
    i : float or None
        Sample index (0-based); fractional values are rounded.
    n : int
        Length of the signal.

    Returns
    -------
    int or None
        The index in [0, n-1]; None when `i` is None, not a number or not finite (a missing fiducial point).
    """
    if i is None:
        return None
    try:
        v = float(i)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(v):
        return None
    return int(min(max(int(np.round(v)), 0), n - 1))


def n_of(ms, fs):
    """Number of samples in `ms` milliseconds at `fs` Hz (rounded, at least 0)."""
    return max(int(np.round(float(ms) * fs / 1000.0)), 0)


def smooth(x, fs, win_ms):
    """Centered moving average over `win_ms` milliseconds.

    The beat is smoothed by a rectangular (boxcar) window of `win_ms` ms, used to suppress residual noise before the
    shape tests. The window has an odd number of samples so that it is centered and does not shift the waves; the
    edges are extended by reflection (without repeating the edge sample) so that the output has the length of the
    input and the ends are not pulled toward zero. A window of 0 or 1 sample, or a signal shorter than the window,
    returns a copy. The window is summed and the sum divided once by its length, so that the average of
    integer-valued samples (a recorded beat, a recording in integer uV) is exact and a level that falls on a
    threshold is not decided by round-off.

    Parameters
    ----------
    x : array_like
        Signal.
    fs : float
        Sampling frequency (Hz).
    win_ms : float
        Window length (ms).

    Returns
    -------
    numpy.ndarray
        The smoothed signal, same length as `x`.
    """
    x = np.asarray(x, dtype=float)
    w = n_of(win_ms, fs)
    # A window of at most one sample does not smooth.
    if w <= 1:
        return x.copy()
    # An odd width keeps the window centered on its sample.
    if w % 2 == 0:
        w += 1
    h = w // 2
    # The reflection needs h samples beside each edge sample.
    if x.size <= 2 * h:
        return x.copy()
    xp = np.concatenate([x[h:0:-1], x, x[-2:-h - 2:-1]])  # reflection of h samples at each edge
    return np.convolve(xp, np.ones(w), mode="valid") / w  # sum first, one division: exact for integer samples


def level_at(x, i, fs, half_ms=0.0):
    """Reference level at sample `i`: the sample itself, or the mean over +-`half_ms` ms around it.

    Parameters
    ----------
    x : array_like
        Signal (µV).
    i : float or None
        Sample index (0-based; rounded and clipped into the signal); a missing point (None or NaN) gives NaN.
    fs : float
        Sampling frequency (Hz).
    half_ms : float
        Half-width of the averaging window (ms); 0: the sample alone.

    Returns
    -------
    float
        The level (µV).
    """
    n = len(x)
    i = as_index(i, n)
    if i is None:  # missing point
        return float("nan")
    h = n_of(half_ms, fs)
    lo, hi = max(i - h, 0), min(i + h + 1, n)  # + 1: stop-exclusive; both ends clipped into the signal
    return float(np.mean(x[lo:hi]))


def split_signed(y, start, min_amp, drop_edge=False):
    """Split `y` (signal minus reference level) into deflections of one sign.

    Pieces between zero crossings whose peak |y| is below `min_amp` do not count; neighboring pieces of the same
    sign separated only by such pieces form one deflection (a small dip of the other sign does not split a wave).
    With `drop_edge`, a piece whose extreme lies on the first or last sample (it does not turn back inside the
    segment: a level, not a wave) does not count. A sample within ``ZERO_TOL_UV`` (1e-9 µV) of the level is on the
    level (sign 0): its sign would be that of the round-off of the level.

    Parameters
    ----------
    y : array_like
        Segment of the signal minus its reference level (µV).
    start : int
        Index of the segment's first sample in the full signal; the returned indices are offset by it.
    min_amp : float
        Smallest peak |y| of a piece that counts (µV).
    drop_edge : bool
        Drop pieces whose extreme is on the segment's first or last sample.

    Returns
    -------
    list of dict
        One dict per deflection, in time order, with keys sign (+1/-1), start, end (inclusive), peak (indices in
        the full signal, 0-based) and amp (signed y at the peak, µV). Empty for an empty segment.

    Raises
    ------
    ValueError
        "beat contains NaN" when a sample of `y` is NaN.
    """
    y = np.asarray(y, dtype=float)
    if y.size == 0:
        return []
    if np.isnan(y).any():
        raise ValueError(NAN_BEAT_MESSAGE)
    # Runs of constant sign: each run ends where the sign changes (or at the end of the segment).
    s = np.sign(y)
    s[np.abs(y) <= ZERO_TOL_UV] = 0  # on the level up to round-off
    pieces, i0 = [], 0
    for i in range(1, len(y) + 1):
        if i == len(y) or s[i] != s[i0]:
            seg = y[i0:i]
            k = int(np.argmax(np.abs(seg)))
            pieces.append([int(s[i0]), i0, i - 1, i0 + k, float(seg[k])])  # end inclusive: the run stops before i
            i0 = i
    last = len(y) - 1
    # a piece: [sign, start, end, peak, amp] (fields 0-4)
    # Keep the pieces that are neither zero, nor below min_amp, nor (with drop_edge) peaking on an edge sample.
    counted = [p for p in pieces if p[0] != 0 and abs(p[4]) >= min_amp  # field 4 (amp)
               and not (drop_edge and (p[3] == 0 or p[3] == last))]  # field 3 (peak)
    # Merge consecutive kept pieces of the same sign: the small pieces between them were dropped above.
    out = []
    for p in counted:
        if out and out[-1]["sign"] == p[0]:
            q = out[-1]
            q["end"] = p[2] + start
            if abs(p[4]) > abs(q["amp"]):  # field 4 (amp)
                q["peak"], q["amp"] = p[3] + start, p[4]  # fields 3 and 4 (peak, amp)
        else:
            out.append({"sign": p[0], "start": p[1] + start, "end": p[2] + start, "peak": p[3] + start, "amp": p[4]})  # the piece's fields
    return out


def local_extrema(y):
    """Indices of the strict local maxima and minima of `y`.

    Flat runs are skipped by working on the non-zero differences only, so a plateau that is a maximum or a minimum
    is reported once, at its middle.

    Parameters
    ----------
    y : array_like
        Signal.

    Returns
    -------
    maxima, minima : numpy.ndarray of int
        0-based indices into `y`.
    """
    y = np.asarray(y, dtype=float)
    d = np.diff(y)
    nz = np.flatnonzero(d != 0)
    maxima, minima = [], []
    # Consecutive non-zero differences of opposite sign bracket an extremum; between them lies a flat run (if any).
    for a, b in pairwise(nz):
        if d[a] > 0 > d[b]:
            maxima.append((a + 1 + b) // 2)  # middle of the plateau y[a + 1 .. b]
        elif d[a] < 0 < d[b]:
            minima.append((a + 1 + b) // 2)  # middle of the plateau y[a + 1 .. b]
    return np.array(maxima, dtype=int), np.array(minima, dtype=int)
