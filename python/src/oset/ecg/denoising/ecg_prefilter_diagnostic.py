"""
ecg_prefilter_diagnostic - Diagnostic-grade ECG pre-filter: zero-phase linear high-pass for baseline
wander and an optional zero-phase mains notch, designed not to distort the ST segment.

Revision History:
    2026: First release (ecg-diagnosis project), built on
        oset.generic.filters.butterworth_filter_zero_phase and notch_filter_iir (bitwise identical
        output). A column vector is one channel; a mains frequency not notched is reported as such;
        notch padding at most N - 1 samples; an empty record is returned empty; hp_order (an
        integer >= 1) and hp_cutoff are checked.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np
from scipy.signal import welch

from oset.generic.filters.butterworth_filter_zero_phase import butterworth_filter_zero_phase
from oset.generic.filters.notch_filter_iir import notch_filter_iir


def _line_db(x, fs, f0):
    """Power at f0 above the median power of the bins 2-6 Hz away (dB), averaged over channels.

    Welch spectrum (scipy defaults: Hann window of at most 4 s, 50 % overlap, constant detrend,
    one-sided density) of x (channels x samples). Returns -inf when no background bin exists or
    the power at f0 is not positive.
    """
    # Welch spectrum averaged over channels; segments of at most 4 s (0.25 Hz bins).
    nper = int(np.floor(min(x.shape[1], 4 * fs) + 1e-9))  # samples: at most 4 s
    f, p = welch(x, fs=fs, nperseg=nper, axis=1)
    p = np.mean(p, axis=0)
    # The line's power: the largest of the bin nearest f0 and its two neighbours (f0 may fall between bins); the
    # background: the median of the bins 2 to 6 Hz away on either side.
    k = int(np.argmin(np.abs(f - f0)))
    near = (np.abs(f - f0) >= 2) & (np.abs(f - f0) <= 6)
    # No background bins, or no power at the line: no line.
    if not near.any() or p[k] <= 0:
        return -np.inf
    return 10 * np.log10(p[max(0, k - 1):k + 2].max() / max(np.median(p[near]), 1e-30))  # no division by zero


def ecg_prefilter_diagnostic(x, fs, hp_cutoff=0.5, hp_order=2, mains="auto", notch_q=30.0,
                             harmonics=1, mains_detect_db=10.0):
    """Diagnostic-grade ECG pre-filter: zero-phase baseline-wander high-pass and mains notch.

    The high-pass is a Butterworth filter run forward and backward (zero phase, linear;
    oset.generic.filters.butterworth_filter_zero_phase, odd padding of 3 s at each end, at most
    one sample less than the record), so it does not distort the ST segment. The AHA recommends a
    0.05 Hz low-frequency cutoff, relaxed to 0.67 Hz or below for linear digital filters with zero
    phase distortion (AHA/ACC/HRS recommendations, part I, p. 4, Kligfield et al. 2007). The
    order is designed so that the forward-backward response is -3 dB at `hp_cutoff` (the squared
    magnitude of the single pass is 1/sqrt(2)). The notch is a second-order IIR notch
    (scipy.signal.iirnotch) at the mains frequency (and optionally its harmonics), also run
    forward and backward (oset.generic.filters.notch_filter_iir, scipy's odd padding of 9 samples,
    at most one sample less than the record). With mains="auto" the mains frequency (50 or 60 Hz)
    is chosen from the Welch spectrum: a line is filtered only when its power stands out of the
    neighbouring bins (2 to 6 Hz away) by `mains_detect_db`. Frequencies are in Hz; the signal
    keeps its units and shape. A vector (1-D, a row 1 x N or a column N x 1) is one channel and
    comes back in its own shape; any other matrix is channels x samples. An empty record is
    returned empty, unfiltered.

    Parameters
    ----------
    x : array_like
        ECG: channels x samples, or one channel as a 1-D vector, a row (1 x N) or a column (N x 1);
        any amplitude unit.
    fs : float
        Sampling frequency (Hz), > 0.
    hp_cutoff : float or None, optional
        -3 dB frequency of the forward-backward high-pass (Hz), 0 < hp_cutoff < fs / 2; AHA: at most 0.67 Hz for
        zero-phase linear filters (AHA/ACC/HRS recommendations, part I, p. 4). None skips the high-pass. Default 0.5.
    hp_order : int, optional
        Order of the single-pass Butterworth high-pass, >= 1 (the zero-phase response has twice
        this order). Default 2.
    mains : {"auto", 50, 60, None}, optional
        Mains frequency to notch; "auto" picks 50 or 60 Hz when a line stands out of the
        spectrum, None skips the notch. Default "auto".
    notch_q : float, optional
        Quality factor of the notch (f0 / bandwidth). Default 30.
    harmonics : int, optional
        Number of mains multiples to notch (1 = the fundamental only); multiples at or above
        the Nyquist frequency are skipped. Default 1.
    mains_detect_db : float, optional
        With mains="auto": a line is notched when its power exceeds the neighbouring bins by
        this many dB. Default 10.

    Returns
    -------
    y : ndarray
        Filtered signal, same shape and units as ``x``.
    info : dict
        hp_cutoff (Hz applied, or None), hp_order, mains (the mains frequency notched in Hz, or None when
        nothing was notched), notch_q, line_db (the measured line prominence per candidate frequency) and
        text (a one-line summary; a mains frequency detected or given but not notched is named there, with
        the reason).

    Raises
    ------
    ValueError
        For fs <= 0, hp_order not an integer >= 1, hp_cutoff outside (0, fs / 2), a mains text other
        than "auto", or (when a notch is applied) a notch_q that is not > 0.

    References
    ----------
    Kligfield P, Gettes LS, Bailey JJ, et al. Recommendations for the standardization and
    interpretation of the electrocardiogram, Part I: the electrocardiogram and its technology.
    Circulation 2007;115:1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200

    Examples
    --------
    12-lead ECG (12 x N) at 500 Hz: 0.5 Hz zero-phase high-pass and an automatically detected
    mains notch with its second harmonic:

    >>> y, info = ecg_prefilter_diagnostic(ecg, 500, harmonics=2)  # doctest: +SKIP
    >>> print(info["text"])  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    if not fs > 0:
        raise ValueError("fs must be > 0 (Hz)")
    # an integer order (an int or a whole float such as 2.0): a fraction would be truncated by the design
    if isinstance(hp_order, bool) or not isinstance(hp_order, numbers.Real) or not float(hp_order).is_integer() \
            or hp_order < 1:
        raise ValueError(f"hp_order must be an integer >= 1, got {hp_order!r}")
    hp_order = int(hp_order)
    if hp_cutoff is not None and not 0 < hp_cutoff < fs / 2:
        raise ValueError("hp_cutoff must lie in (0, fs / 2) (Hz)")
    # One channel: a 1-D vector, a row or a column (filtered as a row, returned in its own shape).
    vec = x.ndim == 1
    col = x.ndim == 2 and x.shape[1] == 1 and x.shape[0] > 1
    y = (x.T if col else np.atleast_2d(x)).copy()
    info = {"hp_cutoff": hp_cutoff, "hp_order": hp_order, "mains": None, "notch_q": notch_q, "line_db": {}}
    # An empty record: nothing to filter or detect.
    if y.size == 0:
        info["hp_cutoff"] = None
        info["text"] = "empty record (0 samples): not filtered"
        return x.copy(), info
    if hp_cutoff is not None:
        # single-pass |H|^2 = 1/sqrt(2) at hp_cutoff -> forward-backward |H|^2 = 1/2 (-3 dB)
        # Butterworth high-pass: |H(f)|^2 = 1 / (1 + (fc/f)^(2n)); solve for the design fc
        n = int(hp_order)
        fc = hp_cutoff * (np.sqrt(2) - 1) ** (1.0 / (2 * n))
        # Forward-backward filtering with odd padding of 3 s, at most one sample less than the signal.
        y = butterworth_filter_zero_phase(y, fs, fc, "highpass", order=n, pad_s=3.0, padtype="odd", axis=1)
    # Mains frequency: detected among 50 and 60 Hz (each kept only when its 6 Hz background band lies below the
    # Nyquist frequency), the more prominent line notched only when it stands out by mains_detect_db; or as given.
    f0 = None
    if mains == "auto":
        cands = [f for f in (50.0, 60.0) if f < fs / 2 - 6]
        for f in cands:
            info["line_db"][f] = _line_db(y, fs, f)
        best = max(cands, key=lambda f: info["line_db"][f]) if cands else None
        if best is not None and info["line_db"][best] >= mains_detect_db:
            f0 = best
    elif mains is not None:
        f0 = float(mains)
    # Zero-phase notch at the mains frequency and its multiples, up to the Nyquist frequency.
    notched = []  # Hz: the multiples of f0 actually notched
    if f0 is not None:
        for h in range(1, int(harmonics) + 1):
            fh = h * f0
            if fh >= fs / 2:
                break
            # scipy's odd padding of 9 samples, at most one sample less than the record
            y = notch_filter_iir(y, fs, fh, q=notch_q, axis=1)
            notched.append(fh)
    info["mains"] = f0 if notched else None
    # One-line summary of the filters applied, and of a mains frequency left unnotched (with the reason).
    parts = []
    if hp_cutoff is not None:
        parts.append(f"zero-phase Butterworth high-pass {hp_cutoff:g} Hz (-3 dB, forward-backward order {2 * hp_order})")
    if notched:
        parts.append(f"zero-phase notch {f0:g} Hz (Q {notch_q:g}, {len(notched)} harmonic(s))")
    elif f0 is not None:
        why = "harmonics < 1" if int(harmonics) < 1 else f"at or above the Nyquist frequency {fs / 2:g} Hz"
        parts.append(f"mains {f0:g} Hz {'detected' if mains == 'auto' else 'given'}, not notched ({why})")
    info["text"] = "; ".join(parts) if parts else "none"
    return (y[0] if vec else y.T if col else y), info
