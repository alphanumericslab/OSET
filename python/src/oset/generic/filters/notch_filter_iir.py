"""
notch_filter_iir - Second-order IIR notch filter (scipy.signal.iirnotch), zero
phase by forward-backward filtering (scipy.signal.filtfilt).

The notch has zeros on the unit circle at +-f0 and poles at the same angle just
inside it; the pole radius sets the -3 dB width of the single pass,
f0 / q (Hz). Run forward and backward, the filter has zero phase, its magnitude
is the square of the single pass, so the width at -3 dB is somewhat narrower
than f0 / q, and the gain at f0 is 0 (the line is removed whatever its
amplitude, for a line at exactly f0). Typical use: power-line interference at
50 or 60 Hz.

Before filtering, each end of the signal is extended by `padlen` samples with
scipy's padding of type `padtype` ("odd": the point reflection 2 x[0] - x[k]
about the end sample). padlen=None is scipy.signal.filtfilt's default,
3 max(len(a), len(b)) = 9 samples for this filter (MATLAB's filtfilt pads
3 (max(len(a), len(b)) - 1) = 6 instead), capped at N - 1 samples (N the
number of samples), the most scipy allows: padlen = min(9, N - 1), so any
record of one sample or more is filtered; on records shorter than the
notch's time constant (about q fs / (pi f0) samples) the output is dominated
by the ends.

The design (scipy.signal.iirnotch) is b = g [1, -2 cos w0, 1], a = [1, -2 g cos w0, 2 g - 1],
with w0 = 2 pi f0 / fs and g = 1 / (1 + tan(bw / 2)), bw = w0 / q.

Revision History:
    2026: First release (from the ecg-diagnosis project: the notch of ecg_prefilter_diagnostic)

Authors:
    Reza Sameni, 2026

References:
    S. J. Orfanidis, Introduction to Signal Processing, Prentice Hall, 1996 (the notch design
    of scipy.signal.iirnotch).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import filtfilt, iirnotch

PADTYPES = ("odd", "even", "constant", None)


def notch_filter_iir(x, fs, f0_hz, q=30.0, padlen=None, padtype="odd", axis=None):
    """Zero-phase second-order IIR notch at f0_hz (iirnotch, filtered forward and backward by filtfilt).

    Parameters
    ----------
    x : array_like
        Signal: a vector (1-D, a row 1 x N or a column N x 1) or a matrix of channels x samples.
        Filtered along the samples; NaN propagates. Any amplitude unit.
    fs : float
        Sampling frequency (Hz), > 0.
    f0_hz : float
        Notch frequency (Hz), 0 < f0_hz < fs / 2.
    q : float, optional
        Quality factor f0_hz / bandwidth of the single pass (bandwidth at -3 dB, Hz), > 0. Default 30.
    padlen : int or None, optional
        Padding at each end (samples), 0 <= padlen < N. None: scipy's default 3 max(len(a), len(b)) = 9,
        at most N - 1. Default None.
    padtype : {"odd", "even", "constant", None}, optional
        Type of the padding, as scipy.signal.filtfilt; None filters without padding. Default "odd".
    axis : int or None, optional
        Axis of the samples. None: the axis of a vector of any orientation, and axis 1 (the samples)
        of a matrix with more than one row and more than one column. Default None.

    Returns
    -------
    y : ndarray
        Filtered signal (float), same shape as ``x``. Units of x.

    Raises
    ------
    ValueError
        For an empty signal, fs <= 0, f0_hz outside (0, fs / 2), q <= 0, an unknown padtype, or a
        padlen outside [0, N).
    """
    x = np.asarray(x, dtype=float)
    fs = float(fs)
    # Validation of the design and filtering parameters.
    if not np.isfinite(fs) or fs <= 0:
        raise ValueError("fs must be a positive finite sampling frequency (Hz)")
    if not 0 < f0_hz < fs / 2:
        raise ValueError("f0_hz must lie in (0, fs / 2)")
    if not q > 0:
        raise ValueError("q must be > 0")
    if padtype not in PADTYPES:
        raise ValueError(f"padtype must be one of {PADTYPES}")
    # Axis of the samples: a vector of either orientation along its length, a matrix along its rows.
    if axis is None:
        axis = int(np.argmax(x.shape)) if x.ndim == 2 and min(x.shape) == 1 else x.ndim - 1
    n = x.shape[axis] if x.ndim else 0
    if n == 0:
        raise ValueError("x must have at least one sample")
    if padlen is not None and not 0 <= padlen < n:
        raise ValueError("padlen must lie in [0, N), N the number of samples")
    # Design: b = g [1, -2 cos w0, 1], a = [1, -2 g cos w0, 2 g - 1], w0 = 2 pi f0 / fs (MATLAB port:
    # compat/scipy_iirnotch). Filtering: padding of the ends, then each pass from the steady-state initial
    # conditions (lfilter_zi) scaled by its first padded sample, which avoids a start-up transient (MATLAB
    # port: compat/scipy_filtfilt).
    b, a = iirnotch(f0_hz, q, fs)
    # Default padding: scipy's 3 max(len(a), len(b)) (as of SciPy 1.15 and 1.18; MATLAB's filtfilt differs), at
    # most N - 1 samples (scipy requires padlen < N).
    if padlen is None:
        padlen = min(3 * max(len(a), len(b)), n - 1)  # samples
    return filtfilt(b, a, x, axis=axis, padtype=padtype, padlen=padlen)
