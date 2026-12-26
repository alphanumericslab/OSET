"""
butterworth_filter_zero_phase - Zero-phase Butterworth low-pass, high-pass,
band-pass or band-stop filter (second-order sections, forward and backward).

A digital Butterworth filter of the given order is designed by the bilinear
transform with frequency prewarping (scipy.signal.butter, output="sos") and run
forward and backward over the samples (scipy.signal.sosfiltfilt). The phase
cancels, so wave timing is kept; the magnitude response is the square of the
single pass: -6 dB at each cutoff (where the single pass is -3 dB), twice the
roll-off of the single pass beyond it. A caller that wants -3 dB of the
forward-backward filter at a frequency fc (Hz) designs at the cutoff, with
k = (sqrt(2) - 1)^(1/(2 order)),

    low-pass:  cutoff_hz = (fs/pi) atan(tan(pi fc/fs) / k),
    high-pass: cutoff_hz = (fs/pi) atan(tan(pi fc/fs) k).

The relation is exact on the prewarped frequency tan(pi f/fs) of the bilinear
transform (gain 1/sqrt(2) at fc). For fc much smaller than fs/2 it reduces to
fc / k (low-pass) and fc k (high-pass), whose gain at fc is off by about 0.5 to
2 % at fc = 0.08 fs and by more closer to fs/2.

Before filtering, each end of the signal is extended by `pad_s` seconds
(padlen = min(N - 1, floor(pad_s fs + 1e-9)) samples, N the number of samples)
with scipy's padding of type `padtype` ("odd": the point reflection
2 x[0] - x[k] about the end sample), which reduces the transients at both
ends; the extension is removed from the output. The cap N - 1 is scipy's
limit, so any record of one sample or more is filtered; on a record shorter
than a few time constants of the filter (about fs / cutoff samples) the ends
are dominated by the padding.

Revision History:
    2026: First release (ecg-diagnosis project: the filter of ecg_prefilter_diagnostic)
    2026: order must be an integer: a bool, NaN or infinity is refused with a ValueError like a fraction
    2026 (v5.1.0): Help: the design cutoff that puts the -3 dB point of the forward-backward
        filter at fc is given exactly (on the prewarped frequency); the former formula is its
        approximation for fc much smaller than fs/2 (no code change).

Authors:
    Reza Sameni, 2026

References:
    Oppenheim AV, Schafer RW. Discrete-Time Signal Processing (3rd ed.). Pearson, 2010 (section 7.2).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np
from scipy.signal import butter, sosfiltfilt

BTYPES = ("lowpass", "highpass", "bandpass", "bandstop")
PADTYPES = ("odd", "even", "constant", None)


def butterworth_filter_zero_phase(x, fs, cutoff_hz, btype="lowpass", order=2, pad_s=3.0, padtype="odd",
                                  axis=None):
    """Zero-phase Butterworth filter: design in second-order sections, filter forward and backward.

    Parameters
    ----------
    x : array_like
        Signal: a vector (1-D, a row 1 x N or a column N x 1) or a matrix of channels x samples.
        Filtered along the samples; NaN propagates. Any amplitude unit.
    fs : float
        Sampling frequency (Hz), > 0.
    cutoff_hz : float or sequence of two floats
        -3 dB frequency of the single-pass design (Hz): a scalar for "lowpass" and "highpass", the
        increasing pair [low, high] for "bandpass" and "bandstop"; 0 < cutoff_hz < fs / 2.
    btype : {"lowpass", "highpass", "bandpass", "bandstop"}, optional
        Filter type. Default "lowpass".
    order : int, optional
        Order of the single-pass Butterworth prototype, >= 1 (band-pass and band-stop sections have
        twice this order; the forward-backward filter doubles it again). Default 2.
    pad_s : float, optional
        Length of the padding at each end (s), >= 0, capped at N - 1 samples. Default 3.
    padtype : {"odd", "even", "constant", None}, optional
        Type of the padding, as scipy.signal.sosfiltfilt; None filters without padding. Default "odd".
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
        For an empty signal, fs <= 0, an order below 1, an unknown btype or padtype, cutoffs outside
        (0, fs / 2), a band that is not increasing, or pad_s < 0.

    Notes
    -----
    See the module docstring for the method (design, forward-backward filtering, padding) and for
    the design frequency that gives -3 dB of the forward-backward filter.

    Examples
    --------
    0.5-40 Hz zero-phase band-pass of a 12-lead ECG (leads x samples) at fs Hz:

    >>> y = butterworth_filter_zero_phase(ecg, fs, [0.5, 40], btype="bandpass", order=2)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    fs = float(fs)
    # Validation of the design (scipy's own messages are less specific).
    if not np.isfinite(fs) or fs <= 0:
        raise ValueError("fs must be a positive finite sampling frequency (Hz)")
    if btype not in BTYPES:
        raise ValueError(f"btype must be one of {BTYPES}")
    if padtype not in PADTYPES:
        raise ValueError(f"padtype must be one of {PADTYPES}")
    # an integer order (an int or a whole float such as 2.0; not a bool, a fraction, NaN or infinity)
    if isinstance(order, bool) or not isinstance(order, numbers.Real) or not float(order).is_integer() or order < 1:
        raise ValueError(f"order must be an integer >= 1, got {order!r}")
    if pad_s < 0:
        raise ValueError("pad_s must be >= 0 (s)")
    band = btype in ("bandpass", "bandstop")
    cut = np.asarray(cutoff_hz, dtype=float)
    if cut.shape != ((2,) if band else ()):
        raise ValueError(f"cutoff_hz must be {'[low, high]' if band else 'a scalar'} for btype {btype!r}")
    if not np.all((cut > 0) & (cut < fs / 2)):
        raise ValueError("cutoff_hz must lie in (0, fs / 2)")
    if band and not cut[0] < cut[1]:
        raise ValueError("cutoff_hz must be increasing: [low, high]")
    # Axis of the samples: a vector of either orientation along its length, a matrix along its rows.
    if axis is None:
        axis = int(np.argmax(x.shape)) if x.ndim == 2 and min(x.shape) == 1 else x.ndim - 1
    n = x.shape[axis] if x.ndim else 0
    if n == 0:
        raise ValueError("x must have at least one sample")
    # Design: cutoffs normalized by the Nyquist frequency; scipy's zpk2sos "nearest" pairing orders the
    # sections (the MATLAB port reproduces it with compat/scipy_butter_sos).
    wn = (float(cut) if not band else cut) / (fs / 2)
    sos = butter(int(order), wn, btype=btype, output="sos")
    # Padding: pad_s seconds, at most N - 1 samples (scipy requires padlen < N); 1e-9 absorbs the rounding of
    # pad_s * fs at integer products. Each pass starts from the steady-state initial conditions (sosfilt_zi)
    # scaled by its first padded sample, as scipy (MATLAB port: compat/scipy_sosfiltfilt).
    padlen = min(n - 1, int(np.floor(pad_s * fs + 1e-9)))  # samples
    return sosfiltfilt(sos, x, axis=axis, padtype=padtype, padlen=padlen)
