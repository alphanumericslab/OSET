"""
lp_filter_zero_phase_2nd - Fourth-order zero-phase Butterworth lowpass filter (a second-order
section applied forward and backward).

Revision History:
    2026: First release, extension of lp_filter_zero_phase()
    2026: Cut-off corrected as in MATLAB: Omega_c = 2*tan(pi*fc) put the -3 dB point near 2*fc;
        the zero-phase filter is now at -3 dB at fc, as lp_filter_zero_phase; 0 < fc < 0.5
        required
    2026 (v5.1.0): A column vector (N, 1) is one channel, filtered along its length and
        returned as a column, as in MATLAB (it raised a padding-length error).

Authors:
    Reza Sameni, 2026

References:
    S. K. Mitra, Digital Signal Processing: A Computer-Based Approach, 4th ed., McGraw-Hill,
    2010.
    J. G. Proakis and D. G. Manolakis, Digital Signal Processing: Principles, Algorithms, and
    Applications, 4th ed., Prentice Hall, 2006.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import filtfilt


def lp_filter_zero_phase_2nd(x, fc):
    """Fourth-order zero-phase Butterworth lowpass filter (a second-order section, forward and backward).

    A second-order Butterworth lowpass IIR section is designed analytically by the bilinear
    transform with frequency pre-warping, and applied forward and backward (filtfilt): the phase
    cancels and the magnitude response is squared, so the effective filter is a fourth-order
    zero-phase lowpass. The cut-off is set so that the forward-backward filter, not the single
    pass, is at -3 dB (gain 1/sqrt(2)) at fc, as in ``lp_filter_zero_phase``, of which this is
    the second-order counterpart with twice the roll-off. Being zero-phase, it does not shift
    the waves of a biosignal (e.g. ECG waves stay aligned with the input), which makes it suited
    to offline smoothing before delineation or feature extraction.

    Parameters
    ----------
    x : array_like
        Input data, a vector or a matrix (channels x samples). A vector in any orientation (1-D,
        1 x N or N x 1) is one channel, filtered along its length. Any amplitude unit.
    fc : float
        -3 dB cut-off frequency of the zero-phase (forward-backward) filter, normalized by
        the sampling frequency, 0 < fc < 0.5 (as ``lp_filter_zero_phase``); for example
        fc = 40/500 for 40 Hz at fs = 500 Hz.

    Returns
    -------
    y : ndarray
        Filtered data, same shape as ``x``, with zero phase and a fourth-order roll-off
        (-80 dB/decade, -24 dB/octave). Units of x.

    Raises
    ------
    ValueError
        If fc is outside (0, 0.5).

    Notes
    -----
    The analog prototype is H_a(s) = Wc^2 / (s^2 + sqrt(2) Wc s + Wc^2), with
    |H_a(j W)|^2 = 1 / (1 + (W/Wc)^4). The bilinear transform s = (1 - z^-1)/(1 + z^-1) maps fc
    to the pre-warped analog frequency tan(pi fc). filtfilt squares the magnitude, so the single
    pass must be at |H|^2 = 1/sqrt(2) (-1.5 dB) at fc: Wc = tan(pi fc) / (sqrt(2) - 1)^(1/4).
    With a0 = 1 + sqrt(2) Wc + Wc^2 the transform gives b = (Wc^2/a0) [1, 2, 1] and
    a = [1, 2 (Wc^2 - 1)/a0, (1 - sqrt(2) Wc + Wc^2)/a0]: a double zero at z = -1 (Nyquist)
    and unit gain at DC.

    References
    ----------
    S. K. Mitra, Digital Signal Processing: A Computer-Based Approach, 4th ed., McGraw-Hill, 2010.

    Examples
    --------
    40 Hz zero-phase lowpass of an ECG sampled at fs = 500 Hz:

    >>> y = lp_filter_zero_phase_2nd(ecg, 40 / 500)  # doctest: +SKIP
    """
    if fc <= 0 or fc >= 0.5:
        raise ValueError("fc must be in the open interval (0, 0.5).")
    # Pre-warped analog cut-off, scaled so that the forward-backward filter is at -3 dB at fc (the
    # single pass at -1.5 dB).
    wc = np.tan(np.pi * fc) / (np.sqrt(2) - 1) ** 0.25
    wc2 = wc**2
    # Bilinear transform of the Butterworth prototype, coefficients normalized by a0.
    a0 = 1 + np.sqrt(2) * wc + wc2
    b = (wc2 / a0) * np.array([1.0, 2.0, 1.0])  # double zero at z = -1 (Nyquist)
    a = np.array([1.0, 2 * (wc2 - 1) / a0, (1 - np.sqrt(2) * wc + wc2) / a0])
    # Forward-backward filtering along the samples: zero phase, squared magnitude (an (N, 1)
    # column is one channel, filtered along its length).
    x = np.asarray(x, dtype=float)
    axis = 0 if x.ndim == 2 and x.shape[1] == 1 else -1
    return filtfilt(b, a, x, axis=axis)
