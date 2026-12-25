"""
peak_det_matched_filter_robust - R-peak detection by template matched filtering
and an iterated sliding-window maximum search.

Revision History:
    2008: First release
    2023: Renamed from deprecated version PeakDetection4()
    2026: Odd template length: w = round(L/2) (it was floor(L/2)), as in
        peak_det_matched_filter; r and the detected peaks were one sample
        late. A column vector ref is accepted.
    2026: Python version rewritten from the MATLAB code (0-based indexes).

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import lfilter

from oset._compat import mround
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search


def peak_det_matched_filter_robust(ref, fs, h, fmax, itr=None):
    """R-peak detection by template matched filtering and an iterated sliding-window maximum search.

    The ECG is filtered by the time-reversed template ``h``, i.e. correlated
    with ``h`` (the matched filter of ``h`` in white noise), and the output
    ``r`` is advanced by ``w - 1`` samples, ``w = round(L/2)`` with
    ``L = len(h)``, so that ``r[n]`` matches the template placed with its
    middle sample at n (sample ``w`` of ``h``, 1-based, for odd L, sample
    ``w + 1`` for even L), as in :func:`peak_det_matched_filter`:
    for odd L the R-peak at the template centre is detected at its true
    position. Unlike :func:`peak_det_matched_filter`, no amplitude threshold is used:
    the R-peaks are the positive peaks of ``r`` found by
    :func:`peak_det_local_search`, i.e. the samples that are the maximum of
    ``r`` within +/- ``floor(0.5*fs/fmax)`` samples. With ``itr > 1`` the
    search is repeated with the rate set to 1.05 / (median RR interval of the
    previous pass), so that the window adapts to the actual heart rate. The absence of a global threshold makes the detector
    insensitive to a few large artefacts, at the cost of one detection per
    window also in beat-free segments.

    Parameters
    ----------
    ref : array_like
        ECG signal, vector of N samples (any orientation), baseline wander removed (any
        amplitude unit).
    fs : float
        Sampling frequency in Hz.
    h : array_like
        Template waveform of L samples (e.g. a typical QRS complex, with its
        R-peak near the middle; any unit, usually that of ref).
    fmax : float
        Maximum expected heart rate in Hz; it sets the first-pass half window
        ``floor(0.5*fs/fmax)`` samples.
    itr : int, optional
        Number of passes of the peak search (1 to 3, as supported by
        ``peak_det_local_search``). Default 1.

    Returns
    -------
    peaks : ndarray
        Binary impulse train of the detected R-peaks, length N.
    r : ndarray
        Matched filter output, length N (units of ref times units of h).

    Notes
    -----
    A flat top of ``r`` (equal neighbouring values) gives several adjacent
    peaks.

    References
    ----------
    Turin, G. L. (1960). An introduction to matched filters. IRE Transactions
    on Information Theory, 6(3), 311-329, doi:10.1109/TIT.1960.1057571.

    Examples
    --------
    R-peaks of an ECG sampled at 500 Hz with a QRS template, heart rate below
    3 Hz, two passes:

    >>> peaks, r = peak_det_matched_filter_robust(ecg, 500, qrs_template, 3, 2)  # doctest: +SKIP
    """
    if itr is None:
        itr = 1  # default: one pass

    ref = np.asarray(ref, dtype=float).ravel()  # vector of any orientation
    h = np.asarray(h, dtype=float).ravel()
    N = ref.size
    L = h.size

    h = h[::-1]  # reverse the template waveform

    w = mround(L / 2)  # alignment sample of the template (its middle; as peak_det_matched_filter)

    # Matched filtering: correlation with the template, advanced by w - 1 samples (zeros
    # appended so that the end of ref is filtered too)
    r = lfilter(h, 1, np.concatenate([ref, np.zeros(w - 1)]))
    r = r[w - 1:N + w - 1]

    # Positive peaks of r: maxima over windows of half the shortest beat period, optionally
    # refined from the median RR interval (itr passes)
    peaks, _ = peak_det_local_search(r, fmax / fs, 1, itr)
    return peaks, r
