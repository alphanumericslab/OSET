"""
peak_det_top_local_maxima - Impulse train of the largest local maxima of the
absolute value of a signal.

Revision History:
    2019: First release
    2026: Renamed from LocalPeakDetection; Python port. 'number' larger than
        the number of local maxima returns all of them.

Authors:
    Reza Sameni, 2019-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround


def peak_det_top_local_maxima(x, half_win_len, number):
    """Impulse train of the largest local maxima of the absolute value of a signal.

    A sample is a local maximum of ``|x|`` if it equals the maximum of ``|x|``
    over the window of +/- ``half_win_len`` samples centered on it (clipped at
    the record edges). The local maxima are sorted by amplitude and the
    ``number`` largest ones are marked. Working on ``|x|`` makes the search
    independent of the polarity, so that, for example, the ``number``
    strongest R-peaks (or spikes) of a record can be picked with a window of
    about half a beat period.

    Parameters
    ----------
    x : array_like
        Input signal, vector of length N (any orientation; any amplitude unit).
    half_win_len : int
        Half length of the local maximum window, in samples (rounded to an
        integer).
    number : int
        Number of largest local maxima to keep.

    Returns
    -------
    peaks : ndarray, shape (N,)
        Impulse train with ones at the selected local maxima.

    Notes
    -----
    - All the local maxima that share the amplitude of a selected one are
      marked, so more than ``number`` samples can be marked (e.g. a flat,
      saturated top).
    - With ``number`` larger than the number of local maxima, all of them are
      marked.

    Examples
    --------
    The 10 largest beats of an ECG at 500 Hz (window +/- 0.3 s):

    >>> peaks = peak_det_top_local_maxima(ecg, 150, 10)  # doctest: +SKIP
    """
    x = np.abs(np.asarray(x, dtype=float).ravel())
    n = len(x)
    h = int(mround(half_win_len))
    # Local maxima of |x| over +/- half_win_len samples (polarity-free)
    local_max = np.zeros(n, dtype=bool)
    for j in range(n):
        local_max[j] = np.max(x[max(j - h, 0):min(j + h, n - 1) + 1]) == x[j]
    # Mark the 'number' largest local maxima
    peaks = np.zeros(n)
    Y = np.sort(x[local_max])[::-1]
    for i in range(min(int(number), len(Y))):
        peaks[(x == Y[i]) & local_max] = 1
    return peaks
